# SPDX-License-Identifier: MIT
"""All-family independently sized censoring tensors and descriptor-free C contracts."""
import ctypes as C
import inspect
import json
import math
import os
from pathlib import Path
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import stats

import test_censored as helpers
import test_censored_batch as batch
import test_censored_location_scale as location
import test_censored_positive as positive
import test_censored_remaining as remaining
import test_censored_shapes as shapes
import test_censored_single as single
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.censored import CensoredLikelihoods

ROOT = helpers.ROOT
POLICY = json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['censored_reductions']
FIXTURES = dict(normal={}, exponential={}, weibull=dict(c=1.7))
FIXTURES.update(dict(shapes.FAMILIES))
FIXTURES.update({family: {} for family in (*location.FAMILIES, *batch.FAMILIES)})
FIXTURES.update({family: {arg: value} for family, (arg, value) in positive.FIXTURES.items()})
FIXTURES.update({family: {arg: value} for family, (arg, value) in single.FIXTURES.items()})
FIXTURES.update(remaining.FIXTURES)


def parameters(family, public=False):
    values = dict(FIXTURES[family], loc=0., scale=1.)
    aliases = POLICY['methods'][family+'_nnlf_nd']['parameters']
    if public:
        # Existing censored fixture names are public except the documented aliases.
        inverse = {native: alias for alias, native in aliases.items()}
        return {inverse.get(key, key): value for key, value in values.items()}
    aliases_by_public = aliases
    return {aliases_by_public.get(key, key): value for key, value in parameters(family, True).items()}


def sample(family):
    if family in positive.FIXTURES:
        return positive.sample(family)
    if family in batch.FAMILIES:
        return batch.sample(family)
    if family in remaining.FIXTURES:
        return remaining.sample(family)
    return [np.array(v) for v in ([.15, .3, .55], [.1], [.65], [[.2, .25], [.4, .5]])]


def tensor_groups(family, rank=2, axis=1):
    values = sample(family)
    result = []
    for group, vector in enumerate(values):
        shape = [2]+[1]*(rank-1)
        if rank == 1:
            shape = [len(vector)]
        else:
            shape[axis] = len(vector)
        if group == 3:
            array = np.empty(tuple(shape)+(2,))
            for index in np.ndindex(tuple(shape[:axis]+shape[axis+1:])):
                selection = list(index); selection.insert(axis, slice(None))
                array[tuple(selection)] = vector+sum(index)*.02
        else:
            array = np.empty(shape)
            for index in np.ndindex(tuple(shape[:axis]+shape[axis+1:])):
                selection = list(index); selection.insert(axis, slice(None))
                array[tuple(selection)] = vector+sum(index)*.02
        result.append(array)
    return result


def vector_reference(owner, family, method, groups, axis, keepdims):
    rank = groups[0].ndim
    fn = getattr(owner, family+'_'+method)
    kw = parameters(family, True)
    if axis is None:
        u, l, r, interval = groups
        bounds = np.stack((interval[..., 0].ravel(order='F'), interval[..., 1].ravel(order='F')), axis=1)
        value = np.asarray(fn(u.ravel(order='F'), left=l.ravel(order='F'),
            right=r.ravel(order='F'), interval=bounds, **kw))
        return value.reshape((1,)*rank) if keepdims else value
    axis %= rank
    retained = groups[0].shape[:axis]+groups[0].shape[axis+1:]
    result = np.empty(retained)
    for index in np.ndindex(retained):
        selection = list(index); selection.insert(axis, slice(None))
        u, l, r, bounds = [group[tuple(selection)] for group in groups]
        result[index] = fn(u, left=l, right=r, interval=bounds, **kw)
    return np.expand_dims(result, axis) if keepdims else result


class CensoredNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.interfaces = []
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        base = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            if os.name != 'nt':
                raise ValueError('focused baseline mode is Windows-only')
            baseline = Path(base).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('censored-nd-checked' if checked else 'censored-nd-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'censored_nd.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                ROOT/'src/c_api/censored_nd_bridge.f90',
                ROOT/'src/c_api/generated/censored_nd_generated.f90', baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            builds = [(path, dict(meta, flags=flags, folder=str(folder), baseline=str(baseline),
                                 baseline_library=str(baseline/'scifort.dll')))]
        else:
            builds = []
            for checked in (True, False):
                path, meta = helpers.build(checked=checked)
                flags = [flag for flag in meta['flags'] if flag not in ('-shared', '-fPIC')]
                builds.append((path, dict(meta, flags=flags, folder=str(path.parent),
                                         baseline=str(path.parent), baseline_library=str(path))))
        for path, meta in builds:
            nd = _generated.Censored_nd(C.CDLL(str(path)))
            bridge = _generated.Censored_bridge(C.CDLL(meta['baseline_library']))
            api = types.SimpleNamespace(censored_bridge=bridge, censored_nd=nd)
            api.censored = CensoredLikelihoods(api)
            cls.interfaces.append((path, meta, nd, bridge, api))

    def test_all_109_families_native_slices_and_independent_references(self):
        self.assertEqual(len(FIXTURES), 109)
        self.assertEqual(len(CensoredLikelihoods._censored_nd_specs), 218)
        for _, _, _, _, api in self.interfaces:
            for family_index, family in enumerate(FIXTURES):
                if family_index % 20 == 0:
                    print(f' {family_index+1}/109 censored families: {family}', flush=True)
                groups = tensor_groups(family)
                kw = parameters(family, True)
                scipy_name = {'normal': 'norm', 'exponential': 'expon', 'weibull': 'weibull_min',
                              'lognormal': 'lognorm', 'vonmises': 'vonmises_line'}.get(family, family)
                values = FIXTURES[family]
                dist = getattr(stats, scipy_name)(*values.values(), loc=0., scale=1.)
                expected = np.array([helpers.CensoredLikelihoodTests.reference(
                    dist, *(group[row] for group in groups)) for row in range(2)])
                tolerance = remaining.tolerance(family)
                for method in ('loglikelihood', 'nnlf'):
                    fn = getattr(api.censored, family+'_'+method+'_nd')
                    for axis in (None, 1):
                        reference = vector_reference(api.censored, family, method, groups, axis, False)
                        for keep in (False, True):
                            actual = fn(groups[0], left=groups[1], right=groups[2], interval=groups[3],
                                        axis=axis, keepdims=keep, **kw)
                            shaped = reference.reshape((1,)*groups[0].ndim) if axis is None and keep else (
                                np.expand_dims(reference, axis) if keep else reference)
                            np.testing.assert_equal(actual.outputs['values'], shaped, err_msg=family)
                            self.assertEqual(actual.outputs['rank_out'], shaped.ndim)
                            np.testing.assert_equal(actual.outputs['out_shape'][:shaped.ndim], shaped.shape)
                            np.testing.assert_equal(actual.outputs['out_shape'][shaped.ndim:], 0)
                    value = fn(groups[0], left=groups[1], right=groups[2], interval=groups[3], axis=1, **kw)
                    np.testing.assert_allclose(value.outputs['values'], expected if method=='loglikelihood' else -expected,
                        rtol=tolerance, atol=tolerance, err_msg=family)

    def test_ranks_axes_layouts_and_caller_outputs(self):
        for _, _, _, _, api in self.interfaces:
            for rank in range(1, 16):
                for axis in range(rank):
                    groups = tensor_groups('normal', rank, axis)
                    for keep in (False, True):
                        expected = vector_reference(api.censored, 'normal', 'nnlf', groups, axis, keep)
                        out = np.empty(expected.shape, order='F')
                        result = api.censored.normal_nnlf_nd(groups[0], left=groups[1], right=groups[2],
                            interval=groups[3], axis=axis, keepdims=keep, out=out)
                        self.assertIs(result.outputs['values'], out)
                        np.testing.assert_equal(out, expected)
            groups = tensor_groups('gamma')
            for mode in ('c', 'f', 'reverse', 'endian'):
                data = [np.asfortranarray(a) if mode=='f' else a[::-1] if mode=='reverse'
                        else a.astype('>f8') if mode=='endian' else a for a in groups]
                actual = api.censored.gamma_nnlf_nd(data[0], a=.6, left=data[1], right=data[2],
                    interval=data[3], axis=1)
                expected = vector_reference(api.censored, 'gamma', 'nnlf', data, 1, False)
                np.testing.assert_equal(actual.outputs['values'], expected)

    def test_empty_missing_groups_endpoint_tails_and_native_errors(self):
        for _, _, _, _, api in self.interfaces:
            for family in FIXTURES:
                kw = parameters(family, True)
                for method in ('loglikelihood', 'nnlf'):
                    fn = getattr(api.censored, family+'_'+method+'_nd')
                    for keep in (False, True):
                        result = fn(np.empty((2, 0)), axis=1, keepdims=keep, **kw)
                        np.testing.assert_equal(result.outputs['values'], 0.)
                        np.testing.assert_equal(np.signbit(result.outputs['values']), method=='nnlf')
                    result = fn(np.empty((0, 2)), axis=1, **kw)
                    self.assertEqual(result.outputs['values'].shape, (0,))
                    self.assertEqual(fn(**kw).outputs['values'].shape, ())
            groups = tensor_groups('normal')
            for name, index in (('uncensored', 0), ('left', 1), ('right', 2), ('interval', 3)):
                kw = {name: groups[index]}
                result = api.censored.normal_nnlf_nd(axis=1, **kw)
                self.assertEqual(result.outputs['values'].shape, (2,))
            intervals = np.array([[[.4, .4], [-np.inf, .5], [2., np.inf]],
                                  [[0., 1e-20], [40., 40.01], [1., 2.]]])
            actual = api.censored.normal_loglikelihood_nd(interval=intervals, axis=1)
            expected = np.array([api.censored.normal_loglikelihood(interval=row) for row in intervals])
            np.testing.assert_equal(actual.outputs['values'], expected)
            with self.assertRaises(ValueError):
                api.censored.normal_nnlf_nd([[np.nan]])
            with self.assertRaises(ValueError):
                api.censored.normal_nnlf_nd(interval=[[[2., 1.]]])
            with self.assertRaises(ValueError):
                api.censored.normal_nnlf_nd(np.empty((2, 0)), axis=1, scale=-1.)

    def test_python_guards_original_aliases_and_public_registration(self):
        for _, _, _, _, api in self.interfaces:
            owner = api.censored
            x = np.arange(6.).reshape(2, 3)
            for bad in (dict(left=np.ones((3, 1)), axis=1), dict(left=np.ones(3)),
                        dict(interval=np.ones((2, 2, 3))), dict(axis=True), dict(axis=(0, 1)),
                        dict(axis=2), dict(keepdims=1), dict(out=x[0], axis=0),
                        dict(out=np.empty(2, dtype='f4'), axis=1)):
                with self.assertRaises((ValueError, TypeError)):
                    owner.normal_nnlf_nd(x, **bad)
            bounds = np.array([[[.2, .4]], [[.3, .5]]])
            with self.assertRaises(ValueError):
                owner.normal_nnlf_nd(interval=bounds, axis=1, out=bounds[:, 0, 0])
            # Read-only aliases are permitted; all packed C inputs are copied separately.
            result = owner.normal_nnlf_nd(x, left=x, right=x, axis=1)
            expected = np.array([owner.normal_nnlf(row, left=row, right=row) for row in x])
            np.testing.assert_equal(result.outputs['values'], expected)
            for bad in ([True], [1j], ['x'], np.array([object()], dtype=object), 1.):
                with self.assertRaises((TypeError, ValueError)):
                    owner.normal_nnlf_nd(bad)
            huge = np.lib.stride_tricks.as_strided(np.zeros(1), shape=(0, 2**31), strides=(0, 0))
            with self.assertRaises(ValueError):
                owner.normal_nnlf_nd(huge)
            for family in FIXTURES:
                before = inspect.signature(getattr(owner, family+'_nnlf')).parameters
                after = inspect.signature(getattr(owner, family+'_nnlf_nd')).parameters
                for name, parameter in before.items():
                    self.assertEqual(parameter, after[name])
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
            self.assertIs(api.censored._censored_nd, api.censored_nd)

    def test_all_raw_status_guards_and_c_cpp_clients(self):
        manifest = json.loads((ROOT/'bindings/cabi_config/censored_nd.json').read_text())
        for path, meta, nd, bridge, api in self.interfaces:
            client = ['#include "scifort_generated_censored_nd.h"', '#include <math.h>',
                'int main(void) {',
                'double u[1]={.3},l[1]={.2},r[1]={.7},lo[1]={.3},hi[1]={.5},v[1]={42};',
                'int du[1]={1},dl[1]={1},dr[1]={1},di[1]={1},os[1]={-1},rank=-1,s=-1;']
            for native, entry in manifest['subroutines'].items():
                method = native[len('censored_nd_'):]
                family, operation = method.rsplit('_', 1)
                kw = parameters(family)
                actuals = dict(uncensored=np.array([.3]), left=np.array([.2]), right=np.array([.7]),
                    lower=np.array([.3]), upper=np.array([.5]), **{d: np.array([1], dtype=np.intc)
                    for d in ('dims_u', 'dims_l', 'dims_r', 'dims_i')}, **kw)
                fn = getattr(nd, method)
                self.assertEqual(fn(**actuals).status, 0)
                self.assertEqual(fn(**actuals, nout=2).status, 1)
                self.assertEqual(fn(**dict(actuals, axis=2)).status, 2)
                self.assertEqual(fn(**dict(actuals, keepdims=2)).status, 2)
                self.assertEqual(fn(**dict(actuals, dims_l=np.array([2], dtype=np.intc))).status, 1)
                self.assertEqual(fn(**dict(actuals, lower=np.array([2.]), upper=np.array([1.]))).status, 2)
                self.assertEqual(fn(**dict(actuals, dims_u=np.array([-1], dtype=np.intc))).status, 1)
                expected = getattr(bridge, method)(actuals['uncensored'], actuals['left'], actuals['right'],
                    actuals['lower'], actuals['upper'], **kw).outputs['value']
                expression = 'isnan(v[0])' if np.isnan(expected) else (
                    'v[0] == '+('-INFINITY' if expected < 0 else 'INFINITY') if np.isinf(expected)
                    else 'v[0] == '+format(float(expected), '.17g'))
                params = ','.join(format(float(kw[arg]), '.17g') for arg in POLICY['methods'][method+'_nd']['parameters'].values())
                args = '1,1,1,1,1,1,u,l,r,lo,hi,du,dl,dr,di,'+params+',0,0,v,os,&rank,&s'
                client += [entry['symbol']+'('+args+');',
                    'if(s != 0 || rank != 0 || !('+expression+')) return 1;',
                    'v[0]=42;', entry['symbol']+'('+args.replace('1,1,1,1,1,1,','-1,1,1,1,1,1,',1)+');',
                    'if(s != 1 || v[0] != 42) return 2;']
            client += ['return 0;', '}']
            folder = Path(meta['folder'])
            env = os.environ.copy()
            env['PATH'] = os.pathsep.join([str(path.parent), meta['baseline'], *meta['dll_directories'], env['PATH']])
            for variable in ('LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH'):
                env[variable] = os.pathsep.join([str(path.parent), meta['baseline'], env.get(variable, '')])
            for compiler, standard, suffix in (('gcc', 'c11', 'c'), ('g++', 'c++17', 'cpp')):
                source = folder/('all_censored_nd.'+suffix)
                source.write_text('\n'.join(client), encoding='ascii')
                exe = folder/('all_censored_nd_'+suffix+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, path, '-o', exe])
                run([exe], env=env)
            exe = folder/'native_censored_nd.exe'
            libraries = list(dict.fromkeys((path, Path(meta['baseline_library']))))
            run([meta['compiler_path'], *meta['flags'], '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_censored_nd_c_api.f90', *libraries, '-o', exe])
            run([exe], env=env)

    def test_empty_extent_overflow_and_retained_shape_guards(self):
        maximum = np.iinfo(np.intc).max
        for _, _, nd, _, api in self.interfaces:
            def raw(shapes, axis, nout, lengths=(0, 0, 0, 0)):
                inputs = {arg: np.empty(n) for arg, n in zip(
                    ('uncensored', 'left', 'right', 'lower', 'upper'), (*lengths, lengths[-1]))}
                inputs.update({arg: np.array(shape, dtype=np.intc) for arg, shape in zip(
                    ('dims_u', 'dims_l', 'dims_r', 'dims_i'), shapes)})
                return nd.normal_nnlf(**inputs, axis=axis, nout=nout)
            shapes = [[0, maximum, maximum]]*4
            self.assertEqual(raw(shapes, 1, 0).status, 1)
            self.assertEqual(raw(shapes, 2, 0).status, 0)
            self.assertEqual(raw([[]]*4, 0, 1).status, 1)
            self.assertEqual(raw([[1]*16]*4, 0, 1, (1, 1, 1, 1)).status, 1)
            self.assertEqual(raw([[2, 1, 3], [3, 1, 2], [2, 0, 3], [2, 0, 3]],
                                 2, 6, (6, 6, 0, 0)).status, 1)
            # There are no slices when a retained extent is zero, so no combined
            # per-slice sum or model evaluation is needed.
            empty = np.empty((0, maximum))
            result = api.censored.normal_nnlf_nd(empty, left=empty, axis=1, scale=-1.)
            self.assertEqual(result.outputs['values'].shape, (0,))


if __name__ == '__main__':
    unittest.main()
