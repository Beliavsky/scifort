# SPDX-License-Identifier: MIT
"""Verify parameter-batched sampling against native calls and exact RNG snapshots."""
import ctypes as C
import importlib.util
import json
import os
import re
from pathlib import Path
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library, StateBuffer
from scifort.random import RandomState
from scifort.multivariate_sampling import MultivariateSampling

ROOT = helpers.ROOT
CASES = dict(
    dirichlet=dict(alpha=np.array([2., 3., 4.])),
    multinomial=dict(n=np.array(7), p=np.array([.2, .3, .5])),
    multivariate_hypergeom=dict(m=np.array([4, 5, 6]), n=np.array(7)),
    random_table=dict(row=np.array([2, 3]), col=np.array([1, 2, 2])),
    vonmises_fisher=dict(mu=np.array([0., 0., 1.]), kappa=np.array(2.)),
    multivariate_normal=dict(mean=np.array([.2, -.3]), cov=np.array([[2., .3], [.3, 1.]])),
    multivariate_t=dict(loc=np.array([.2, -.3]), shape=np.array([[2., .3], [.3, 1.]]), df=np.array(5.)),
    wishart=dict(df=np.array(5.), scale=np.array([[2., .3], [.3, 1.]])),
    invwishart=dict(df=np.array(5.), scale=np.array([[2., .3], [.3, 1.]])),
    matrix_normal=dict(mean=np.arange(6.).reshape(2, 3)/10, rowcov=np.eye(2), colcov=np.eye(3)),
    matrix_t=dict(mean=np.arange(6.).reshape(2, 3)/10, row_spread=np.eye(2), col_spread=np.eye(3), df=np.array(5.)))


def focused_class():
    if hasattr(_generated, 'Multivariate_sampling_batch'):
        return _generated.Multivariate_sampling_batch
    # A focused developer build may run while the complete catalog is generating.
    path = ROOT/'build/sampling-batch-python/_generated.py'
    spec = importlib.util.spec_from_file_location('scifort._focused_sampling_batch', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.Multivariate_sampling_batch


class MultivariateSamplingBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        cls.handles = []
        base = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            if os.name != 'nt':
                raise ValueError('focused baseline mode is Windows-only')
            baseline = Path(base).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('multivariate-sampling-checked' if checked else 'multivariate-sampling-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'sampling_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                 ROOT/'src/c_api/multivariate_sampling_batch_bridge.f90',
                 ROOT/'src/c_api/generated/multivariate_sampling_batch_generated.f90',
                 baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            library = C.CDLL(str(path))
            owner = types.SimpleNamespace(_library=C.CDLL(str(baseline/'scifort.dll')))
            owner.multivariate_sampling_batch = focused_class()(library)
            owner.multivariate_sampling = MultivariateSampling(owner)
            for family in CASES:
                setattr(owner, family, getattr(_generated, family.capitalize())(owner._library))
            cls.builds = [(owner, dict(meta, flags=flags, folder=str(folder), baseline=str(baseline),
                                      baseline_library=str(baseline/'scifort.dll'), path=str(path)))]
        else:
            for checked in (True, False):
                path, meta = helpers.build(checked=checked)
                cls.builds.append((Scifort(path, dll_directories=meta['dll_directories']),
                                   dict(meta, folder=str(path.parent), path=str(path), baseline=str(path.parent),
                                        baseline_library=str(path))))

    def streams(self, api, seed=12345):
        reference = RandomState(api, seed)
        batch = StateBuffer(api.multivariate_sampling_batch._library, reference.state)
        return batch, reference

    def compare(self, api, family, parameters):
        batch_state, reference_state = self.streams(api)
        result = getattr(api.multivariate_sampling, family)(batch_state, **parameters)
        spec = api.multivariate_sampling_batch._specs[family]
        shape = result.outputs['draw_status'].shape
        for linear in range(np.prod(shape, dtype=int) if shape else 1):
            index = np.unravel_index(linear, shape, order='F') if shape else ()
            point = {}
            for arg, value in parameters.items():
                event = spec['shapes'][arg][:-1]
                event_shape = np.shape(value)[-len(event):] if event else ()
                point[arg] = np.broadcast_to(value, shape+event_shape)[index]
            extents = {}
            if family in ('multivariate_normal', 'multivariate_t'):
                extents['n'] = np.shape(point.get('mean', point.get('loc')))[-1]
            if family in ('matrix_normal', 'matrix_t'):
                extents['m'], extents['n'] = np.shape(point['mean'])
            reference = getattr(api, family).rvs_array(reference_state, n_samples=1, **point, **extents)
            self.assertEqual(result.outputs['draw_status'][index], reference.status, family)
            np.testing.assert_equal(result.outputs['samples'][index], reference.outputs['samples'][..., 0],
                                    err_msg=family)
        np.testing.assert_array_equal(batch_state.state, reference_state.state, err_msg=family)
        return result

    def test_all_eleven_broadcast_layouts_and_exact_rng_sequence(self):
        for api, _ in self.builds:
            self.assertEqual(set(api.multivariate_sampling_batch._specs), set(CASES))
            for family, case in CASES.items():
                self.compare(api, family, case)  # Scalar batch keeps only event axes.
                params = {}
                for i, (arg, value) in enumerate(case.items()):
                    other = value*2 if arg not in ('p', 'mu', 'row', 'col') else value[::-1]
                    values = np.stack([value, other])[:, None] if i == 0 else np.stack([value, other, value])[None, :]
                    params[arg] = np.asfortranarray(values) if value.ndim else values
                result = self.compare(api, family, params)
                expected = (2, 3) if len(case) > 1 else (2, 1)
                self.assertEqual(result.outputs['draw_status'].shape, expected)
                self.assertTrue(np.all(result.outputs['draw_status'] == 0))
                # Noncontiguous, byte-swapped real parameters are packed privately.
                params = {a: np.stack([v, v, v, v])[::2] for a, v in case.items()}
                params = {a: v.astype('>f8') if v.dtype.kind == 'f' else v for a, v in params.items()}
                self.compare(api, family, params)

    def test_invalid_middle_draw_retains_status_and_continues(self):
        bad = dict(dirichlet=('alpha', 0.), multinomial=('n', -1), multivariate_hypergeom=('n', -1),
                   random_table=('row', -1), vonmises_fisher=('kappa', 0.),
                   multivariate_normal=('cov', -1.), multivariate_t=('df', 0.), wishart=('df', 0.),
                   invwishart=('df', 0.), matrix_normal=('rowcov', -1.), matrix_t=('df', 0.))
        for api, _ in self.builds:
            for family, case in CASES.items():
                params = {a: np.stack([v]*3) for a, v in case.items()}
                arg, value = bad[family]
                params[arg][1] = value
                result = self.compare(api, family, params)
                self.assertEqual(result.outputs['draw_status'][0], 0)
                self.assertNotEqual(result.outputs['draw_status'][1], 0)
                self.assertEqual(result.outputs['draw_status'][2], 0)
            for family in ('multivariate_normal', 'multivariate_t'):
                params = dict(CASES[family])
                params['cov' if family.endswith('normal') else 'shape'] = np.diag([1., 0.])
                if family.endswith('_t'):
                    params['df'] = np.array(np.inf)
                self.compare(api, family, params)

    def test_empty_and_per_draw_support(self):
        for api, _ in self.builds:
            for family, case in CASES.items():
                state, _ = self.streams(api)
                before = state.state
                params = {a: np.broadcast_to(v, (0,)+v.shape) for a, v in case.items()}
                result = getattr(api.multivariate_sampling, family)(state, **params)
                self.assertEqual(result.outputs['draw_status'].shape, (0,))
                self.assertEqual(result.outputs['samples'].shape[0], 0)
                np.testing.assert_array_equal(state.state, before)
            result = self.compare(api, 'multinomial', dict(n=np.array([0, 7]), p=CASES['multinomial']['p']))
            np.testing.assert_array_equal(result.outputs['samples'].sum(axis=-1), [0, 7])
            result = self.compare(api, 'random_table', dict(row=np.zeros((2, 2), dtype=int), col=np.zeros(3, dtype=int)))
            self.assertTrue(np.all(result.outputs['samples'] == 0))
            result = self.compare(api, 'dirichlet', dict(alpha=np.ones((4, 3))))
            np.testing.assert_allclose(result.outputs['samples'].sum(axis=-1), 1., rtol=0, atol=2e-16)
            result = self.compare(api, 'vonmises_fisher', dict(mu=[0., 0., 1.], kappa=np.array([.01, 2., 100.])))
            np.testing.assert_allclose(np.linalg.norm(result.outputs['samples'], axis=-1), 1., atol=2e-15)

    def test_preflight_guards_preserve_state_and_outputs(self):
        maximum = np.iinfo(np.intc).max
        for api, _ in self.builds:
            for family, params in (
                ('multinomial', dict(n=np.array([7, maximum]), p=CASES['multinomial']['p'])),
                ('multivariate_hypergeom', dict(n=np.array([7, maximum]), m=np.array([4, 5, 6]))),
                ('multivariate_hypergeom', dict(n=1, m=np.array([[4, 5], [maximum, 1]]))),
                ('multivariate_hypergeom', dict(n=1, m=np.array([[4, 5], [-maximum-1, 0]])))):
                state, _ = self.streams(api)
                before = state.state
                k = np.shape(params.get('p', params.get('m')))[-1]
                output = np.full((2, k), 77, dtype=np.intc)
                status = np.full(2, 77, dtype=np.intc)
                with self.assertRaisesRegex(ValueError, 'status 2'):
                    getattr(api.multivariate_sampling, family)(state, **params,
                        out=dict(samples=output, draw_status=status))
                self.assertTrue(np.all(output == 77))
                self.assertTrue(np.all(status == 77))
                np.testing.assert_array_equal(state.state, before)
            for family, params in (
                ('multinomial', dict(n=maximum-1, p=[1.])),
                ('multivariate_hypergeom', dict(n=maximum-1, m=[maximum-1]))):
                result = self.compare(api, family, params)
                self.assertEqual(result.outputs['samples'][0], maximum-1)
            # Native bounded table checks remain per-draw failures, not call-level guards.
            result = self.compare(api, 'random_table', dict(row=np.array([maximum, 1]), col=np.array([maximum, 1])))
            self.assertNotEqual(result.outputs['draw_status'], 0)

    def test_python_validation_and_caller_buffers(self):
        for api, _ in self.builds:
            state, _ = self.streams(api)
            before = state.state
            invalid = [dict(alpha=[]), dict(alpha=np.zeros((2, 0))), dict(alpha=['x']), dict(alpha=[True, False]),
                       dict(alpha=np.ones((1,)*16))]
            for params in invalid:
                with self.assertRaises((ValueError, TypeError)):
                    api.multivariate_sampling.dirichlet(state, **params)
            for n in (True, 1.5, np.array(2**32, dtype=np.uint64)):
                with self.assertRaises((ValueError, TypeError)):
                    api.multivariate_sampling.multinomial(state, n=n, p=[1.])
            with self.assertRaises(ValueError):
                api.multivariate_sampling.multivariate_normal(state, [0., 0.], np.eye(3))
            huge_empty = np.empty((0, 46341, 46341))
            with self.assertRaises(ValueError):
                api.multivariate_sampling.wishart(state, 5., huge_empty)
            alpha = np.ones((2, 3))
            for out in (dict(samples=alpha), dict(samples=np.zeros((2, 3), dtype='>f8')),
                        dict(samples=np.zeros((2, 3), dtype=np.float32)), dict(samples=np.zeros((3, 2))),
                        dict(draw_status=np.zeros(2, dtype=np.float64)), dict(unknown=np.zeros(2))):
                with self.assertRaises((ValueError, TypeError)):
                    api.multivariate_sampling.dirichlet(state, alpha, out=out)
            readonly = np.empty((2, 3))
            readonly.flags.writeable = False
            unaligned = np.ndarray((2, 3), dtype=np.float64, buffer=bytearray(49), offset=1)
            for output in (readonly, unaligned, np.empty((2, 6))[:, ::2]):
                with self.assertRaises(ValueError):
                    api.multivariate_sampling.dirichlet(state, alpha, out=dict(samples=output))
            # Original int64 state aliases must be rejected even when exposed as float64.
            with self.assertRaises(ValueError):
                api.multivariate_sampling.dirichlet(state, np.ones(6), out=dict(samples=state._state.view(np.float64)))
            foreign, _ = self.streams(api)
            foreign._library = object()
            with self.assertRaises(TypeError):
                api.multivariate_sampling.dirichlet(foreign, [1., 2.])
            malformed = StateBuffer(state._library, [0]*6)
            with self.assertRaisesRegex(ValueError, 'status 3'):
                api.multivariate_sampling.dirichlet(malformed, np.empty((0, 3)))
            np.testing.assert_array_equal(state.state, before)
            expected = self.compare(api, 'dirichlet', dict(alpha=alpha))
            for order in ('C', 'F'):
                state, _ = self.streams(api)
                samples = np.empty((2, 3), order=order)
                status = np.empty(2, dtype=np.intc)
                result = api.multivariate_sampling.dirichlet(state, alpha, out=dict(samples=samples, draw_status=status))
                self.assertIs(result.outputs['samples'], samples)
                self.assertIs(result.outputs['draw_status'], status)
                np.testing.assert_array_equal(samples, expected.outputs['samples'])
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.multivariate_sampling._bridge, api.multivariate_sampling_batch)

    def test_c_and_cpp_clients(self):
        for api, meta in self.builds:
            folder = Path(meta['folder'])
            lines = ['#include "scifort_generated_multivariate_sampling_batch.h"',
                     '#include <stdint.h>', '#include <string.h>', 'int main(void) {',
                     'int64_t state[6]={12345,12345,12345,12345,12345,12345}, saved[6];',
                     'int status=-1, draw=77; double real_buffer[256]={0}; int int_buffer[256]={0};',
                     'memcpy(saved,state,sizeof(state));']
            for name, spec in api.multivariate_sampling_batch._specs.items():
                dims = [0 if d == 'nbatch' else spec['minimums'][d] for d in spec['dimensions']]
                arguments = []
                for index, arg in enumerate(spec['arguments']):
                    info = spec['metadata'].get(arg, {})
                    arguments.append('&status' if arg == 'status' else 'state' if arg == 'state' else
                                     '&draw' if arg == 'draw_status' else
                                     ('int_buffer' if info['category'] == 'integer' else 'real_buffer')+'+'+str(16*index))
                call = spec['symbol']+'('+','.join([*map(str, dims), *arguments])+');'
                lines += [call, 'if(status!=0 || draw!=77 || memcmp(saved,state,sizeof(state))) return 1;']
                lines += ['memset(state,0,sizeof(state));', call,
                          'if(status!=3 || draw!=77) return 3;', 'memcpy(state,saved,sizeof(state));']
                dims[-1] = -1
                lines += [spec['symbol']+'('+','.join([*map(str, dims), *arguments])+');',
                          'if(status!=1 || draw!=77 || memcmp(saved,state,sizeof(state))) return 2;']
            lines += ['return 0;', '}']
            source = folder/'sampling_client.c'
            source.write_text('\n'.join(lines)+'\n', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_native_single_draw_agreement_and_shape_guard(self):
        for _, meta in self.builds:
            folder = Path(meta['folder'])
            executable = folder/'native_sampling_batch.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_multivariate_sampling_batch_c_api.f90', meta['path'],
                 meta['baseline_library'], '-o', executable])
            run([executable], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_documentation_examples(self):
        contract = (ROOT/'docs/multivariate_sampling_batch_c_api.md').read_text(encoding='utf-8')
        readme = (ROOT/'bindings/python/README.md').read_text(encoding='utf-8')
        section = readme.split('## Parameter-batched multivariate sampling\n', 1)[1]
        for owner, _ in self.builds:
            api = types.SimpleNamespace(multivariate_sampling=owner.multivariate_sampling,
                                        rng=lambda seed: self.streams(owner, seed)[0])
            for source in re.findall(r'```python\n(.*?)```', contract+'\n'+section, re.S):
                exec(compile(source, '<multivariate-sampling-example>', 'exec'), dict(api=api))


if __name__ == '__main__':
    unittest.main()
