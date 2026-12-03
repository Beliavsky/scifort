# SPDX-License-Identifier: MIT
"""All-family multidimensional likelihood transport and independent references."""
import ctypes as C
import math
import os
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
from scipy import stats

import test_core_probability_special as core
import test_likelihood_continuous as previous
from test_fitting import FIXTURES
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.likelihood import Likelihoods

ROOT = core.ROOT
METHODS = ('loglikelihood', 'nnlf')


def native_slices(bridge, family, method, data, axis, keepdims, parameters):
    """Use independent NumPy indexing and the unchanged native vector adapter."""
    fn = getattr(bridge, family+'_'+method)
    if axis is None:
        value = np.asarray(fn(data.ravel(order='F'), **parameters).outputs['value'])
        return value.reshape((1,)*data.ndim) if keepdims else value
    axis %= data.ndim
    shape = data.shape[:axis]+data.shape[axis+1:]
    result = np.empty(shape)
    for index in np.ndindex(shape):
        selection = list(index)
        selection.insert(axis, slice(None))
        result[index] = fn(data[tuple(selection)], **parameters).outputs['value']
    return np.expand_dims(result, axis) if keepdims else result


class ContinuousLikelihoodNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)
        cls.interfaces = []
        for path, meta, full_api in cls.builds:
            nd = _generated.Likelihood_nd(C.CDLL(str(path)))
            baseline = os.environ.get('SCIFORT_SPECIAL_BASELINE')
            old_path = Path(baseline).resolve()/'scifort.dll' if baseline else path
            bridge = _generated.Likelihood_bridge(C.CDLL(str(old_path)))
            api = types.SimpleNamespace(likelihood_bridge=bridge)
            api.likelihood = Likelihoods(api)
            cls.interfaces.append((path, meta, nd, bridge, old_path, api))

    def test_all_families_scipy_references_and_native_agreement(self):
        self.assertEqual(len(FIXTURES), 109)
        data = np.tile([.2, .4, .7], 4).reshape(2, 3, 2)
        for _, _, nd, bridge, _, _ in self.interfaces:
            expected_methods = {family+'_'+method for family in FIXTURES for method in METHODS}
            self.assertEqual(len(expected_methods), 218)
            self.assertTrue(expected_methods <= nd._specs.keys())
            self.assertTrue({name+'_nd' for name in expected_methods} <= nd._reduction_specs.keys())
            for family, fixture in FIXTURES.items():
                p = fixture['params']
                kw = previous.parameters(family, p)
                distribution = getattr(stats, previous.ALIASES.get(family, family))
                logpdf = distribution.logpdf(data, *p[:-2], loc=p[-2], scale=p[-1])
                for method in METHODS:
                    fn = getattr(nd, family+'_'+method+'_nd')
                    for axis in (None, 0, 1, 2):
                        for keep in (False, True):
                            with self.subTest(family=family, method=method, axis=axis, keep=keep):
                                actual = fn(data, axis=axis, keepdims=keep, **kw)
                                expected = np.sum(logpdf, axis=axis, keepdims=keep)
                                if method=='nnlf':
                                    expected = -expected
                                self.assertEqual(actual.status, 0)
                                self.assertEqual(actual.outputs['values'].shape, expected.shape)
                                self.assertEqual(actual.outputs['rank_out'], expected.ndim)
                                np.testing.assert_equal(actual.outputs['out_shape'][:expected.ndim], expected.shape)
                                np.testing.assert_equal(actual.outputs['out_shape'][expected.ndim:], 0)
                                np.testing.assert_allclose(actual.outputs['values'], expected,
                                                           rtol=3e-13, atol=3e-13)
                                native = native_slices(bridge, family, method, data, axis, keep, kw)
                                np.testing.assert_equal(actual.outputs['values'], native)

    def test_every_rank_axis_and_layout(self):
        families = ('normal', 'gamma', 'genhyperbolic', 'truncweibull_min', 'irwinhall', 'exponnorm')
        for _, _, nd, bridge, _, _ in self.interfaces:
            for rank in range(1, 16):
                shape = (3,) if rank==1 else ((2, 3) if rank==2 else (2, 3)+(1,)*(rank-3)+(2,))
                data = np.resize([.2, .4, .7], math.prod(shape)).reshape(shape)
                for family in families:
                    kw = previous.parameters(family, FIXTURES[family]['params'])
                    for method in METHODS:
                        fn = getattr(nd, family+'_'+method+'_nd')
                        for axis in (None, *range(rank)):
                            for keep in (False, True):
                                expected = native_slices(bridge, family, method, data, axis, keep, kw)
                                result = fn(data, axis=axis, keepdims=keep, **kw)
                                self.assertEqual(result.status, 0)
                                np.testing.assert_equal(result.outputs['values'], expected)
                        np.testing.assert_equal(fn(data, axis=-1, **kw).outputs['values'],
                                                fn(data, axis=rank-1, **kw).outputs['values'])

    def test_all_family_empty_nonfinite_and_invalid_numerical_parameters(self):
        for _, _, nd, bridge, _, _ in self.interfaces:
            for family, fixture in FIXTURES.items():
                kw = previous.parameters(family, fixture['params'])
                for method in METHODS:
                    fn = getattr(nd, family+'_'+method+'_nd')
                    for shape in ((0,), (0, 3), (2, 0), (2, 0, 3)):
                        data = np.empty(shape)
                        for axis in (None, *range(data.ndim)):
                            for keep in (False, True):
                                for scale in (kw['scale'], 0., np.nan):
                                    actual = fn(data, axis=axis, keepdims=keep, **dict(kw, scale=scale))
                                    self.assertEqual(actual.status, 0)
                                    self.assertEqual(actual.outputs['values'].shape,
                                                     np.sum(data, axis=axis, keepdims=keep).shape)
                                    np.testing.assert_equal(actual.outputs['values'], 0.)
                                    np.testing.assert_equal(np.signbit(actual.outputs['values']), method=='nnlf')
                    for value in (np.nan, np.inf, -np.inf):
                        data = np.array([[value, .2], [.4, .7]])
                        for axis in (None, 0, 1):
                            actual = fn(data, axis=axis, **kw)
                            expected = native_slices(bridge, family, method, data, axis, False, kw)
                            self.assertEqual(actual.status, 0)
                            np.testing.assert_equal(actual.outputs['values'], expected)
                    for scale in (0., -1., np.nan):
                        result = fn([[.2, .4], [.4, .7]], axis=0, **dict(kw, scale=scale))
                        self.assertEqual(result.status, 0)
                        self.assertTrue(np.isnan(result.outputs['values']).all())

    def test_all_raw_symbols_shapes_options_and_overflow(self):
        maximum = np.iinfo(np.intc).max
        for _, _, nd, _, _, _ in self.interfaces:
            for family, fixture in FIXTURES.items():
                kw = previous.parameters(family, fixture['params'])
                for method in METHODS:
                    fn = getattr(nd, family+'_'+method)
                    for dims, nout in (([], 1), ([1]*16, 1), ([-1, 0], 1),
                                       ([maximum, 2], 1), ([2, 2], 1)):
                        result = fn([], np.array(dims, dtype=np.intc), nout=nout, **kw)
                        self.assertEqual(result.status, 1)
                    for options in ({'axis': -1}, {'axis': 3}, {'keepdims': 2}):
                        self.assertEqual(fn([.2]*4, [2, 2], **options, **kw).status, 2)
                    self.assertEqual(fn([], [0, maximum, maximum], axis=1, **kw).status, 1)
                    result = fn([], [0, maximum, maximum], axis=2, nout=0, **kw)
                    self.assertEqual(result.status, 0)
                    self.assertEqual(result.outputs['values'].size, 0)
                    np.testing.assert_equal(result.outputs['out_shape'], [0, maximum, 0])
                    status, rank = C.c_int(-1), C.c_int(99)
                    output = np.full(1, 77.)
                    dims, shape = np.array([2, 2], dtype=np.intc), np.full(2, 88, dtype=np.intc)
                    flat = np.full(4, .2)
                    ptr = lambda array: array.ctypes.data_as(C.c_void_p)
                    raw = nd._functions[family+'_'+method]
                    raw(-1, 2, 1, ptr(flat), ptr(dims), *fixture['params'], 0, 0,
                        ptr(output), ptr(shape), C.byref(rank), C.byref(status))
                    self.assertEqual(status.value, 1)
                    self.assertEqual(rank.value, 99)
                    np.testing.assert_equal(output, 77.)
                    np.testing.assert_equal(shape, 88)

    def test_python_buffers_errors_defaults_and_aliases(self):
        for _, _, nd, _, _, _ in self.interfaces:
            base = np.arange(1., 25.).reshape(2, 3, 4)/30.
            for data in (base, np.asfortranarray(base), base[::-1, :, ::2],
                         base.transpose(2, 0, 1), base.astype('>f8')):
                expected = -stats.norm.logpdf(data).sum(axis=1, keepdims=True)
                out = np.empty(expected.shape, order='F')
                result = nd.normal_nnlf_nd(data, axis=1, keepdims=True, out=out)
                self.assertIs(result.outputs['values'], out)
                np.testing.assert_allclose(out, expected, rtol=3e-13)
            scalar = np.empty(())
            self.assertIs(nd.normal_nnlf_nd(base, out=scalar).outputs['values'], scalar)
            for kwargs in ({'axis': True}, {'axis': 3}, {'axis': (0, 1)}, {'keepdims': 1},
                           {'axis': 0, 'out': base[0, :, :]}, {'out': np.empty(1)},
                           {'out': np.empty((), dtype='f4')}):
                with self.assertRaises((ValueError, TypeError)):
                    nd.normal_nnlf_nd(base, **kwargs)
            for data in (1., [True], [1j], ['x'], np.ones((1,)*16)):
                with self.assertRaises((ValueError, TypeError)):
                    nd.normal_nnlf_nd(data)
            huge = np.empty((0, np.iinfo(np.intc).max, 2))
            self.assertEqual(nd.normal_nnlf_nd(huge).status, 0)
            with self.assertRaises(ValueError):
                nd.normal_nnlf_nd(huge, axis=0)
            np.testing.assert_allclose(nd.invgauss_nnlf_nd(base, mu_shape=2.).outputs['values'],
                                       -stats.invgauss.logpdf(base, 2.).sum(), rtol=3e-13)
            np.testing.assert_allclose(nd.exponnorm_nnlf_nd(base, k=2.).outputs['values'],
                                       -stats.exponnorm.logpdf(base, 2.).sum(), rtol=3e-13)

    def test_prior_continuous_interfaces(self):
        old = previous.ContinuousLikelihoodTests()
        old.builds = [(old_path, meta, api) for _, meta, _, _, old_path, api in self.interfaces]
        for name in unittest.defaultTestLoader.getTestCaseNames(previous.ContinuousLikelihoodTests):
            getattr(old, name)()

    def test_native_all_symbols_and_c_cpp_clients(self):
        for path, meta, _, _, old_path, _ in self.interfaces:
            env = os.environ.copy()
            env['PATH'] = os.pathsep.join([str(path.parent), *meta['dll_directories'], env.get('PATH', '')])
            libraries = [path] if old_path==path else [path, old_path]
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder = Path(directory)
                exe = folder/'native.exe'
                core.run([meta['compiler_path'], *flags, '-I', path.parent,
                          ROOT/'test/test_continuous_likelihood_nd_c_api.f90', *libraries, '-o', exe])
                core.run([exe], env=env)
                calls = []
                for family, fixture in FIXTURES.items():
                    parameters = ','.join(str(float(v)) for v in fixture['params'])
                    for method in METHODS:
                        calls += [f'scifort_{family}_{method}_reduce_f64(6,2,3,x,dims,{parameters},1,0,v,shape,&rank,&st);',
                                  'if(st || rank!=1 || shape[0]!=3 || shape[1]!=0) return 1;',
                                  f'scifort_{family}_{method}_reduce_f64(-1,2,3,x,dims,{parameters},1,0,v,shape,&rank,&st);',
                                  'if(st!=1) return 2;']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\nint main(void) {\n'
                    'double x[6]={.2,.4,.7,.2,.4,.7},v[3]; int dims[2]={2,3},shape[2],rank,st;\n'
                    +'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    core.run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                              '-I', ROOT/'include', source, path, '-o', exe])
                    core.run([exe], env=env)

    def test_c_cpp_numerical_empty_contracts(self):
        calls = []
        data = np.array([.2, .4, .7, .2, .4, .7]).reshape(2, 3, order='F')
        for family, fixture in FIXTURES.items():
            p = fixture['params']
            distribution = getattr(stats, previous.ALIASES.get(family, family))
            reference = distribution.logpdf(data, *p[:-2], loc=p[-2], scale=p[-1]).sum(axis=0)
            parameters = ','.join(str(float(v)) for v in p)
            for method in METHODS:
                expected = -reference if method=='nnlf' else reference
                self.assertTrue(np.isfinite(expected).all(), family)
                symbol = f'scifort_{family}_{method}_reduce_f64'
                calls += ['dims[0]=2;',
                          f'{symbol}(6,2,3,x,dims,{parameters},1,0,v,shape,&rank,&st);',
                          'if(st || rank!=1 || shape[0]!=3 || shape[1]!=0) return 1;']
                for index, value in enumerate(expected):
                    tolerance = 3e-13*max(1., abs(value))
                    calls += [f'if(!isfinite(v[{index}]) || fabs(v[{index}]-({float(value).hex()}))'
                              f'>{float(tolerance).hex()}) return 2;']
                negative = int(method=='nnlf')
                calls += ['dims[0]=0;',
                          f'{symbol}(0,2,3,x,dims,{parameters},1,1,v,shape,&rank,&st);',
                          'if(st || rank!=2 || shape[0]!=1 || shape[1]!=3) return 3;',
                          f'for(int j=0;j<3;j++) if(v[j]!=0. || (signbit(v[j])!=0)!={negative}) return 4;',
                          'v[0]=77.;',
                          f'{symbol}(0,2,0,x,dims,{parameters},2,0,v,shape,&rank,&st);',
                          'if(st || rank!=1 || shape[0]!=0 || shape[1]!=0 || v[0]!=77.) return 5;']
        for path, meta, _, _, _, _ in self.interfaces:
            env = os.environ.copy()
            env['PATH'] = os.pathsep.join([str(path.parent), *meta['dll_directories'], env.get('PATH', '')])
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder = Path(directory)
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double x[6]={.2,.4,.7,.2,.4,.7},v[3]; int dims[2]={2,3},shape[2],rank,st;\n'
                    +'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    core.run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                              '-I', ROOT/'include', source, path, '-o', exe])
                    core.run([exe], env=env)

    def test_public_group_registration(self):
        class Function:
            pass
        class FakeLibrary:
            def __init__(self): self.symbols = {}
            def __getattr__(self, name): return self.symbols.setdefault(name, Function())
        fake = FakeLibrary()
        with patch.object(Library, '__init__', lambda obj, *args, **kwargs: setattr(obj, '_library', fake)):
            api = Scifort('constructor-registration-only')
        self.assertIsInstance(api.likelihood_nd, _generated.Likelihood_nd)
        self.assertTrue(callable(api.likelihood.normal_nnlf))
        self.assertTrue(callable(api.power_transform.boxcox_llf_nd))


if __name__=='__main__':
    unittest.main()
