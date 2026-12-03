# SPDX-License-Identifier: MIT
"""Typed discrete tensor likelihoods with independent axis and PMF references."""
import ctypes as C
import json
import math
import os
from pathlib import Path
import tempfile
import types
import unittest

import numpy as np

import test_core_probability_special as core
import test_likelihood_discrete as previous
import test_continuous_likelihood_nd as continuous
import test_power_transform_nd_c_api as power
from test_fitting_discrete import FIXTURES, reference
from scifort import _generated
from scifort.likelihood import Likelihoods

ROOT = core.ROOT
METHODS = ('loglikelihood', 'nnlf')


def shaped_reference(family, p, data, axis, keepdims, method):
    logs = np.array([-reference(family, p, [x]) for x in data.ravel()]).reshape(data.shape)
    result = np.sum(logs, axis=axis, keepdims=keepdims)
    return -result if method=='nnlf' else result


def native_slices(bridge, family, method, integer, data, axis, keep, parameters):
    return continuous.native_slices(bridge, family, method+('_int' if integer else ''),
                                    data, axis, keep, parameters)


class DiscreteLikelihoodNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)
        cls.interfaces = []
        for path, meta, _ in cls.builds:
            nd = _generated.Likelihood_nd(C.CDLL(str(path)))
            baseline = os.environ.get('SCIFORT_SPECIAL_BASELINE')
            old_path = Path(baseline).resolve()/'scifort.dll' if baseline else path
            bridge = _generated.Likelihood_bridge(C.CDLL(str(old_path)))
            api = types.SimpleNamespace(likelihood_bridge=bridge)
            api.likelihood = Likelihoods(api)
            cls.interfaces.append((path, meta, nd, bridge, old_path, api))

    def test_all_families_typed_references_axes_and_native_values(self):
        self.assertEqual(len(FIXTURES), 21)
        for _, _, nd, bridge, _, _ in self.interfaces:
            for family, (p, observations, _) in FIXTURES.items():
                for integer in (False, True):
                    kw = previous.parameters(family, p, integer)
                    data = np.resize(observations, 12).reshape(2, 3, 2).astype(np.intc if integer else float)
                    for method in METHODS:
                        fn = getattr(nd, family+'_'+method+('_int' if integer else '')+'_nd')
                        for axis in (None, 0, 1, 2):
                            for keep in (False, True):
                                actual = fn(data, axis=axis, keepdims=keep, **kw)
                                expected = shaped_reference(family, p, data, axis, keep, method)
                                self.assertEqual(actual.status, 0)
                                self.assertEqual(actual.outputs['values'].shape, expected.shape)
                                self.assertEqual(actual.outputs['rank_out'], expected.ndim)
                                np.testing.assert_equal(actual.outputs['out_shape'][:expected.ndim], expected.shape)
                                np.testing.assert_equal(actual.outputs['out_shape'][expected.ndim:], 0)
                                np.testing.assert_allclose(actual.outputs['values'], expected,
                                    rtol=2e-10, atol=2e-10, err_msg=family)
                                native = native_slices(bridge, family, method, integer, data, axis, keep, kw)
                                np.testing.assert_equal(actual.outputs['values'], native)

    def test_ranks_layouts_empty_invalid_models_and_integer_limits(self):
        for _, _, nd, bridge, _, _ in self.interfaces:
            for family in ('binomial', 'nchypergeom_wallenius', 'poisson_binom'):
                p, obs, _ = FIXTURES[family]
                for integer in (False, True):
                    kw = previous.parameters(family, p, integer)
                    for rank in range(1, 16):
                        shape = (3,) if rank==1 else ((2, 3) if rank==2 else (2, 3)+(1,)*(rank-3)+(2,))
                        data = np.resize(obs, math.prod(shape)).reshape(shape).astype(np.intc if integer else float)
                        for method in METHODS:
                            fn = getattr(nd, family+'_'+method+('_int' if integer else '')+'_nd')
                            for axis in (None, *range(rank)):
                                for keep in (False, True):
                                    result = fn(data, axis=axis, keepdims=keep, **kw)
                                    self.assertEqual(result.status, 0)
                                    expected = native_slices(bridge, family, method, integer, data, axis, keep, kw)
                                    np.testing.assert_equal(result.outputs['values'], expected)
            for family, (p, obs, _) in FIXTURES.items():
                for integer in (False, True):
                    kw = previous.parameters(family, p, integer)
                    dtype = np.intc if integer else float
                    for method in METHODS:
                        fn = getattr(nd, family+'_'+method+('_int' if integer else '')+'_nd')
                        for shape in ((0,), (0, 3), (2, 0, 3)):
                            data = np.empty(shape, dtype=dtype)
                            for axis in (None, *range(data.ndim)):
                                result = fn(data, axis=axis, loc=np.nan, **{k:v for k,v in kw.items() if k!='loc'})
                                self.assertEqual(result.status, 0)
                                self.assertEqual(result.outputs['values'].shape, np.sum(data, axis=axis).shape)
                                np.testing.assert_equal(result.outputs['values'], 0.)
                                np.testing.assert_equal(np.signbit(result.outputs['values']), method=='nnlf')
                        data = np.resize(obs, 6).reshape(2, 3).astype(dtype)
                        for variant in (data, data[::-1], np.asfortranarray(data), data.astype('>i4' if integer else '>f8')):
                            result = fn(variant, axis=-1, **kw)
                            np.testing.assert_equal(result.outputs['values'],
                                native_slices(bridge, family, method, integer, variant, -1, False, kw))
            for x in (np.iinfo(np.intc).min, np.iinfo(np.intc).max):
                result = nd.bernoulli_nnlf_int_nd(np.array([[x]], dtype='i8'), p=.4)
                self.assertEqual(result.status, 0)
                self.assertTrue(np.isinf(result.outputs['values']))
            for x in ([1.], [True], np.array([2**31], dtype='i8'), np.array([2**64-1], dtype='u8')):
                with self.assertRaises((ValueError, TypeError)):
                    nd.poisson_nnlf_int_nd(x, mu=2.)
            for n in (True, 5., 2**31, np.uint64(2**64-1)):
                with self.assertRaises((ValueError, TypeError)):
                    nd.binomial_nnlf_int_nd(np.array([1], dtype=np.intc), n=n, p=.4)

    def test_shared_probability_vectors_and_original_alias_checks(self):
        for _, _, nd, bridge, _, _ in self.interfaces:
            for integer in (False, True):
                data = np.array([[0, 1], [2, 0]], dtype=np.intc if integer else float)
                for p in ([], [0.], [1.], [0., 1.], [.1, .7, .2, .8], [-1.], [np.nan]):
                    for method in METHODS:
                        fn = getattr(nd, 'poisson_binom_'+method+('_int' if integer else '')+'_nd')
                        for axis in (None, 0, 1):
                            actual = fn(data, p, axis=axis)
                            self.assertEqual(actual.status, 0)
                            expected = native_slices(bridge, 'poisson_binom', method, integer, data, axis, False,
                                                     dict(p=p, loc=0.))
                            np.testing.assert_equal(actual.outputs['values'], expected)
                        p_array = np.array(p)
                        p_array.flags.writeable = False
                        np.testing.assert_equal(fn(data, p_array).outputs['values'], fn(data, p).outputs['values'])
            data = np.array([[0., 1., 0.], [1., 0., 1.]])
            p = data.ravel()[:2]
            expected = bridge.poisson_binom_nnlf(data.ravel(), p.copy()).outputs['value']
            np.testing.assert_equal(nd.poisson_binom_nnlf_nd(data, p).outputs['values'], expected)
            p = np.array([.2, .4])
            with self.assertRaises(ValueError):
                nd.poisson_binom_nnlf_nd(data, p, axis=1, out=p)
            observations = np.arange(4, dtype='i8').reshape(2, 2)
            with self.assertRaises(ValueError):
                nd.poisson_nnlf_int_nd(observations, mu=2., axis=0, out=observations[0].view('f8'))
            for bad in ([[.2]], ['x'], [True]):
                with self.assertRaises((ValueError, TypeError)):
                    nd.poisson_binom_nnlf_nd(data, bad)
            out = np.empty(2)
            result = nd.poisson_binom_nnlf_nd(data, [.2, .4], axis=1, out=out)
            self.assertIs(result.outputs['values'], out)

    def test_all_raw_status_guards(self):
        maximum = np.iinfo(np.intc).max
        for _, _, nd, _, _, _ in self.interfaces:
            for family, (p, _, _) in FIXTURES.items():
                for integer in (False, True):
                    kw = previous.parameters(family, p, integer)
                    data = np.array([], dtype=np.intc if integer else float)
                    for method in METHODS:
                        fn = getattr(nd, family+'_'+method+('_int' if integer else ''))
                        for dims in ([], [1]*16, [-1, 0], [maximum, 2], [2, 2]):
                            self.assertEqual(fn(data, np.array(dims, dtype=np.intc), **kw).status, 1)
                        self.assertEqual(fn(data, [0, maximum, maximum], axis=1, **kw).status, 1)
                        self.assertEqual(fn(data, [0, maximum, maximum], axis=2, nout=0, **kw).status, 0)
                        for options in ({'axis': -1}, {'axis': 3}, {'keepdims': 2}):
                            self.assertEqual(fn(np.zeros(4, dtype=data.dtype), [2, 2], **kw, **options).status, 2)

    def test_existing_reduction_python_paths(self):
        old = continuous.ContinuousLikelihoodNDTests()
        old.interfaces = self.interfaces
        for name in ('test_all_families_scipy_references_and_native_agreement',
                     'test_all_family_empty_nonfinite_and_invalid_numerical_parameters',
                     'test_python_buffers_errors_defaults_and_aliases'):
            getattr(old, name)()
        transforms = power.PowerTransformNDTests()
        transforms.builds = self.builds
        for name in ('test_all_ranks_axes_and_keepdims', 'test_nan_policies_and_empty_extents',
                     'test_layouts_output_buffers_and_python_errors'):
            getattr(transforms, name)()

    def test_prior_discrete_vector_interfaces(self):
        old = previous.DiscreteLikelihoodTests()
        old.builds = [(old_path, meta, api) for _, meta, _, _, old_path, api in self.interfaces]
        for name in unittest.defaultTestLoader.getTestCaseNames(previous.DiscreteLikelihoodTests):
            getattr(old, name)()

    def test_native_and_all_symbol_c_cpp_clients(self):
        config = json.loads((ROOT/'bindings/cabi_config/discrete_likelihood_nd.json').read_text())
        calls = []
        for family, (p, observations, _) in FIXTURES.items():
            for integer in (False, True):
                kw = previous.parameters(family, p, integer)
                data = np.resize(observations, 6)
                literal = ','.join(str(int(x)) if integer else str(float(x)) for x in data)
                array_type = 'int' if integer else 'double'
                for method in METHODS:
                    name = 'likelihood_nd_'+family+'_'+method+('_int' if integer else '')
                    symbol = config['subroutines'][name]['symbol']
                    cargs = []
                    for arg in previous.ARGS[family]+('loc',):
                        key = 'lambda_' if arg=='lambda' else arg
                        value = kw[key]
                        if family=='poisson_binom' and arg=='p':
                            cargs.append('prob')
                        else:
                            cargs.append(str(int(value)) if integer and arg in previous.INT_ARGS.get(family, ()) else str(float(value)))
                    prefix = '6,2,3,'+('3,' if family=='poisson_binom' else '')+'x,dims,'
                    expected = np.array([-reference(family, p, data[2*j:2*j+2]) for j in range(3)])
                    if method=='nnlf': expected = -expected
                    calls += ['{', f'{array_type} x[6]={{{literal}}};',
                              f'{symbol}({prefix}{",".join(cargs)},1,0,v,shape,&rank,&st);',
                              'if(st || rank!=1 || shape[0]!=3 || shape[1]!=0) return 1;']
                    for j, expected_value in enumerate(expected):
                        tolerance = 2e-10*max(1., abs(expected_value))
                        calls += [f'if(!isfinite(v[{j}]) || fabs(v[{j}]-({float(expected_value).hex()}))>{float(tolerance).hex()}) return 2;']
                    calls += [f'{symbol}(-1,2,3,'+('3,' if family=='poisson_binom' else '')+
                              f'x,dims,{",".join(cargs)},1,0,v,shape,&rank,&st);',
                              'if(st!=1) return 3;', '}']
        for path, meta, _, _, old_path, _ in self.interfaces:
            env = os.environ.copy()
            env['PATH'] = os.pathsep.join([str(path.parent), *meta['dll_directories'], env.get('PATH', '')])
            libraries = [path] if path==old_path else [path, old_path]
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder = Path(directory)
                exe = folder/'native.exe'
                core.run([meta['compiler_path'], *flags, '-I', path.parent,
                          ROOT/'test/test_discrete_likelihood_nd_c_api.f90', *libraries, '-o', exe])
                core.run([exe], env=env)
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double v[3],prob[3]={.2,.4,.7}; int dims[2]={2,3},shape[2],rank,st;\n'
                    +'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    core.run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                              '-I', ROOT/'include', source, path, '-o', exe])
                    core.run([exe], env=env)


if __name__=='__main__':
    unittest.main()
