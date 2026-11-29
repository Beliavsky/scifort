# SPDX-License-Identifier: MIT
"""Ordinary discrete likelihoods retain native reductions and typed contracts."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import Mock
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import Scifort, ArrayResult
from test_multivariate_t import run
from test_fitting_discrete import FIXTURES, reference

ROOT = Path(__file__).resolve().parents[3]
METHODS = ('loglikelihood', 'nnlf')
ARGS = {
    'bernoulli': ('p',), 'poisson': ('mu',), 'geometric': ('p',),
    'binomial': ('n', 'p'), 'negative_binomial': ('n', 'p'),
    'randint': ('low', 'high'), 'planck': ('lambda',), 'dlaplace': ('a',),
    'logser': ('p',), 'betabinom': ('n', 'a', 'b'), 'hypergeom': ('m', 'n', 'draws'),
    'nhypergeom': ('m', 'n', 'r'), 'boltzmann': ('lambda', 'n'),
    'betanbinom': ('n', 'a', 'b'), 'yulesimon': ('alpha',), 'zipf': ('a',),
    'zipfian': ('a', 'n'), 'skellam': ('mu1', 'mu2'),
    'nchypergeom_fisher': ('m', 'n', 'draws', 'odds'),
    'nchypergeom_wallenius': ('m', 'n', 'draws', 'odds'), 'poisson_binom': ('p',),
}
INT_ARGS = {
    'binomial': ('n',), 'randint': ('low', 'high'), 'betabinom': ('n',),
    'hypergeom': ('m', 'n', 'draws'), 'nhypergeom': ('m', 'n', 'r'),
    'boltzmann': ('n',), 'betanbinom': ('n',), 'zipfian': ('n',),
    'nchypergeom_fisher': ('m', 'n', 'draws'),
    'nchypergeom_wallenius': ('m', 'n', 'draws'),
}


def parameters(family, p, integer=False, python=False):
    result = dict(zip(ARGS[family], p[:-1])) if family != 'poisson_binom' else {'p': p[:-1]}
    result['loc'] = p[-1]
    if integer:
        for name in INT_ARGS.get(family, ()):
            result[name] = int(result[name])
    result = {'lambda_' if k == 'lambda' else k: v for k, v in result.items()}
    if python:
        rename = {'lambda': 'lambda_', 'm': 'M', 'draws': 'N'}
        if family == 'boltzmann': rename['n'] = 'N'
        result = {rename.get(k, k): v for k, v in result.items()}
    return result


class DiscreteLikelihoodTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'): raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_reference_values_integer_real_and_shifted_samples(self):
        for _, _, api in self.builds:
            for family, (p, observations, _) in FIXTURES.items():
                for shift in (0, 2):
                    values = p.copy(); values[-1] += shift
                    data = np.array(observations)+shift
                    nll = reference(family, values, data)
                    for integer in (False, True):
                        obs = data.astype(np.intc if integer else float)
                        for method, sign in (('loglikelihood', -1), ('nnlf', 1)):
                            kw = parameters(family, values, integer, python=True)
                            actual = getattr(api.likelihood, family+'_'+method)(obs, **kw)
                            self.assertAlmostEqual(actual, sign*nll, delta=2e-10*max(1., abs(nll)))
                            low = getattr(api.likelihood_bridge, family+'_'+method+('_int' if integer else ''))(
                                obs, **parameters(family, values, integer))
                            self.assertEqual(low.status, 0)
                            self.assertEqual(actual, low.outputs['value'])

    def test_empty_samples_skip_parameter_validation_and_preserve_zero_sign(self):
        for _, _, api in self.builds:
            for family, (p, _, _) in FIXTURES.items():
                bad = p.copy(); bad[0] = -1.
                for values in (p, bad):
                    for integer in (False, True):
                        data = np.array([], dtype=np.intc if integer else float)
                        for method in METHODS:
                            result = getattr(api.likelihood_bridge, family+'_'+method+('_int' if integer else ''))(
                                data, **parameters(family, values, integer))
                            self.assertEqual(result.status, 0)
                            self.assertEqual(result.outputs['value'], 0.)
                            self.assertEqual(np.signbit(result.outputs['value']), method == 'nnlf')
                            actual = getattr(api.likelihood, family+'_'+method)(
                                data, **parameters(family, values, integer, python=True))
                            self.assertEqual(actual, result.outputs['value'])
                self.assertEqual(getattr(api.likelihood, family+'_nnlf')(
                    [], **{**parameters(family, p, python=True), 'loc': np.nan}), 0.)

    def test_invalid_parameters_and_nonfinite_observations_are_numerical_results(self):
        for _, _, api in self.builds:
            for family, (p, observations, _) in FIXTURES.items():
                bad = p.copy(); bad[0] = -1.
                if family == 'randint': bad[1] = bad[0]
                for integer in (False, True):
                    data = np.array(observations, dtype=np.intc if integer else float)
                    for method in METHODS:
                        low = getattr(api.likelihood_bridge, family+'_'+method+('_int' if integer else ''))(
                            data, **parameters(family, bad, integer))
                        self.assertEqual(low.status, 0); self.assertTrue(np.isnan(low.outputs['value']))
                        actual = getattr(api.likelihood, family+'_'+method)(
                            data, **parameters(family, bad, integer, python=True))
                        self.assertTrue(np.isnan(actual))
                kw = parameters(family, p, python=True)
                for method in METHODS:
                    fn = getattr(api.likelihood, family+'_'+method)
                    self.assertTrue(np.isnan(fn([np.nan], **kw)))
                    self.assertTrue(np.isnan(fn(observations, **{**kw, 'loc': np.nan})))
                    for value in (np.inf, -np.inf, .25):
                        expected = -np.inf if method == 'loglikelihood' else np.inf
                        self.assertEqual(fn([value], **kw), expected)

    def test_real_success_counts_and_parameter_dtype_dispatch(self):
        for _, _, api in self.builds:
            for data in (np.array([0, 1, 2]), np.array([0., 1., 2.])):
                actual = api.likelihood.negative_binomial_nnlf(data, n=2.5, p=.4)
                self.assertAlmostEqual(actual, -stats.nbinom.logpmf(data, 2.5, .4).sum(), delta=1e-11)
                self.assertTrue(np.isnan(api.likelihood.binomial_nnlf(data, n=5.5, p=.4)))
            self.assertAlmostEqual(api.likelihood.binomial_nnlf([0, 1, 2], n=5., p=.4),
                                   -stats.binom.logpmf([0, 1, 2], 5, .4).sum(), delta=1e-11)
            for family in INT_ARGS:
                p, data, _ = FIXTURES[family]
                owner = api.likelihood; original = owner._bridge
                recorder = Mock()
                for method in METHODS:
                    getattr(recorder, family+'_'+method).return_value = ArrayResult(0, {'value': 1.})
                    getattr(recorder, family+'_'+method+'_int').return_value = ArrayResult(0, {'value': 1.})
                owner._bridge = recorder
                try:
                    for method in METHODS:
                        fn = getattr(owner, family+'_'+method)
                        fn(data, **parameters(family, p, True, python=True))
                        getattr(recorder, family+'_'+method+'_int').assert_called_once()
                        fn(data, **parameters(family, p, False, python=True))
                        getattr(recorder, family+'_'+method).assert_called_once()
                finally:
                    owner._bridge = original

    def test_probability_endpoints_and_variable_trial_vectors(self):
        for _, _, api in self.builds:
            for data, p in (([0], 0.), ([1], 1.)):
                self.assertEqual(api.likelihood.bernoulli_nnlf(data, p=p), 0.)
            self.assertEqual(api.likelihood.poisson_nnlf([0], mu=0.), 0.)
            for probs, data in (([0.], [0]), ([1.], [1]), ([0., 1.], [1])):
                self.assertEqual(api.likelihood.poisson_binom_nnlf(data, p=probs), 0.)
            for size in (1, 3, 8, 32):
                probs = np.repeat(np.linspace(.1, .9, size), 2)[::2]
                probs.setflags(write=False)
                data = np.array([0, size//2, size])
                expected = reference('poisson_binom', [*probs, 0.], data)
                self.assertAlmostEqual(api.likelihood.poisson_binom_nnlf(data, p=probs), expected, delta=2e-10)
            for data in ([], np.array([], dtype=np.intc)):
                self.assertEqual(api.likelihood.poisson_binom_nnlf(data, p=[]), 0.)
            for data in ([0], [0.]):
                self.assertTrue(np.isnan(api.likelihood.poisson_binom_nnlf(data, p=[])))
            self.assertTrue(np.isnan(api.likelihood.poisson_binom_nnlf([0], p=[np.nan])))

    def test_input_validation_aliases_strides_and_read_only_arrays(self):
        for _, _, api in self.builds:
            for family, (p, data, _) in FIXTURES.items():
                fn = getattr(api.likelihood, family+'_nnlf'); kw = parameters(family, p, python=True)
                for bad in ([[1]], ['bad'], [1j], np.array([2**31], dtype=np.int64),
                            np.array([2**64-1], dtype=np.uint64), [-1, 2**63], [2**80]):
                    with self.assertRaises((TypeError, ValueError)): fn(bad, **kw)
                for dtype in (int, float):
                    obs = np.repeat(data, 2).astype(dtype)[::2]; obs.setflags(write=False)
                    original = obs.copy(); a = fn(obs, **kw)
                    self.assertAlmostEqual(a, reference(family, p, data), delta=2e-9)
                    np.testing.assert_array_equal(obs, original)
            shared = np.array([0., 1.]); shared.setflags(write=False)
            self.assertEqual(api.likelihood.poisson_binom_nnlf(shared, p=shared), np.inf)
            with self.assertRaises(ValueError): api.likelihood.poisson_binom_nnlf([0], p=[[.2]])
            with self.assertRaises(TypeError): api.likelihood.poisson_binom_nnlf([0], p=[1j])
            with self.assertRaises(ValueError): api.likelihood.binomial_nnlf([0], n=2**40, p=.4)
            with self.assertRaises(TypeError): api.likelihood_bridge.binomial_nnlf_int([0], n=2.5, p=.4)

    def test_raw_c_negative_extent_guards(self):
        for _, _, api in self.builds:
            for family, (p, observations, _) in FIXTURES.items():
                for integer in (False, True):
                    for method in METHODS:
                        name = family+'_'+method+('_int' if integer else '')
                        fn = getattr(api.likelihood_bridge._library, 'scifort_'+name+'_f64')
                        scalar_kw = parameters(family, p, integer)
                        arrays = [np.array(observations, dtype=np.intc if integer else float)]
                        args = [arrays[0].ctypes.data]; types = [C.c_void_p]
                        dims = [len(observations)]
                        if family == 'poisson_binom': dims.append(len(p)-1)
                        for arg, val in scalar_kw.items():
                            if family == 'poisson_binom' and arg == 'p':
                                arrays.append(np.array(val)); args.append(arrays[-1].ctypes.data); types.append(C.c_void_p)
                            else:
                                args.append(val); types.append(C.c_int if integer and arg in INT_ARGS.get(family, ()) else C.c_double)
                        old = fn.argtypes
                        fn.argtypes = [C.c_int]*len(dims)+types+[C.POINTER(C.c_double), C.POINTER(C.c_int)]
                        try:
                            for i in range(len(dims)):
                                bad = dims.copy(); bad[i] = -1
                                value = C.c_double(77.); status = C.c_int(-9)
                                fn(*bad, *args, C.byref(value), C.byref(status))
                                self.assertEqual(status.value, 1); self.assertEqual(value.value, 77.)
                        finally:
                            fn.argtypes = old

    def test_native_c_and_c_cpp_clients(self):
        for path, meta, _ in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder = Path(temporary); env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([meta['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_likelihood_discrete_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, (p, data, _) in FIXTURES.items():
                    for i, value in enumerate(data): calls += [f'x[{i}]={value}; ix[{i}]={value};']
                    for integer in (False, True):
                        kw = parameters(family, p, integer); args = []
                        for name, value in kw.items():
                            if family == 'poisson_binom' and name == 'p':
                                for i, v in enumerate(value): calls.append(f'probs[{i}]={v};')
                                args.append('probs')
                            else: args.append(str(int(value)) if integer and name in INT_ARGS.get(family, ()) else str(value))
                        dims = '3,3' if family == 'poisson_binom' else '3'
                        obs = 'ix' if integer else 'x'; suffix = '_int' if integer else ''
                        for method, sign in (('loglikelihood', -1), ('nnlf', 1)):
                            expected = float(sign*reference(family, p, data))
                            calls += [f'scifort_{family}_{method}{suffix}_f64({dims},{obs},'+','.join(args)+',&v,&st);',
                                      f'if(st || !isfinite(v) || fabs(v-({expected.hex()}))>2e-9) return 1;']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double x[3],probs[3],v;\nint ix[3],st;\n'+'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                         '-I', ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
