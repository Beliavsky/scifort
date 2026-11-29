# SPDX-License-Identifier: MIT
"""Univariate batch samples and exact native stream advancement across 130 families."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import Scifort
from test_multivariate_t import run
from sampling_cases import CASES

ROOT = Path(__file__).resolve().parents[3]


def native_parameters(case):
    # Parameter dictionaries retain the reviewed native positional order.
    return dict(zip(case['native_names'], case['parameters'].values()))


class SamplingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_all_families_replay_split_empty_and_low_level(self):
        self.assertEqual(len(CASES), 130)
        for _, _, api in self.builds:
            for family, case in CASES.items():
                with self.subTest(family=family):
                    method = getattr(api.sampling, family)
                    state = api.rng(12345); reference = api.rng(12345)
                    saved = state.state
                    self.assertEqual(method(state, 0, **case['parameters']).shape, (0,))
                    np.testing.assert_array_equal(state.state, saved)
                    actual = method(state, 2, **case['parameters'])
                    expected = np.concatenate([method(reference, 1, **case['parameters']),
                                               method(reference, 1, **case['parameters'])])
                    np.testing.assert_array_equal(actual, expected)
                    np.testing.assert_array_equal(state.state, reference.state)
                    self.assertEqual(actual.dtype, np.dtype(np.float64))
                    self.assertTrue(np.all(np.isfinite(actual)))
                    state.set_state(saved)
                    out = np.empty(2)
                    self.assertIs(method(state, 2, out=out, **case['parameters']), out)
                    np.testing.assert_array_equal(out, actual)
                    reference.set_state(saved)
                    low = getattr(api.sampling_bridge, family)(
                        reference, n_samples=2, **native_parameters(case))
                    self.assertEqual(low.status, 0)
                    np.testing.assert_array_equal(low.outputs['samples'], actual)
                    np.testing.assert_array_equal(state.state, reference.state)

    def test_invalid_parameters_do_not_advance(self):
        for _, _, api in self.builds:
            for family, case in CASES.items():
                params = case['parameters'].copy()
                if 'scale' in params: params['scale'] = -1.
                elif family == 'poisson_binom': params['p'] = [-1., .4, .7]
                elif family == 'randint': params['high'] = params['low']
                else: params[next(iter(params))] = -1.
                state = api.rng(7); saved = state.state
                with self.subTest(family=family):
                    actual = getattr(api.sampling, family)(state, 2, **params)
                    self.assertTrue(np.all(np.isnan(actual)))
                    np.testing.assert_array_equal(state.state, saved)

    def test_output_validation_and_state_ownership(self):
        for path, meta, api in self.builds:
            state = api.rng(7); saved = state.state
            for size in (-1, 2**31, True, 1.2):
                with self.assertRaises((ValueError, TypeError)):
                    api.sampling.normal(state, size)
            readonly = np.empty(2); readonly.flags.writeable = False
            for out in (np.empty(3), np.empty(2, dtype=np.float32), np.empty((2, 1)),
                        np.empty(4)[::2], readonly, state._state.view(np.float64)[:2]):
                with self.assertRaises((ValueError, TypeError)):
                    api.sampling.normal(state, 2, out=out)
            other = Scifort(path, dll_directories=meta['dll_directories'])
            with self.assertRaises(TypeError):
                api.sampling.normal(other.rng(7), 2)
            with self.assertRaises(TypeError):
                api.sampling.normal(saved, 2)
            for p in (np.ones((2, 1)), ['x'], [1+2j]):
                with self.assertRaises((ValueError, TypeError)):
                    api.sampling.poisson_binom(state, 2, p=p)
            out = np.empty(3)
            with self.assertRaises(ValueError):
                api.sampling.poisson_binom(state, 3, p=out, out=out)
            np.testing.assert_array_equal(state.state, saved)
            invalid = api.rng(7); invalid._state[:] = 0
            out = np.full(2, 77.)
            with self.assertRaises(ValueError):
                api.sampling.normal(invalid, 2, out=out)
            np.testing.assert_array_equal(out, [77., 77.])
            np.testing.assert_array_equal(invalid.state, np.zeros(6, dtype=np.int64))

    def test_special_stream_consumption_and_uniform_compatibility(self):
        for _, _, api in self.builds:
            state = api.rng(8); reference = api.rng(8)
            np.testing.assert_array_equal(api.sampling.uniform(state, 5), reference.uniform(5))
            np.testing.assert_array_equal(state.state, reference.state)
            for p, count in (([], 0), ([0., 1., .5], 9)):
                state = api.rng(8); reference = api.rng(8)
                actual = api.sampling.poisson_binom(state, 3, p=p, loc=2.)
                reference.uniform(count)
                np.testing.assert_array_equal(state.state, reference.state)
                if p:
                    self.assertTrue(np.all((actual >= 2) & (actual <= 2+len(p))))
                else:
                    self.assertTrue(np.all(np.isnan(actual)))
            state = api.rng(8); reference = api.rng(8)
            actual = api.sampling.nchypergeom_wallenius(state, 2, M=12, n=0, N=4, odds=2.)
            np.testing.assert_array_equal(actual, [0., 0.])
            np.testing.assert_array_equal(state.state, reference.state)
            p = np.array([.2, 99., .4, 99., .7])[::2]
            p.flags.writeable = False
            state = api.rng(8); reference = api.rng(8)
            np.testing.assert_array_equal(
                api.sampling.poisson_binom(state, 4, p=p),
                api.sampling.poisson_binom(reference, 4, p=[.2, .4, .7]))
            np.testing.assert_array_equal(state.state, reference.state)

    def test_independent_inverse_cdf_references_and_probability_endpoints(self):
        names = {'normal': 'norm', 'exponential': 'expon', 'geometric': 'geom',
                 'binomial': 'binom', 'negative_binomial': 'nbinom'}
        families = ('normal', 'uniform', 'exponential', 'laplace', 'cauchy', 'logistic',
                    'rayleigh', 'gamma', 'beta', 't', 'bernoulli', 'binomial',
                    'poisson', 'geometric', 'negative_binomial')
        for _, _, api in self.builds:
            for family in families:
                state = api.rng(91); reference = api.rng(91)
                params = CASES[family]['parameters']; values = list(params.values())
                q = reference.uniform(8)
                distribution = getattr(stats, names.get(family, family))
                count = 2 if 'scale' in params else 1
                kwargs = {'loc': params['loc']}
                if 'scale' in params: kwargs['scale'] = params['scale']
                expected = distribution.ppf(q, *values[:-count], **kwargs)
                actual = getattr(api.sampling, family)(state, 8, **params)
                np.testing.assert_allclose(actual, expected, rtol=5e-11, atol=5e-12)
                np.testing.assert_array_equal(state.state, reference.state)
            for probability in (0., 1.):
                state = api.rng(7); reference = api.rng(7)
                actual = api.sampling.binomial(state, 4, n=5, p=probability, loc=2.)
                np.testing.assert_array_equal(actual, np.full(4, 2.+5*probability))
                reference.uniform(4)
                np.testing.assert_array_equal(state.state, reference.state)

    def test_raw_c_guards_preserve_output_and_state(self):
        for _, _, api in self.builds:
            for family, case in CASES.items():
                fn = getattr(api.sampling_bridge._library, 'scifort_'+family+'_rvs_array_f64')
                params = native_parameters(case)
                p = np.asarray(params.get('p', []), dtype=np.float64) if family == 'poisson_binom' else None
                types = [C.c_int] + ([C.c_int] if p is not None else [])
                types += [C.c_void_p, C.c_void_p]
                types += [C.c_void_p if name == 'p' and p is not None else C.c_double for name in params]
                types += [C.POINTER(C.c_int)]
                old = fn.argtypes; fn.argtypes = types
                try:
                    cases = [(-1, 3, False, 1), (2, 3, True, 4), (0, 3, True, 4)]
                    if p is not None: cases.append((2, -1, False, 1))
                    for extent, n_prob, corrupt, expected in cases:
                        state = api.rng(7).state
                        if corrupt: state[:] = 0
                        saved = state.copy(); out = np.full(2, 77.); status = C.c_int(-9)
                        args = [extent] + ([n_prob] if p is not None else [])
                        args += [state.ctypes.data, out.ctypes.data]
                        args += [p.ctypes.data if name == 'p' and p is not None else v
                                 for name, v in params.items()]
                        fn(*args, C.byref(status))
                        self.assertEqual(status.value, expected, family)
                        np.testing.assert_array_equal(out, [77., 77.])
                        np.testing.assert_array_equal(state, saved)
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
                     ROOT/'test/test_sampling_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, case in CASES.items():
                    params = native_parameters(case)
                    args = ['2'] + (['3'] if family == 'poisson_binom' else []) + ['state', 'x']
                    args += ['p' if isinstance(v, list) else str(float(v)) for v in params.values()]
                    calls += ['scifort_rng_seed_i64(12345,state,&st);',
                              'scifort_'+family+'_rvs_array_f64('+','.join(args)+',&st);',
                              'if(st || !isfinite(x[0]) || !isfinite(x[1])) return 1;']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'int64_t state[6]; double x[2],p[3]={.2,.4,.7}; int st;\n'+
                    '\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                         '-I', ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
