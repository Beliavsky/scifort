# SPDX-License-Identifier: MIT
"""Discrete bounded fitting: lattice contracts and native/C/Python agreement."""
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

ROOT = Path(__file__).resolve().parents[3]
# family: (native parameter order, observations, integer coordinate indexes)
FIXTURES = {
    'bernoulli': ([.4, 0.], [0, 1, 1], [1]),
    'poisson': ([2., 0.], [0, 1, 2], [1]),
    'geometric': ([.4, 0.], [1, 2, 3], [1]),
    'binomial': ([5., .4, 0.], [0, 1, 2], [0, 2]),
    'negative_binomial': ([3., .4, 0.], [0, 1, 2], [0, 2]),
    'randint': ([0., 5., 0.], [0, 1, 2], [0, 1, 2]),
    'planck': ([.7, 0.], [0, 1, 2], [1]),
    'dlaplace': ([.7, 0.], [-1, 0, 2], [1]),
    'logser': ([.4, 0.], [1, 2, 3], [1]),
    'betabinom': ([5., 2., 3., 0.], [0, 1, 2], [0, 3]),
    'hypergeom': ([12., 5., 4., 0.], [0, 1, 2], [0, 1, 2, 3]),
    'nhypergeom': ([12., 5., 3., 0.], [0, 1, 2], [0, 1, 2, 3]),
    'boltzmann': ([.7, 5., 0.], [0, 1, 2], [1, 2]),
    'betanbinom': ([3., 2., 4., 0.], [0, 1, 2], [0, 3]),
    'yulesimon': ([2., 0.], [1, 2, 3], [1]),
    'zipf': ([2., 0.], [1, 2, 3], [1]),
    'zipfian': ([2., 5., 0.], [1, 2, 3], [1, 2]),
    'skellam': ([2., 3., 0.], [-1, 0, 2], [2]),
    'nchypergeom_fisher': ([12., 5., 4., 1.5, 0.], [0, 1, 2], [0, 1, 2, 4]),
    'nchypergeom_wallenius': ([12., 5., 4., 1.5, 0.], [0, 1, 2], [0, 1, 2, 4]),
    'poisson_binom': ([.2, .4, .7, 0.], [0, 1, 2], [3]),
}
SCIPY_NAMES = {'geometric': 'geom', 'binomial': 'binom', 'negative_binomial': 'nbinom'}


def reference(family, params, data):
    if family == 'poisson_binom':
        masses = np.array([1.])
        for p in params[:-1]:
            masses = np.convolve(masses, [1-p, p])
        return -np.log(masses[np.asarray(data, dtype=int)-int(params[-1])]).sum()
    distribution = getattr(stats, SCIPY_NAMES.get(family, family))
    return -distribution.logpmf(data, *params[:-1], loc=params[-1]).sum()


class DiscreteFittingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_fixed_parameters_integer_real_and_shifted_lattice(self):
        for _, _, api in self.builds:
            for family, (values, observations, _) in FIXTURES.items():
                for shift in (0, 2):
                    p = np.array(values); p[-1] += shift
                    data = np.array(observations) + shift
                    expected = reference(family, p, data)
                    for dtype in (np.int64, np.float64):
                        with self.subTest(family=family, shift=shift, dtype=dtype):
                            result = getattr(api.fit, family)(data.astype(dtype), lower=p, upper=p)
                            self.assertEqual(result.status, 0); self.assertTrue(result.success)
                            np.testing.assert_array_equal(result.params, p)
                            self.assertAlmostEqual(result.nllf, expected, delta=2e-10*max(1., abs(expected)))

    def test_analytic_optima_and_iteration_limit(self):
        for _, _, api in self.builds:
            cases = [('bernoulli', [0, 1, 1, 0, 1], [.01, 0], [.99, 0], .6),
                     ('poisson', [0, 1, 2, 3, 4], [.01, 0], [8, 0], 2.),
                     ('geometric', [1, 2, 3, 4], [.01, 0], [.99, 0], .4)]
            for family, data, lo, hi, expected in cases:
                result = getattr(api.fit, family)(data, lower=lo, upper=hi, tolerance=1e-10)
                self.assertTrue(result.success)
                self.assertAlmostEqual(result.params[0], expected, delta=3e-7)
            limited = api.fit.poisson([0, 1, 2], lower=[.01, 0], upper=[20, 0],
                                      guess=[19, 0], max_iter=1)
            self.assertEqual(limited.status, 1); self.assertFalse(limited.success)
            self.assertEqual(limited.iterations, 1); self.assertTrue(np.isfinite(limited.nllf))

    def test_all_integer_coordinates_and_native_restrictions(self):
        for _, _, api in self.builds:
            for family, (values, data, indexes) in FIXTURES.items():
                p = np.array(values); lo = p.copy(); hi = p.copy(); guess = p.copy()
                for i in indexes:
                    lo[i] -= .4; hi[i] += .4; guess[i] += .3
                for dtype in (np.intc, float):
                    result = getattr(api.fit, family)(np.array(data, dtype=dtype),
                                                     lower=lo, upper=hi, guess=guess)
                    np.testing.assert_array_equal(result.params, p)
                    self.assertEqual(result.status, 0)
                for i in indexes:
                    bad = p.copy(); bad[i] += .5
                    with self.assertRaises(ValueError):
                        getattr(api.fit, family)(data, lower=bad, upper=bad)

    def test_variable_probability_vectors_endpoints_and_empty_family(self):
        for _, _, api in self.builds:
            for size in (1, 3, 8, 32):
                probs = np.linspace(.1, .9, size); p = np.r_[probs, 0.]
                data = np.array([0, size//2, size])
                for dtype in (int, float):
                    result = api.fit.poisson_binom(data.astype(dtype), lower=p, upper=p)
                    self.assertTrue(result.success)
                    self.assertAlmostEqual(result.nllf, reference('poisson_binom', p, data), delta=2e-10)
            for probs, data in (([0.], [0]), ([1.], [1]), ([0., 1.], [1])):
                p = probs + [0.]
                result = api.fit.poisson_binom(data, lower=p, upper=p)
                self.assertEqual(result.nllf, 0.); self.assertTrue(result.success)
            # Native bounded objective requires at least one probability, unlike an empty convolution.
            result = api.fit.poisson_binom([0], lower=[0.], upper=[0.])
            self.assertEqual(result.status, 3); self.assertFalse(result.success)

    def test_coupled_invalid_domains_and_continuous_regression_smoke(self):
        for _, _, api in self.builds:
            for family in ('hypergeom', 'nhypergeom', 'nchypergeom_fisher', 'nchypergeom_wallenius'):
                p = list(FIXTURES[family][0]); p[0] = 4.  # population smaller than its marked subset
                result = getattr(api.fit, family)([0, 1], lower=p, upper=p)
                self.assertEqual(result.status, 3); self.assertFalse(result.success)
            # The shared facade now dispatches integer observations only for discrete methods.
            result = api.fit.normal([0, 1, 2], lower=[0., 1.], upper=[0., 1.])
            self.assertTrue(result.success)
            self.assertAlmostEqual(result.nllf, -stats.norm.logpdf([0, 1, 2]).sum(), delta=1e-12)
            result = api.fit.exponential_censored([0, 1], right=[2], lower=[0., 1.], upper=[0., 1.])
            self.assertTrue(result.success); self.assertAlmostEqual(result.nllf, 3., delta=1e-12)

    def test_invalid_data_shapes_bounds_controls_and_integer_range(self):
        for _, _, api in self.builds:
            for family, (p, observations, _) in FIXTURES.items():
                fn = getattr(api.fit, family); kw = dict(lower=p, upper=p)
                for data in ([], np.array([], dtype=int), [[1]], [np.nan], [np.inf], [-np.inf]):
                    with self.assertRaises((ValueError, TypeError)):
                        fn(data, **kw)
                for data in (np.array([2**31], dtype=np.int64),
                             np.array([2**64-1], dtype=np.uint64), [-1, 2**63], [2**80]):
                    with self.assertRaises(ValueError): fn(data, **kw)
                for controls in ({'max_iter': 0}, {'tolerance': 0.}, {'tolerance': np.nan},
                                 {'guess': [np.nan]*len(p)}, {'guess': p[:-1]}):
                    with self.assertRaises(ValueError): fn(observations, **kw, **controls)
                lo = np.array(p); lo[0] = np.nan
                with self.assertRaises(ValueError): fn(observations, lower=lo, upper=p)
                # A finite nonlattice observation is retained, rather than truncated to integer.
                result = fn([.25], **kw)
                self.assertEqual(result.status, 3); self.assertFalse(result.success)
                for suffix, data in (('', np.array(observations, dtype=float)),
                                     ('_int', np.array(observations, dtype=np.intc))):
                    low = getattr(api.fit_bridge, family+suffix)
                    bad = low(data, p, p.copy(), p.copy(), has_guess=2)
                    self.assertEqual(bad.status, 2)
                    self.assertTrue(np.isnan(bad.outputs['params']).all())
                    if family != 'poisson_binom':
                        bad = low(data, p[:-1], p[:-1], p[:-1])
                        self.assertEqual(bad.status, 1)

    def test_aliases_strides_owned_results_and_output_buffers(self):
        for _, _, api in self.builds:
            for family, (p, values, _) in FIXTURES.items():
                bounds = np.array(p); bounds.setflags(write=False)
                for dtype, suffix in ((np.intc, '_int'), (float, '')):
                    data = np.repeat(values, 2).astype(dtype)[::2]; data.setflags(write=False)
                    a = getattr(api.fit, family)(data, lower=bounds, upper=bounds, guess=bounds)
                    b = getattr(api.fit, family)(data, lower=bounds, upper=bounds)
                    np.testing.assert_array_equal(a.params, b.params)
                    self.assertFalse(np.shares_memory(a.params, bounds))
                    a.params[:] = 99.; np.testing.assert_array_equal(b.params, p)
                    out = np.zeros(len(p))
                    low = getattr(api.fit_bridge, family+suffix)(
                        data.copy(), bounds.copy(), bounds.copy(), np.full(len(p), np.nan),
                        out={'params': out})
                    self.assertEqual(low.status, 0); self.assertIs(low.outputs['params'], out)
                    np.testing.assert_array_equal(out, p)

    def test_raw_c_dimension_guards(self):
        for _, _, api in self.builds:
            for family, (p, _, _) in FIXTURES.items():
                for suffix in ('', '_int'):
                    fn = getattr(api.fit_bridge._library, 'scifort_'+family+'_fit'+suffix+'_f64')
                    fn.argtypes = [C.c_int]*2+[C.c_void_p]*4+[C.c_int, C.c_int, C.c_double,
                        C.c_void_p, C.POINTER(C.c_double)]+[C.POINTER(C.c_int)]*5
                    fn.restype = None
                    arrays = [np.zeros(1, dtype=np.intc if suffix else float)]
                    arrays += [np.array(p) for _ in range(3)]
                    for n, k in ((-1, len(p)), (1, -1), (1, 0)):
                        out = np.full(len(p), 77.); nll = C.c_double(88.)
                        ints = [C.c_int(99) for _ in range(5)]
                        fn(n, k, *[a.ctypes.data for a in arrays], 0, 8, 1e-7, out.ctypes.data,
                           C.byref(nll), *[C.byref(v) for v in ints])
                        self.assertEqual(ints[-1].value, 1)
                        np.testing.assert_array_equal(out, 77.)
                        self.assertEqual(nll.value, 88.)
                        self.assertEqual([v.value for v in ints[:-1]], [99]*4)

    def test_native_c_and_c_cpp_clients(self):
        for path, meta, api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder = Path(temporary); env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([meta['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_fit_discrete_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, (p, data, _) in FIXTURES.items():
                    k = len(p); expected = reference(family, p, data)
                    for i, value in enumerate(p): calls.append(f'lo[{i}]=hi[{i}]=g[{i}]={value};')
                    for i, value in enumerate(data): calls.append(f'x[{i}]={value}; ix[{i}]={value};')
                    for suffix, obs in (('', 'x'), ('_int', 'ix')):
                        calls += [f'scifort_{family}_fit{suffix}_f64(3,{k},{obs},lo,hi,g,0,8,1e-7,p,&nll,&it,&ev,&fs,&ok,&st);',
                                  f'if(st || fs || !ok || !isfinite(nll) || fabs(nll-({expected.hex()}))>2e-9) return 1;']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double x[3],lo[5],hi[5],g[5],p[5],nll;\nint ix[3],it,ev,fs,ok,st;\n'
                    +'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                         '-I', ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
