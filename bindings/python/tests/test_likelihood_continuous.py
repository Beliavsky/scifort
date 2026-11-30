# SPDX-License-Identifier: MIT
"""Ordinary continuous likelihoods preserve native reductions and numerical domains."""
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
from test_fitting import FIXTURES, SHAPE_NAMES

ROOT = Path(__file__).resolve().parents[3]
METHODS = ('loglikelihood', 'nnlf')
ALIASES = {'normal': 'norm', 'exponential': 'expon', 'weibull': 'weibull_min', 'lognormal': 'lognorm'}
DATA = np.array([.2, .4, .7])


def parameters(family, values, python=False):
    result = dict(zip(SHAPE_NAMES.get(family, []), values[:-2]))
    result.update(loc=values[-2], scale=values[-1])
    if python:
        rename = {'mu_shape': 'mu'} if family in ('invgauss', 'recipinvgauss') else {'k': 'K'} if family == 'exponnorm' else {}
        result = {rename.get(k, k): v for k, v in result.items()}
    return result


def reference(family, values, data):
    distribution = getattr(stats, ALIASES.get(family, family))
    return -float(np.sum(distribution.logpdf(data, *values[:-2], loc=values[-2], scale=values[-1])))


class ContinuousLikelihoodTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'): raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_all_families_scipy_references_and_affine_transform(self):
        self.assertEqual(stats.levy_stable.parameterization, 'S1')
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                p = fixture['params']
                expected = reference(family, p, DATA)
                for method, sign in (('loglikelihood', -1), ('nnlf', 1)):
                    fn = getattr(api.likelihood, family+'_'+method)
                    actual = fn(DATA, **parameters(family, p, python=True))
                    np.testing.assert_allclose(actual, sign*expected, rtol=3e-13, atol=3e-13, err_msg=family)
                    low = getattr(api.likelihood_bridge, family+'_'+method)(DATA, **parameters(family, p))
                    self.assertEqual(low.status, 0); self.assertEqual(low.outputs['value'], actual)
                    shifted = list(p); shifted[-2] = 2*p[-2]+3; shifted[-1] = 2*p[-1]
                    transformed = fn(2*DATA+3, **parameters(family, shifted, python=True))
                    np.testing.assert_allclose(transformed, sign*(expected+len(DATA)*np.log(2.)),
                                               rtol=2e-10, atol=2e-10, err_msg=family)

    def test_empty_samples_invalid_parameters_and_zero_sign(self):
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                p = fixture['params']
                for method in METHODS:
                    fn = getattr(api.likelihood, family+'_'+method)
                    for dtype in (float, int):
                        for scale in (p[-1], 0., np.nan):
                            kw = parameters(family, p, python=True); kw['scale'] = scale
                            value = fn(np.array([], dtype=dtype), **kw)
                            self.assertEqual(value, 0.)
                            self.assertEqual(np.signbit(value), method == 'nnlf')

    def test_invalid_scale_and_nonfinite_location_are_numerical_results(self):
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                for method in METHODS:
                    for scale in (0., -1., np.nan):
                        kw = parameters(family, fixture['params']); kw['scale'] = scale
                        low = getattr(api.likelihood_bridge, family+'_'+method)(DATA, **kw)
                        self.assertEqual(low.status, 0)
                        self.assertTrue(np.isnan(low.outputs['value']), (family, scale))
                    kw = parameters(family, fixture['params'], python=True); kw['loc'] = np.nan
                    self.assertTrue(np.isnan(getattr(api.likelihood, family+'_'+method)(DATA, **kw)), family)

    def test_scalar_sum_integer_observations_and_negative_nnlf(self):
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                p = fixture['params']; kw = parameters(family, p, python=True)
                fn = getattr(api.likelihood, family+'_nnlf')
                value = fn(DATA, **kw)
                separate = sum(fn([x], **kw) for x in DATA)
                self.assertAlmostEqual(value, separate, delta=2e-12*max(1., abs(value)))
            for observations in ([0, 1, 2], np.array([0, 1, 2], dtype=np.int64),
                                 np.array([2**32], dtype=np.uint64)):
                actual = api.likelihood.normal_nnlf(observations)
                self.assertAlmostEqual(actual, -stats.norm.logpdf(observations).sum(),
                                       delta=1e-12*max(1., abs(actual)))
            actual = api.likelihood.normal_nnlf([0.], scale=.01)
            self.assertLess(actual, 0.)
            self.assertAlmostEqual(actual, -stats.norm.logpdf(0., scale=.01), delta=1e-12)

    def test_tails_endpoints_and_integer_shape_validation(self):
        cases = [('normal', [-30., 30.], {}), ('exponential', [40., 800.], {}),
                 ('t', [1e5], {'df': 5.}), ('lognormal', [1e50], {'s': 2.}),
                 ('gamma', [1e3], {'a': 2.})]
        for _, _, api in self.builds:
            for family, data, kw in cases:
                scipy = getattr(stats, ALIASES.get(family, family))
                actual = getattr(api.likelihood, family+'_nnlf')(data, **kw)
                expected = -scipy.logpdf(data, **kw).sum()
                self.assertAlmostEqual(actual, expected, delta=1e-10*max(1., abs(expected)))
            self.assertEqual(api.likelihood.exponential_nnlf([-1.]), np.inf)
            self.assertEqual(api.likelihood.beta_nnlf([0.], a=.5, b=2.), -np.inf)
            self.assertEqual(api.likelihood.beta_nnlf([0.], a=2., b=3.), np.inf)
            self.assertTrue(np.isnan(api.likelihood.normal_nnlf([np.nan])))
            for family in ('irwinhall', 'ksone', 'kstwo'):
                self.assertTrue(np.isnan(getattr(api.likelihood, family+'_nnlf')([.2], n=2.5)))
            self.assertEqual(api.likelihood.normal_nnlf([1., 2.]),
                             api.likelihood.t_nnlf([1., 2.], df=np.inf))

    def test_rayleigh_and_kolmogorov_infinite_density_limits(self):
        for _, _, api in self.builds:
            for family in ('rayleigh', 'kstwobign'):
                for method, expected in (('loglikelihood', -np.inf), ('nnlf', np.inf)):
                    fn = getattr(api.likelihood, family+'_'+method)
                    self.assertEqual(fn([.5, np.inf]), expected)
                    self.assertTrue(np.isnan(fn([.5, np.inf], scale=-1.)))

    def test_input_types_ranks_aliases_strides_and_defaults(self):
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                fn = getattr(api.likelihood, family+'_nnlf'); kw = parameters(family, fixture['params'], python=True)
                for bad in ([[1.]], ['bad'], [1j]):
                    with self.assertRaises((TypeError, ValueError)): fn(bad, **kw)
                view = np.repeat(DATA, 2)[::2]; view.setflags(write=False)
                result = fn(view, **kw)
                self.assertAlmostEqual(result, reference(family, fixture['params'], DATA),
                                       delta=2e-10*max(1., abs(result)))
                np.testing.assert_array_equal(view, DATA)
            shared = np.array([.2, .4, .7])
            scalar_view = shared[:1].reshape(())
            self.assertEqual(api.likelihood.normal_nnlf(shared, loc=scalar_view),
                             api.likelihood.normal_nnlf(shared, loc=.2))
            self.assertAlmostEqual(api.likelihood.invgauss_nnlf(DATA, mu=2.),
                                   -stats.invgauss.logpdf(DATA, mu=2.).sum(), delta=1e-12)
            self.assertAlmostEqual(api.likelihood.exponnorm_nnlf(DATA, K=2.),
                                   -stats.exponnorm.logpdf(DATA, K=2.).sum(), delta=1e-12)
            # Existing discrete dispatch is independent of the continuous binary64 path.
            self.assertAlmostEqual(api.likelihood.poisson_nnlf([0, 1, 2], mu=2.),
                                   -stats.poisson.logpmf([0, 1, 2], 2.).sum(), delta=1e-12)

    def test_raw_c_negative_extent_preserves_output(self):
        for _, _, api in self.builds:
            for family, fixture in FIXTURES.items():
                p = fixture['params']
                for method in METHODS:
                    fn = getattr(api.likelihood_bridge._library, 'scifort_'+family+'_'+method+'_f64')
                    old = fn.argtypes
                    fn.argtypes = [C.c_int, C.c_void_p]+[C.c_double]*len(p)+[C.POINTER(C.c_double), C.POINTER(C.c_int)]
                    try:
                        value = C.c_double(77.); status = C.c_int(-9)
                        fn(-1, DATA.ctypes.data, *p, C.byref(value), C.byref(status))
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
                     ROOT/'test/test_likelihood_continuous_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, fixture in FIXTURES.items():
                    p = fixture['params']; expected = reference(family, p, DATA)
                    args = ','.join(str(float(v)) for v in p)
                    for method, sign in (('loglikelihood', -1), ('nnlf', 1)):
                        calls += [f'scifort_{family}_{method}_f64(3,x,{args},&v,&st);',
                                  f'if(st || !isfinite(v) || fabs(v-({float(sign*expected).hex()}))>2e-9) return 1;']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double x[3]={.2,.4,.7},v;\nint st;\n'+'\n'.join(calls)+'\nreturn 0;\n}\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                         '-I', ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
