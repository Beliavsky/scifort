# SPDX-License-Identifier: MIT
"""Remaining 29 single-shape continuous families: references, numerical contracts and C transports."""
from functools import partial
import warnings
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
from build_library import build, FAMILIES as BUILT_FAMILIES
from scifort import Scifort
from test_multivariate_t import run

warnings.filterwarnings('ignore', message='.*erlang.*non-integer.*')

ROOT = Path(__file__).resolve().parents[3]
FAMILIES = ('gompertz',
 'invweibull',
 'genhalflogistic',
 'exponpow',
 'weibull_max',
 'rdist',
 'skewcauchy',
 'dgamma',
 'laplace_asymmetric',
 'foldnorm',
 'foldcauchy',
 'recipinvgauss',
 'exponnorm',
 'wrapcauchy',
 'genextreme',
 'kappa3',
 'halfgennorm',
 'argus',
 'erlang',
 'pearson3',
 'rel_breitwigner',
 'skewnorm',
 'tukeylambda',
 'rice',
 'vonmises',
 'vonmises_line',
 'irwinhall',
 'ksone',
 'kstwo')
SHAPE_NAMES = {'argus': 'chi',
 'dgamma': 'a',
 'erlang': 'a',
 'exponnorm': 'K',
 'exponpow': 'b',
 'foldcauchy': 'c',
 'foldnorm': 'c',
 'genextreme': 'c',
 'genhalflogistic': 'c',
 'gompertz': 'c',
 'halfgennorm': 'beta',
 'invweibull': 'c',
 'irwinhall': 'n',
 'kappa3': 'a',
 'ksone': 'n',
 'kstwo': 'n',
 'laplace_asymmetric': 'kappa',
 'pearson3': 'skew',
 'rdist': 'c',
 'recipinvgauss': 'mu',
 'rel_breitwigner': 'rho',
 'rice': 'b',
 'skewcauchy': 'a',
 'skewnorm': 'a',
 'tukeylambda': 'lam',
 'vonmises': 'kappa',
 'vonmises_line': 'kappa',
 'weibull_max': 'c',
 'wrapcauchy': 'c'}
SHAPES = {'argus': 2.0,
 'dgamma': 2.0,
 'erlang': 2.0,
 'exponnorm': 2.0,
 'exponpow': 2.0,
 'foldcauchy': 2.0,
 'foldnorm': 2.0,
 'genextreme': 0.2,
 'genhalflogistic': 0.5,
 'gompertz': 2.0,
 'halfgennorm': 2.0,
 'invweibull': 2.0,
 'irwinhall': 2.0,
 'kappa3': 2.0,
 'ksone': 2.0,
 'kstwo': 2.0,
 'laplace_asymmetric': 2.0,
 'pearson3': 0.3,
 'rdist': 2.0,
 'recipinvgauss': 2.0,
 'rel_breitwigner': 2.0,
 'rice': 2.0,
 'skewcauchy': 0.3,
 'skewnorm': 2.0,
 'tukeylambda': 0.2,
 'vonmises': 2.0,
 'vonmises_line': 2.0,
 'weibull_max': 2.0,
 'wrapcauchy': 0.4}
METHODS = ('pdf', 'logpdf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
QUANTILES = ('ppf', 'isf')
SIGNED = ('genextreme', 'pearson3', 'skewnorm', 'tukeylambda')
NONNEGATIVE = ('foldnorm', 'foldcauchy', 'rice', 'vonmises', 'vonmises_line')
INTEGER_SHAPES = ('irwinhall', 'ksone', 'kstwo')


def domain_cases(family):
    if family in SIGNED:
        return [-.5, 0., .5], [np.nan, np.inf]
    if family in NONNEGATIVE:
        return [0., .5, 2.], [-1., np.nan, np.inf]
    if family == 'skewcauchy':
        return [-.5, 0., .5], [-1., 1., np.nan, np.inf]
    if family == 'wrapcauchy':
        return [.2, .8], [0., 1., -.1, np.nan, np.inf]
    if family in INTEGER_SHAPES:
        return [1., 2., 5.], [0., -1., .5, 2**31, np.nan, np.inf]
    return [.5, 2.], [0., -1., np.nan, np.inf]


def reviewed_reference(family, method, values, shape, loc=0., scale=1.):
    """SciPy checks with explicit mathematical/native boundary conventions."""
    with np.errstate(all='ignore'):
        expected = np.asarray(getattr(getattr(stats, family), method)(
            values, shape, loc=loc, scale=scale)).copy()
        z = (np.asarray(values)-loc)/scale
        if family == 'invweibull' and method in ('logpdf', 'logcdf'):
            interior = (z > 0) & np.isfinite(z)
            t = z[interior]**(-shape)
            if method == 'logcdf':
                expected[interior] = -t
            else:
                expected[interior] = np.log(shape)-(shape+1)*np.log(z[interior])-t-np.log(scale)
        if family == 'pearson3' and method in QUANTILES and shape != 0:
            q = np.asarray(values)
            endpoint = (q == (0. if shape > 0 else 1.))
            if method == 'isf':
                endpoint = (q == (1. if shape > 0 else 0.))
            expected[endpoint] = loc-2*scale/shape
        if family == 'genhalflogistic' and method in ('pdf', 'logpdf') and shape > 1:
            expected[z == 1/shape] = np.inf
        if family == 'ksone' and method in ('pdf', 'logpdf'):
            if shape > 1:
                expected[z == 0] = 0. if method == 'pdf' else -np.inf
            # At its first interior knot, the one-sided derivatives differ by
            # one. SciFort retains their mean; SciPy 1.15.3 selects the right
            # derivative for n=5. Below that knot CDF = z*(1+z)**(n-1).
            if shape == 5:
                density = (1+1/shape)**(shape-2)*2-.5
                expected[z == 1/shape] = density/scale if method == 'pdf' else np.log(density/scale)
    return expected


class FixedShape:
    """Use one reviewed shape in common interface checks; retain raw C functions."""
    def __init__(self, group, family):
        self.group, self.family = group, family
        self._functions = group._functions

    def __getattr__(self, method):
        return partial(getattr(self.group, method),
                       **{SHAPE_NAMES[self.family]: SHAPES[self.family]})


class RemainingShapeProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_reference_values_and_affine_identities(self):
        self.assertEqual(len(FAMILIES), 29)
        self.assertTrue(set(FAMILIES).issubset(BUILT_FAMILIES))
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = FixedShape(getattr(api, family), family)
                for method in METHODS:
                    values = np.array([.1, .5, .9]) if method in QUANTILES else np.array([-.7, .3, .8, 2.])
                    with self.subTest(family=family, method=method):
                        fn = getattr(group, method)
                        actual = fn(values, loc=.25, scale=1.5)
                        with np.errstate(all='ignore'):
                            expected = reviewed_reference(family, method, values, SHAPES[family], loc=.25, scale=1.5)
                        rtol, atol = 5e-11, 3e-12
                        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)
                        np.testing.assert_array_equal(actual, [fn(v, loc=.25, scale=1.5) for v in values])
                        out = np.empty_like(actual)
                        self.assertIs(fn(values, loc=.25, scale=1.5, out=out), out)
                        np.testing.assert_array_equal(out, actual)
                        transformed = fn(values) if method in QUANTILES else fn((values-.25)/1.5)
                        if method in QUANTILES:
                            transformed = .25+1.5*transformed
                        elif method == 'pdf':
                            transformed = transformed/1.5
                        elif method == 'logpdf':
                            transformed = transformed-np.log(1.5)
                        np.testing.assert_allclose(actual, transformed, rtol=3e-14, atol=3e-14)

    def test_endpoints_invalid_parameters_and_nan(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = FixedShape(getattr(api, family), family)
                for method in METHODS:
                    fn = getattr(group, method)
                    values = np.array([0., 1., -.1, 1.1, np.nan]) if method in QUANTILES else np.array([-np.inf, np.inf, np.nan])
                    with self.subTest(family=family, method=method):
                        with np.errstate(all='ignore'):
                            wanted = reviewed_reference(family, method, values, SHAPES[family])
                        # SciPy 1.15.3 produces NaN at some infinite density inputs.
                        # All these distributions have zero density at either infinity.
                        if method in ('pdf', 'logpdf') and family != 'vonmises':
                            wanted[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                        if family == 'vonmises':
                            # Preserve its principal-branch quantiles and legacy
                            # finite sentinels for the unwrapped circular CDF.
                            huge = np.finfo(float).max
                            endpoints = {
                                'cdf': [-huge, huge, np.nan],
                                'sf': [huge, -huge, np.nan],
                                'logcdf': [np.nan, np.log(huge), np.nan],
                                'logsf': [np.log(huge), np.nan, np.nan],
                                'ppf': [-np.pi, np.pi, np.nan, np.nan, np.nan],
                                'isf': [np.pi, -np.pi, np.nan, np.nan, np.nan],
                            }
                            if method in endpoints:
                                wanted = np.array(endpoints[method])
                        np.testing.assert_array_equal(fn(values), wanted)
                        for kwargs in ({'scale': 0.}, {'scale': -1.}, {'scale': np.inf},
                                       {'scale': np.nan}, {'loc': np.inf}, {'loc': np.nan}):
                            self.assertTrue(np.all(np.isnan(fn([.2, .8], **kwargs))))

    def test_tails_monotonicity_and_quantile_roundtrips(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = FixedShape(getattr(api, family), family)
                q = np.array([1e-6, .01, .5, .99, 1-1e-6])
                lower, upper = group.ppf(q), group.isf(q)
                with self.subTest(family=family):
                    self.assertTrue(np.all(np.diff(lower) > 0))
                    self.assertTrue(np.all(np.diff(upper) < 0))
                    tol = 5e-10
                    np.testing.assert_allclose(group.cdf(lower), q, rtol=tol, atol=3e-13)
                    np.testing.assert_allclose(group.sf(upper), q, rtol=tol, atol=3e-13)
                    np.testing.assert_allclose(group.logcdf(lower), np.log(q), rtol=tol, atol=3e-10)
                    np.testing.assert_allclose(group.logsf(upper), np.log(q), rtol=tol, atol=3e-10)
                    np.testing.assert_allclose(group.cdf(lower)+group.sf(lower), 1., rtol=0, atol=4e-15)
                    self.assertTrue(np.all(group.pdf(lower) >= 0))

    def test_broadcasting_mixed_parameters_and_layout(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                for method in METHODS:
                    fn = getattr(FixedShape(getattr(api, family), family), method)
                    x = np.array([.2, .5, .8])
                    locations = np.array([0., .3, np.nan])[:, None]
                    scales = np.array([1., 2., -1.])[:, None]
                    actual = fn(x, loc=locations, scale=scales)
                    expected = [[fn(v, loc=l, scale=s) for v in x]
                                for l, s in zip(locations[:, 0], scales[:, 0])]
                    np.testing.assert_array_equal(actual, expected)
                    out = np.empty((3, 3))
                    self.assertIs(fn(x, loc=locations, scale=scales, out=out), out)
                    np.testing.assert_array_equal(out, actual)
                    strided = np.repeat(x, 2)[::2]
                    strided.flags.writeable = False
                    np.testing.assert_array_equal(fn(strided), fn(x))
                    np.testing.assert_array_equal(fn(x.astype('>f8')), fn(x))
                    self.assertEqual(fn(np.empty((2, 0))).shape, (2, 0))
                    self.assertEqual(fn(x, loc=np.empty((0, 1))).shape, (0, 3))
                    for bad in ([1+2j], ['x']):
                        with self.assertRaises(TypeError): fn(bad)
                    for output in (np.empty(4), np.empty(3, dtype=np.float32), np.empty(6)[::2], x):
                        with self.assertRaises((TypeError, ValueError)): fn(x, out=output)
                    with self.assertRaises(ValueError): fn(x, scale=np.ones(2))

    def test_raw_c_lengths_null_pointers_and_numerical_status(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = FixedShape(getattr(api, family), family)
                for method in METHODS:
                    _, bulk, elementwise = group._functions[method]
                    x = np.array([.2, .8]); out = np.full(2, 77.)
                    varying = x.ctypes.data_as(C.c_void_p)
                    output = out.ctypes.data_as(C.c_void_p)
                    status = C.c_int(-9)
                    for count in (2**31, C.c_size_t(-1).value):
                        bulk(count, varying, SHAPES[family], 0., 1., output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        elementwise(count, varying, varying, varying, varying, output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        np.testing.assert_array_equal(out, [77., 77.])
                    for arg_x, arg_out in ((None, output), (varying, None)):
                        bulk(2, arg_x, SHAPES[family], 0., 1., arg_out, C.byref(status))
                        self.assertEqual(status.value, 1)
                    bulk(0, None, SHAPES[family], 0., 1., None, C.byref(status))
                    self.assertEqual(status.value, 0)
                    bulk(2, varying, SHAPES[family], 0., -1., output, C.byref(status))
                    self.assertEqual(status.value, 0)
                    self.assertTrue(np.all(np.isnan(out)))

    def test_shape_domains_broadcasting_and_finite_support(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                name = SHAPE_NAMES[family]
                valid, invalid = domain_cases(family)
                shapes = valid+invalid
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(getattr(api, family), method)
                        values = np.array([.2, .8])
                        actual = fn(values, **{name: np.array(shapes)[:, None]})
                        expected = [[fn(x, **{name: a}) for x in values] for a in shapes]
                        np.testing.assert_array_equal(actual, expected)
                        self.assertTrue(np.all(np.isnan(actual[len(valid):])))
                        with np.errstate(all='ignore'):
                            reference = np.array([reviewed_reference(family, method, values, shape)
                                                  for shape in valid])
                        np.testing.assert_allclose(actual[:len(valid)], reference,
                                                   rtol=5e-11, atol=3e-12)
                        with self.assertRaises(TypeError): fn(values, **{name: [1+2j]})
                        with self.assertRaises(ValueError): fn(values, **{name: np.ones(3)})

    def test_related_distribution_identities(self):
        for _, _, api in self.builds:
            x, q = np.array([.2, .8, 2.]), np.array([.1, .5, .9])
            for method in METHODS:
                values = q if method in QUANTILES else x
                pairs = [
                    (api.erlang, {'a': 2.}, api.gamma, {'a': 2.}),
                    (api.foldnorm, {'c': 0.}, api.halfnorm, {}),
                    (api.foldcauchy, {'c': 0.}, api.halfcauchy, {}),
                    (api.rice, {'b': 0.}, api.rayleigh, {}),
                    (api.pearson3, {'skew': 0.}, api.normal, {}),
                    (api.skewnorm, {'a': 0.}, api.normal, {}),
                    (api.genextreme, {'c': 0.}, api.gumbel_r, {}),
                    (api.tukeylambda, {'lam': 0.}, api.logistic, {}),
                    (api.laplace_asymmetric, {'kappa': 1.}, api.laplace, {}),
                    (api.dgamma, {'a': 1.}, api.laplace, {}),
                    (api.halfgennorm, {'beta': 2.}, api.halfnorm, {'scale': 1/np.sqrt(2.)}),
                    (api.rdist, {'c': 3.}, api.semicircular, {}),
                ]
                for left, params, right, other in pairs:
                    np.testing.assert_allclose(getattr(left, method)(values, **params),
                                               getattr(right, method)(values, **other),
                                               rtol=5e-11, atol=3e-12)
            np.testing.assert_allclose(api.recipinvgauss.cdf(x, mu=2.),
                                       api.invgauss.sf(1/x, mu=2.), rtol=5e-11, atol=3e-12)

    def test_genhalflogistic_exact_lower_endpoint(self):
        for _, _, api in self.builds:
            for c in (.5, 1., 2.):
                self.assertEqual(api.genhalflogistic.cdf(3., c=c, loc=3., scale=2.), 0.)
                self.assertEqual(api.genhalflogistic.logcdf(3., c=c, loc=3., scale=2.), -np.inf)
                self.assertEqual(api.genhalflogistic.sf(3., c=c, loc=3., scale=2.), 1.)
                self.assertEqual(api.genhalflogistic.logsf(3., c=c, loc=3., scale=2.), 0.)

    def test_genhalflogistic_likelihood_and_fit_integration(self):
        # Only this numerical module changed. Exercise its likelihood and
        # fixed-bound fit dependents without rerunning other families' fits.
        x = np.array([.2, .4, .7])
        p = [.5, 0., 1.]
        expected = float(np.sum(stats.genhalflogistic.logpdf(x, .5)))
        for _, _, api in self.builds:
            self.assertAlmostEqual(api.likelihood.genhalflogistic_loglikelihood(x, c=.5),
                                   expected, delta=3e-13)
            self.assertEqual(api.censored.genhalflogistic_loglikelihood(
                x, c=.5, left=[0.]), -np.inf)
            self.assertAlmostEqual(api.censored.genhalflogistic_loglikelihood(
                x, c=.5, right=[0.]), expected, delta=3e-13)
            for fn, kwargs in ((api.fit.genhalflogistic, {}),
                               (api.fit.genhalflogistic_censored, {'right': [0.]})):
                fit = fn(x, lower=p, upper=p, **kwargs)
                self.assertTrue(fit.success)
                np.testing.assert_array_equal(fit.params, p)
                self.assertAlmostEqual(fit.nllf, -expected, delta=3e-13)

    def test_circular_and_finite_interval_von_mises(self):
        for _, _, api in self.builds:
            for kappa in (0., 2.):
                x = np.array([-.8, .2, 1.])
                np.testing.assert_allclose(api.vonmises.cdf(x+2*np.pi, kappa=kappa),
                                           api.vonmises.cdf(x, kappa=kappa)+1., rtol=0, atol=3e-14)
                np.testing.assert_allclose(api.vonmises.pdf(x+2*np.pi, kappa=kappa),
                                           api.vonmises.pdf(x, kappa=kappa), rtol=3e-14, atol=0)
                self.assertLess(api.vonmises.sf(3*np.pi, kappa=kappa), 0.)
                self.assertTrue(np.isnan(api.vonmises.logsf(3*np.pi, kappa=kappa)))
                self.assertEqual(api.vonmises_line.cdf(-4., kappa=kappa), 0.)
                self.assertEqual(api.vonmises_line.cdf(4., kappa=kappa), 1.)
                self.assertEqual(api.vonmises_line.pdf(4., kappa=kappa), 0.)

    def test_support_endpoints_across_shape_domains(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                if family == 'vonmises':
                    continue  # Circular endpoints have a separate explicit contract.
                valid, _ = domain_cases(family)
                for shape in valid:
                    for method in METHODS:
                        with self.subTest(family=family, shape=shape, method=method):
                            values = np.array([0., 1., np.nan]) if method in QUANTILES else np.array(
                                [-np.inf, -1., 0., .5, 1., 2., np.inf, np.nan])
                            actual = getattr(getattr(api, family), method)(
                                values, **{SHAPE_NAMES[family]: shape})
                            with np.errstate(all='ignore'):
                                expected = reviewed_reference(family, method, values, shape)
                            if method in ('pdf', 'logpdf'):
                                expected[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                            np.testing.assert_allclose(actual, expected, rtol=5e-11, atol=3e-12)

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_remaining_shape_probability_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family in FAMILIES:
                    for method in METHODS:
                        name = 'scifort_'+family+'_'+method
                        calls += ['{ double x[1]={0.5},shape[1]={'+str(SHAPES[family])+'},loc[1]={0.25},scale[1]={1.5},out[1],v; int st;',
                                  'v='+name+'_f64(x[0],shape[0],loc[0],scale[0]);',
                                  name+'_vec_f64(1,x,shape[0],loc[0],scale[0],out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 1;',
                                  name+'_elementwise_f64(1,x,shape,loc,scale,out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 2; }']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'+
                                  '\n'.join(calls)+'\nreturn 0; }\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I',
                         ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
