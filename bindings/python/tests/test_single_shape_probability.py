# SPDX-License-Identifier: MIT
"""Twenty single-shape continuous families: references, numerical contracts and C transports."""
from functools import partial
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np
from scipy import stats
from scipy.special import log_ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import build, FAMILIES as BUILT_FAMILIES
from scifort import Scifort
from test_multivariate_t import run

ROOT = Path(__file__).resolve().parents[3]
FAMILIES = ('pareto',
 'powerlaw',
 'triang',
 'genpareto',
 'lomax',
 'chi',
 'invgamma',
 'invgauss',
 'loglaplace',
 'bradford',
 'truncexpon',
 'fisk',
 'dweibull',
 'alpha',
 'fatiguelife',
 'genlogistic',
 'gennorm',
 'nakagami',
 'powernorm',
 'loggamma')
SHAPE_NAMES = {'alpha': 'a',
 'bradford': 'c',
 'chi': 'df',
 'dweibull': 'c',
 'fatiguelife': 'c',
 'fisk': 'c',
 'genlogistic': 'c',
 'gennorm': 'beta',
 'genpareto': 'c',
 'invgamma': 'a',
 'invgauss': 'mu',
 'loggamma': 'c',
 'loglaplace': 'c',
 'lomax': 'c',
 'nakagami': 'nu',
 'pareto': 'b',
 'powerlaw': 'a',
 'powernorm': 'c',
 'triang': 'c',
 'truncexpon': 'b'}
SHAPES = {'alpha': 2.0,
 'bradford': 2.0,
 'chi': 2.0,
 'dweibull': 2.0,
 'fatiguelife': 2.0,
 'fisk': 2.0,
 'genlogistic': 2.0,
 'gennorm': 2.0,
 'genpareto': 0.3,
 'invgamma': 2.0,
 'invgauss': 2.0,
 'loggamma': 2.0,
 'loglaplace': 2.0,
 'lomax': 2.0,
 'nakagami': 2.0,
 'pareto': 2.0,
 'powerlaw': 2.0,
 'powernorm': 2.0,
 'triang': 0.4,
 'truncexpon': 2.0}
METHODS = ('pdf', 'logpdf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
QUANTILES = ('ppf', 'isf')


class FixedShape:
    """Use one reviewed shape in common interface checks; retain raw C functions."""
    def __init__(self, group, family):
        self.group, self.family = group, family
        self._functions = group._functions

    def __getattr__(self, method):
        return partial(getattr(self.group, method),
                       **{SHAPE_NAMES[self.family]: SHAPES[self.family]})


class SingleShapeProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_reference_values_and_affine_identities(self):
        self.assertEqual(len(FAMILIES), 20)
        self.assertTrue(set(FAMILIES).issubset(BUILT_FAMILIES))
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = FixedShape(getattr(api, family), family)
                reference = getattr(stats, family)
                for method in METHODS:
                    values = np.array([.1, .5, .9]) if method in QUANTILES else np.array([-.7, .3, .8, 2.])
                    with self.subTest(family=family, method=method):
                        fn = getattr(group, method)
                        actual = fn(values, loc=.25, scale=1.5)
                        with np.errstate(all='ignore'):
                            expected = getattr(reference, method)(values, SHAPES[family], loc=.25, scale=1.5)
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
                reference = getattr(stats, family)
                for method in METHODS:
                    fn = getattr(group, method)
                    values = np.array([0., 1., -.1, 1.1, np.nan]) if method in QUANTILES else np.array([-np.inf, np.inf, np.nan])
                    with self.subTest(family=family, method=method):
                        with np.errstate(all='ignore'):
                            wanted = getattr(reference, method)(values, SHAPES[family])
                        # SciPy 1.15.3 produces NaN at some infinite density inputs.
                        # All these distributions have zero density at either infinity.
                        if method in ('pdf', 'logpdf'):
                            wanted[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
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

    def test_shape_broadcasting_domains_and_boundary_shapes(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                group = getattr(api, family)
                name = SHAPE_NAMES[family]
                valid = [-.25, 0., .3] if family == 'genpareto' else (
                    [0., .4, 1.] if family == 'triang' else [.5, 2.])
                shapes = valid+[np.nan, np.inf]
                if family == 'triang':
                    shapes.extend([-.1, 1.1])
                elif family != 'genpareto':
                    shapes.extend([0., -1.])
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(group, method)
                        x = np.array([.2, .8])
                        params = {name: np.array(shapes)[:, None]}
                        actual = fn(x, **params)
                        expected = [[fn(v, **{name: a}) for v in x] for a in shapes]
                        np.testing.assert_array_equal(actual, expected)
                        self.assertTrue(np.all(np.isnan(actual[len(valid):])))
                        with np.errstate(all='ignore'):
                            reference = getattr(getattr(stats, family), method)(
                                x, np.array(valid)[:, None])
                        np.testing.assert_allclose(actual[:len(valid)], reference,
                                                   rtol=5e-11, atol=3e-12)
                        with self.assertRaises(TypeError): fn(x, **{name: [1+2j]})
                        with self.assertRaises(ValueError): fn(x, **{name: np.ones(3)})

    def test_related_distribution_identities(self):
        for _, _, api in self.builds:
            x = np.array([.3, .8, 2.])
            q = np.array([.1, .5, .9])
            for method in METHODS:
                values = q if method in QUANTILES else x
                pairs = [
                    (getattr(api.genpareto, method)(values, c=0.),
                     getattr(api.exponential, method)(values)),
                    (getattr(api.chi, method)(values, df=2.),
                     getattr(api.rayleigh, method)(values)),
                    (getattr(api.invgauss, method)(values, mu=1.),
                     getattr(api.wald, method)(values)),
                    (getattr(api.gennorm, method)(values, beta=2.),
                     getattr(api.normal, method)(values, scale=1/np.sqrt(2.))),
                    (getattr(api.nakagami, method)(values, nu=.5),
                     getattr(api.halfnorm, method)(values)),
                    (getattr(api.fisk, method)(values, c=1.),
                     getattr(api.lomax, method)(values, c=1.)),
                ]
                for left, right in pairs:
                    np.testing.assert_allclose(left, right, rtol=5e-11, atol=3e-12)
            np.testing.assert_allclose(api.loggamma.cdf(x, c=2.), api.gamma.cdf(np.exp(x), a=2.),
                                       rtol=5e-11, atol=3e-12)

    def test_support_endpoints_and_shape_dependent_density_limits(self):
        for _, _, api in self.builds:
            for family in FAMILIES:
                shapes = [-.5, 0., .5] if family == 'genpareto' else (
                    [0., .5, 1.] if family == 'triang' else [.5, 2.])
                for shape in shapes:
                    for method in METHODS:
                        with self.subTest(family=family, shape=shape, method=method):
                            values = np.array([0., 1., np.nan]) if method in QUANTILES else np.array(
                                [-np.inf, -.1, 0., .5, 1., 2., np.inf, np.nan])
                            if family == 'powerlaw' and method in ('pdf', 'logpdf'):
                                values = np.append(values, 1e-12)
                            actual = getattr(getattr(api, family), method)(
                                values, **{SHAPE_NAMES[family]: shape})
                            with np.errstate(all='ignore'):
                                expected = getattr(getattr(stats, family), method)(values, shape)
                            if method in ('pdf', 'logpdf'):
                                expected[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                                # SciFort retains the right-hand density limit of
                                # a*x**(a-1). SciPy 1.15.3 sets this endpoint to zero.
                                if family == 'powerlaw' and shape < 1.:
                                    expected[values == 0.] = np.inf
                            np.testing.assert_allclose(actual, expected, rtol=5e-11, atol=3e-12)

    def test_logtails_when_ordinary_cdf_underflows(self):
        x = 1e-12
        for _, _, api in self.builds:
            for shape in (.5, 2.):
                references = [
                    ('alpha', 'a', log_ndtr(shape-1/x)-log_ndtr(shape)),
                    ('fatiguelife', 'c', log_ndtr((np.sqrt(x)-1/np.sqrt(x))/shape)),
                ]
                # Inverse-gamma shape 1/2 has erfc(sqrt(1/x)) CDF;
                # shape 2 has exp(-1/x)*(1+1/x) CDF.
                value = (np.log(2.)+log_ndtr(-np.sqrt(2/x)) if shape == .5
                         else np.log1p(1/x)-1/x)
                references.append(('invgamma', 'a', value))
                for family, name, expected in references:
                    group = getattr(api, family)
                    self.assertEqual(group.cdf(x, **{name: shape}), 0.)
                    actual = group.logcdf(x, **{name: shape})
                    self.assertTrue(np.isfinite(actual))
                    np.testing.assert_allclose(actual, expected, rtol=3e-14, atol=0.)

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_single_shape_probability_c_api.f90', path, '-o', exe])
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
