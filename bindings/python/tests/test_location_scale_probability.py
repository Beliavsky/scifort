# SPDX-License-Identifier: MIT
"""Twenty location/scale families: references, numerical contracts and C transports."""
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

ROOT = Path(__file__).resolve().parents[3]
FAMILIES = (
    'uniform', 'rayleigh', 'gumbel_r', 'gumbel_l', 'arcsine', 'halfnorm',
    'halfcauchy', 'maxwell', 'cosine', 'semicircular', 'anglit', 'moyal',
    'hypsecant', 'halflogistic', 'levy', 'wald', 'levy_l', 'gibrat', 'kstwobign', 'landau',
)
METHODS = ('pdf', 'logpdf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
QUANTILES = ('ppf', 'isf')


class LocationScaleProbabilityTests(unittest.TestCase):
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
                group = getattr(api, family)
                reference = getattr(stats, family)
                for method in METHODS:
                    values = np.array([.1, .5, .9]) if method in QUANTILES else np.array([-.7, .3, .8, 2.])
                    with self.subTest(family=family, method=method):
                        fn = getattr(group, method)
                        actual = fn(values, loc=.25, scale=1.5)
                        with np.errstate(all='ignore'):
                            expected = getattr(reference, method)(values, loc=.25, scale=1.5)
                        # Existing Landau quadrature/quantiles have their own documented accuracy.
                        rtol, atol = (2e-8, 2e-8) if family == 'landau' else (5e-11, 3e-12)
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
                group = getattr(api, family)
                reference = getattr(stats, family)
                for method in METHODS:
                    fn = getattr(group, method)
                    values = np.array([0., 1., -.1, 1.1, np.nan]) if method in QUANTILES else np.array([-np.inf, np.inf, np.nan])
                    with self.subTest(family=family, method=method):
                        with np.errstate(all='ignore'):
                            wanted = getattr(reference, method)(values)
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
                group = getattr(api, family)
                q = np.array([1e-6, .01, .5, .99, 1-1e-6])
                lower, upper = group.ppf(q), group.isf(q)
                with self.subTest(family=family):
                    self.assertTrue(np.all(np.diff(lower) > 0))
                    self.assertTrue(np.all(np.diff(upper) < 0))
                    tol = 3e-8 if family == 'landau' else 5e-10
                    if family == 'arcsine':
                        # Near an endpoint, inverse square-root density magnifies
                        # a quantile's unavoidable binary64 spacing. Bound the
                        # recovered probability using adjacent representable x.
                        for inverse, forward, complement in (
                                (lower, group.cdf, group.sf), (upper, group.sf, group.cdf)):
                            lo, hi = inverse.copy(), inverse.copy()
                            for _ in range(4):
                                lo = np.nextafter(lo, -np.inf)
                                hi = np.nextafter(hi, np.inf)
                            # Check the smaller probability directly; the native
                            # near-one arcsine CDF/SF formulas lose precision.
                            target = np.where(q <= .5, q, 1-q)
                            a = np.where(q <= .5, forward(lo), complement(lo))
                            b = np.where(q <= .5, forward(hi), complement(hi))
                            rounding = 8*np.finfo(float).eps*target
                            self.assertTrue(np.all(target >= np.minimum(a, b)-rounding))
                            self.assertTrue(np.all(target <= np.maximum(a, b)+rounding))
                        q, lower, upper = q[1:-1], lower[1:-1], upper[1:-1]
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
                    fn = getattr(getattr(api, family), method)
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
                group = getattr(api, family)
                for method in METHODS:
                    _, bulk, elementwise = group._functions[method]
                    x = np.array([.2, .8]); out = np.full(2, 77.)
                    varying = x.ctypes.data_as(C.c_void_p)
                    output = out.ctypes.data_as(C.c_void_p)
                    status = C.c_int(-9)
                    for count in (2**31, C.c_size_t(-1).value):
                        bulk(count, varying, 0., 1., output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        elementwise(count, varying, varying, varying, output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        np.testing.assert_array_equal(out, [77., 77.])
                    for arg_x, arg_out in ((None, output), (varying, None)):
                        bulk(2, arg_x, 0., 1., arg_out, C.byref(status))
                        self.assertEqual(status.value, 1)
                    bulk(0, None, 0., 1., None, C.byref(status))
                    self.assertEqual(status.value, 0)
                    bulk(2, varying, 0., -1., output, C.byref(status))
                    self.assertEqual(status.value, 0)
                    self.assertTrue(np.all(np.isnan(out)))

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_location_scale_probability_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                exe = folder/'nonfinite.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent, '-J', folder,
                     ROOT/'test/test_checks.f90', ROOT/'test/test_location_scale_nonfinite.f90',
                     path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family in FAMILIES:
                    for method in METHODS:
                        name = 'scifort_'+family+'_'+method
                        calls += ['{ double x[1]={0.5},loc[1]={0.25},scale[1]={1.5},out[1],v; int st;',
                                  'v='+name+'_f64(x[0],loc[0],scale[0]);',
                                  name+'_vec_f64(1,x,loc[0],scale[0],out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 1;',
                                  name+'_elementwise_f64(1,x,loc,scale,out,&st);',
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
