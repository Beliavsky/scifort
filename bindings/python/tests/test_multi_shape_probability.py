# SPDX-License-Identifier: MIT
"""Twenty distributions with multiple shapes: numerical contracts and C/Python transports."""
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
METHODS = ('pdf', 'logpdf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
QUANTILES = ('ppf', 'isf')
FIXTURES = {'f': {'dfn': 2.0, 'dfd': 3.0},
 'betaprime': {'a': 2.0, 'b': 3.0},
 'burr12': {'c': 1.5, 'd': 2.0},
 'exponweib': {'a': 2.0, 'c': 3.0},
 'powerlognorm': {'c': 2.0, 's': 1.0},
 'truncnorm': {'a': -1.0, 'b': 2.0},
 'loguniform': {'a': 0.05, 'b': 2.0},
 'truncpareto': {'b': 2.0, 'c': 4.0},
 'johnsonsb': {'a': 0.3, 'b': 1.0},
 'johnsonsu': {'a': 0.3, 'b': 1.0},
 'trapezoid': {'c': 0.2, 'd': 0.7},
 'burr': {'c': 1.5, 'd': 2.0},
 'mielke': {'k': 2.0, 's': 3.0},
 'kappa4': {'h': 0.5, 'k': 0.2},
 'truncweibull_min': {'c': 2.0, 'a': 0.05, 'b': 2.0},
 'gengamma': {'a': 2.0, 'c': 3.0},
 'crystalball': {'beta': 2.0, 'm': 3.0},
 'jf_skew_t': {'a': 2.0, 'b': 3.0},
 'genexpon': {'a': 1.0, 'b': 2.0, 'c': 1.0},
 'dpareto_lognorm': {'u': 0.0, 's': 1.0, 'a': 2.0, 'b': 3.0}}
FAMILIES = tuple(FIXTURES)


def domains(family):
    base = tuple(FIXTURES[family].values())
    valid, invalid = [base], []
    if family == 'truncnorm':
        valid += [(-2., -1.), (1., 2.), (-1., 1.)]
        invalid += [(1., 1.), (2., -1.)]
    elif family == 'loguniform':
        valid += [(.1, 3.), (1., 2.)]
        invalid += [(0., 2.), (-1., 2.), (2., 2.), (3., 2.)]
    elif family == 'truncpareto':
        valid += [(-2., 4.), (.5, 2.)]
        invalid += [(0., 4.), (2., 1.), (2., .5)]
    elif family in ('johnsonsb', 'johnsonsu'):
        valid += [(-1., .5), (0., 2.)]
        invalid += [(0., 0.), (0., -1.)]
    elif family == 'trapezoid':
        valid += [(0., 1.), (0., 0.), (1., 1.), (.3, .3)]
        invalid += [(-.1, .5), (.8, .2), (.2, 1.1)]
    elif family == 'kappa4':
        valid += [(-.5, -.3), (0., 0.), (-1., 0.), (0., -.5)]
    elif family == 'truncweibull_min':
        valid += [(2., 0., 2.), (1., .2, 3.)]
        invalid += [(0., 0., 2.), (2., -.1, 2.), (2., 2., 2.), (2., 3., 2.)]
    elif family == 'gengamma':
        valid += [(2., -1.), (.5, 2.)]
        invalid += [(0., 1.), (-1., 1.), (2., 0.)]
    elif family == 'crystalball':
        valid += [(.5, 1.5), (3., 4.)]
        invalid += [(0., 2.), (-1., 2.), (2., 1.), (2., .5)]
    else:
        valid += [tuple(.5 if n != 'u' else -1. for n in FIXTURES[family])]
        for j, name in enumerate(FIXTURES[family]):
            if name == 'u':
                continue
            for bad in (0., -1.):
                row = list(base); row[j] = bad; invalid.append(tuple(row))
    for j in range(len(base)):
        for bad in (np.nan, np.inf, -np.inf):
            row = list(base); row[j] = bad; invalid.append(tuple(row))
    return valid, invalid


def reference(family, method, values, shapes, loc=0., scale=1.):
    """Use public SciPy methods, retaining reviewed native numerical conventions."""
    with np.errstate(all='ignore'):
        result = np.asarray(getattr(getattr(stats, family), method)(
            values, *shapes, loc=loc, scale=scale)).copy()
    if family == 'betaprime' and method in ('pdf', 'logpdf') and shapes[0] < 1:
        # Retain the native right-hand density limit x**(a-1)/B(a,b).
        result[(np.asarray(values)-loc)/scale == 0] = np.inf
    if family == 'kappa4' and shapes == (-1., 0.) and method in QUANTILES:
        # This parameter pair is exactly logistic. SciPy 1.15.3's kappa4
        # quantile method returns NaN for interior probabilities here.
        result = np.asarray(getattr(stats.logistic, method)(values, loc=loc, scale=scale))
    return result


class MultiShapeProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_references_affine_identities_and_output(self):
        self.assertEqual(len(FAMILIES), 20)
        self.assertTrue(set(FAMILIES).issubset(BUILT_FAMILIES))
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(getattr(api, family), method)
                        values = np.array([.1, .5, .9]) if method in QUANTILES else np.array([-.7, .3, .8, 2.])
                        actual = fn(values, **params, loc=.25, scale=1.5)
                        expected = reference(family, method, values, tuple(params.values()), loc=.25, scale=1.5)
                        np.testing.assert_allclose(actual, expected, rtol=6e-10, atol=3e-12)
                        np.testing.assert_array_equal(actual, [fn(v, **params, loc=.25, scale=1.5) for v in values])
                        out = np.empty_like(actual)
                        self.assertIs(fn(values, **params, loc=.25, scale=1.5, out=out), out)
                        np.testing.assert_array_equal(out, actual)
                        transformed = fn(values, **params) if method in QUANTILES else fn((values-.25)/1.5, **params)
                        if method in QUANTILES:
                            transformed = .25+1.5*transformed
                        elif method == 'pdf':
                            transformed = transformed/1.5
                        elif method == 'logpdf':
                            transformed = transformed-np.log(1.5)
                        np.testing.assert_allclose(actual, transformed, rtol=4e-14, atol=4e-14)

    def test_endpoints_invalid_location_scale_and_nan(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(getattr(api, family), method)
                        values = np.array([0., 1., -.1, 1.1, np.nan]) if method in QUANTILES else np.array([-np.inf, np.inf, np.nan])
                        expected = reference(family, method, values, tuple(params.values()))
                        if method in ('pdf', 'logpdf'):
                            expected[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                        np.testing.assert_allclose(fn(values, **params), expected, rtol=2e-15, atol=2e-15)
                        for kw in ({'scale': 0.}, {'scale': -1.}, {'scale': np.inf},
                                   {'scale': np.nan}, {'loc': np.inf}, {'loc': np.nan}):
                            self.assertTrue(np.all(np.isnan(fn([.2, .8], **params, **kw))))

    def test_shape_domains_coupled_constraints_and_broadcasting(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                valid, invalid = domains(family)
                rows = np.array(valid+invalid)
                kw = {name: rows[:, j, None] for j, name in enumerate(params)}
                values = np.array([.2, .8])
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(getattr(api, family), method)
                        actual = fn(values, **kw)
                        expected = [[fn(v, **dict(zip(params, row))) for v in values] for row in rows]
                        np.testing.assert_array_equal(actual, expected)
                        self.assertTrue(np.all(np.isnan(actual[len(valid):])))
                        for j, row in enumerate(valid):
                            if family == 'truncpareto' and row[0] < 0:
                                continue  # SciFort extension checked independently below.
                            wanted = reference(family, method, values, row)
                            np.testing.assert_allclose(actual[j], wanted, rtol=6e-10, atol=3e-12)
                        out = np.empty_like(actual)
                        self.assertIs(fn(values, **kw, out=out), out)
                        np.testing.assert_array_equal(out, actual)

    def test_support_values_across_domains(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                valid, _ = domains(family)
                for row in valid:
                    if family == 'truncpareto' and row[0] < 0:
                        continue
                    for method in METHODS:
                        with self.subTest(family=family, shapes=row, method=method):
                            values = np.array([0., 1., np.nan]) if method in QUANTILES else np.array(
                                [-np.inf, -1., 0., .5, 1., 2., np.inf, np.nan])
                            actual = getattr(getattr(api, family), method)(values, **dict(zip(params, row)))
                            expected = reference(family, method, values, row)
                            if method in ('pdf', 'logpdf'):
                                expected[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                            np.testing.assert_allclose(actual, expected, rtol=6e-10, atol=3e-12)

    def test_tails_monotonicity_and_quantile_roundtrips(self):
        q = np.array([1e-6, .01, .5, .99, 1-1e-6])
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                with self.subTest(family=family):
                    g = getattr(api, family)
                    lower, upper = g.ppf(q, **params), g.isf(q, **params)
                    self.assertTrue(np.all(np.diff(lower) > 0))
                    self.assertTrue(np.all(np.diff(upper) < 0))
                    np.testing.assert_allclose(g.cdf(lower, **params), q, rtol=8e-10, atol=3e-13)
                    np.testing.assert_allclose(g.sf(upper, **params), q, rtol=8e-10, atol=3e-13)
                    np.testing.assert_allclose(g.logcdf(lower, **params), np.log(q), rtol=8e-10, atol=3e-10)
                    np.testing.assert_allclose(g.logsf(upper, **params), np.log(q), rtol=8e-10, atol=3e-10)
                    np.testing.assert_allclose(g.cdf(lower, **params)+g.sf(lower, **params), 1., rtol=0, atol=5e-15)
                    self.assertTrue(np.all(g.pdf(lower, **params) >= 0))

    def test_layout_empty_inputs_and_type_alias_guards(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                for method in METHODS:
                    fn = getattr(getattr(api, family), method)
                    x = np.array([.2, .5, .8])
                    strided = np.repeat(x, 2)[::2]; strided.flags.writeable = False
                    np.testing.assert_array_equal(fn(strided, **params), fn(x, **params))
                    np.testing.assert_array_equal(fn(x.astype('>f8'), **params), fn(x, **params))
                    self.assertEqual(fn(np.empty((2, 0)), **params).shape, (2, 0))
                    self.assertEqual(fn(x, **params, loc=np.empty((0, 1))).shape, (0, 3))
                    for bad in ([1+2j], ['x']):
                        with self.assertRaises(TypeError): fn(bad, **params)
                        kw = dict(params); kw[next(iter(params))] = bad
                        with self.assertRaises(TypeError): fn(x, **kw)
                    for output in (np.empty(4), np.empty(3, dtype=np.float32), np.empty(6)[::2], x):
                        with self.assertRaises((TypeError, ValueError)): fn(x, **params, out=output)
                    kw = dict(params); kw[next(iter(params))] = np.ones(2)
                    with self.assertRaises(ValueError): fn(x, **kw)
                    with self.assertRaises(ValueError): fn(x, **params, scale=np.ones(2))

    def test_raw_c_lengths_null_buffers_and_numerical_status(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                for method in METHODS:
                    _, bulk, elementwise = getattr(api, family)._functions[method]
                    x = np.array([.2, .8]); out = np.full(2, 77.)
                    data = x.ctypes.data_as(C.c_void_p); output = out.ctypes.data_as(C.c_void_p)
                    status = C.c_int(-9)
                    for count in (2**31, C.c_size_t(-1).value):
                        bulk(count, data, *params.values(), 0., 1., output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        elementwise(count, *([data]*(len(params)+3)), output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        np.testing.assert_array_equal(out, [77., 77.])
                    for first, last in ((None, output), (data, None)):
                        bulk(2, first, *params.values(), 0., 1., last, C.byref(status))
                        self.assertEqual(status.value, 1)
                    bulk(0, None, *params.values(), 0., 1., None, C.byref(status))
                    self.assertEqual(status.value, 0)
                    bulk(2, data, *params.values(), 0., -1., output, C.byref(status))
                    self.assertEqual(status.value, 0)
                    self.assertTrue(np.all(np.isnan(out)))

    def test_related_distribution_identities(self):
        x, q = np.array([.2, .8, 2.]), np.array([.1, .5, .9])
        for _, _, api in self.builds:
            for method in METHODS:
                values = q if method in QUANTILES else x
                cases = [
                    (api.exponweib, {'a': 1., 'c': 2.}, api.weibull, {'c': 2.}),
                    (api.burr12, {'c': 2., 'd': 1.}, api.fisk, {'c': 2.}),
                    (api.burr, {'c': 2., 'd': 1.}, api.fisk, {'c': 2.}),
                    (api.mielke, {'k': 2., 's': 2.}, api.fisk, {'c': 2.}),
                    (api.gengamma, {'a': 2., 'c': 1.}, api.gamma, {'a': 2.}),
                    (api.gengamma, {'a': 2., 'c': -1.}, api.invgamma, {'a': 2.}),
                    (api.kappa4, {'h': 0., 'k': 0.}, api.gumbel_r, {}),
                    (api.kappa4, {'h': -1., 'k': 0.}, api.logistic, {}),
                    (api.powerlognorm, {'c': 1., 's': 1.}, api.lognormal, {'s': 1.}),
                    (api.trapezoid, {'c': 0., 'd': 1.}, api.uniform, {}),
                    (api.jf_skew_t, {'a': 2., 'b': 2.}, api.t, {'df': 4.}),
                ]
                for left, lp, right, rp in cases:
                    with self.subTest(method=method, params=lp):
                        np.testing.assert_allclose(getattr(left, method)(values, **lp),
                                                   getattr(right, method)(values, **rp), rtol=6e-10, atol=3e-12)
            np.testing.assert_allclose(api.f.cdf(x, dfn=2., dfd=3.),
                                       api.betaprime.cdf(x*2/3, a=1., b=1.5), rtol=6e-10, atol=3e-12)

    def test_negative_truncated_pareto_extension(self):
        # b=-2,c=4 has CDF (x**2-1)/15 and PDF 2*x/15 on [1,4].
        x, q = np.array([1., 2., 3., 4.]), np.array([0., .2, .8, 1.])
        for _, _, api in self.builds:
            g = api.truncpareto
            np.testing.assert_allclose(g.pdf(x, b=-2., c=4.), 2*x/15, rtol=5e-14)
            np.testing.assert_allclose(g.cdf(x, b=-2., c=4.), (x*x-1)/15, rtol=5e-14, atol=1e-15)
            np.testing.assert_allclose(g.sf(x, b=-2., c=4.), (16-x*x)/15, rtol=5e-14, atol=1e-15)
            np.testing.assert_allclose(g.ppf(q, b=-2., c=4.), np.sqrt(1+15*q), rtol=5e-14)
            np.testing.assert_allclose(g.isf(q, b=-2., c=4.), np.sqrt(16-15*q), rtol=5e-14)
            np.testing.assert_array_equal(g.pdf([0., 5.], b=-2., c=4.), [0., 0.])

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='multi-probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy(); env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_multi_shape_probability_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, params in FIXTURES.items():
                    for method in METHODS:
                        name = 'scifort_'+family+'_'+method
                        declarations = ','.join(n+'[1]={'+str(v)+'}' for n,v in params.items())
                        scalars = ','.join(n+'[0]' for n in params)
                        arrays = ','.join(params)
                        calls += ['{ double x[1]={0.5},'+declarations+',loc[1]={0.25},scale[1]={1.5},out[1],v; int st;',
                                  'v='+name+'_f64(x[0],'+scalars+',loc[0],scale[0]);',
                                  name+'_vec_f64(1,x,'+scalars+',loc[0],scale[0],out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 1;',
                                  name+'_elementwise_f64(1,x,'+arrays+',loc,scale,out,&st);',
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
