# SPDX-License-Identifier: MIT
"""Final nine continuous probability families: numerical contracts and C/Python transports."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np
from scipy import integrate, optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import build, FAMILIES as BUILT_FAMILIES
from scifort import Scifort
from test_multivariate_t import run

ROOT = Path(__file__).resolve().parents[3]
METHODS = ('pdf', 'logpdf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
QUANTILES = ('ppf', 'isf')
FIXTURES = {'ncx2': {'df': 3.0, 'nc': 2.0},
 'ncf': {'dfn': 4.0, 'dfd': 5.0, 'nc': 1.0},
 'nct': {'df': 5.0, 'nc': 1.0},
 'geninvgauss': {'p': 0.5, 'b': 2.0},
 'norminvgauss': {'a': 2.0, 'b': 0.3},
 'genhyperbolic': {'p': 0.5, 'a': 2.0, 'b': 0.3},
 'gausshyper': {'a': 2.0, 'b': 3.0, 'c': 0.5, 'z': 0.4},
 'levy_stable': {'alpha': 1.5, 'beta': 0.3},
 'studentized_range': {'k': 3.0, 'df': 10.0}}
FAMILIES = tuple(FIXTURES)


def domains(family):
    base = tuple(FIXTURES[family].values())
    valid, invalid = [base], []
    if family == 'ncx2':
        valid += [(3., 0.), (.5, 2.)]
        invalid += [(0., 1.), (-1., 1.), (2., -1.)]
    elif family == 'ncf':
        valid += [(4., 5., 0.), (2., 3., .5)]
        invalid += [(0., 3., 1.), (2., 0., 1.), (2., 3., -1.)]
    elif family == 'nct':
        valid += [(5., 0.), (5., -1.), (np.inf, .3)]
        invalid += [(0., 1.), (-1., 1.)]
    elif family == 'geninvgauss':
        valid += [(0., 2.), (-.5, 2.)]
        invalid += [(0., 0.), (0., -1.)]
    elif family == 'norminvgauss':
        valid += [(2., -.3), (2., 0.)]
        invalid += [(0., 0.), (2., 2.), (2., -2.)]
    elif family == 'genhyperbolic':
        valid += [(-.5, 2., .3), (0., 2., 0.)]
        invalid += [(1., 0., 0.), (0., 2., 2.), (1., 2., 3.)]
    elif family == 'gausshyper':
        valid += [(2., 3., 0., .4), (2., 3., -.5, -.5)]
        invalid += [(0., 3., 1., 0.), (2., 0., 1., 0.), (2., 3., 1., -1.)]
    elif family == 'levy_stable':
        valid += [(2., .3), (1., 0.), (.5, 1.)]
        invalid += [(0., 0.), (2.1, 0.), (1., -1.1), (1., 1.1)]
    elif family == 'studentized_range':
        valid += [(2., 10.), (3., 100000.)]
        invalid += [(1., 10.), (2., 0.), (2., -1.)]
    for j in range(len(base)):
        for bad in (np.nan, np.inf, -np.inf):
            if family == 'nct' and j == 0 and bad == np.inf:
                continue
            row = list(base); row[j] = bad; invalid.append(tuple(row))
    return valid, invalid


def tolerance(family, method):
    # Numerical accuracy budgets follow the existing native reference tests;
    # scalar/bulk/elementwise transport agreement is checked exactly separately.
    if family == 'studentized_range':
        if method in ('pdf', 'logpdf'):
            return 5e-7, 3e-10
        if method in ('logcdf', 'logsf'):
            return 5e-8, 5e-9
        return 5e-10, 5e-10
    if family == 'genhyperbolic' and method in QUANTILES:
        return 3e-9, 2e-8
    if family in ('genhyperbolic', 'nct', 'gausshyper'):
        return 3e-9, 3e-10
    return 6e-10, 3e-12


def reference(family, method, values, shapes, loc=0., scale=1.):
    """Use SciPy public methods in reviewed native parameterizations."""
    with np.errstate(all='ignore'):
        if family == 'nct' and np.isposinf(shapes[0]):
            return np.asarray(getattr(stats.norm, method)(values, loc=loc+scale*shapes[1], scale=scale))
        if family == 'ncf' and shapes[2] == 0.:
            # SciPy 1.15.3 ncf.sf incorrectly becomes negative at nc=0.
            return np.asarray(getattr(stats.f, method)(values, *shapes[:2], loc=loc, scale=scale))
        if family == 'norminvgauss' and method == 'sf':
            # SciPy 1.15.3's vector SF repeats its first finite value when
            # infinities/NaN are mixed in. Its scalar integrals are correct.
            x = np.asarray(values)
            return np.asarray([stats.norminvgauss.sf(v, *shapes, loc=loc, scale=scale)
                               for v in x.ravel()]).reshape(x.shape)
        if family == 'levy_stable' and shapes[0] == 1. and scale != 1.:
            # Only SciPy's public PDF/CDF overrides apply the S1 scale shift.
            # Standardize explicitly for the other methods using the same
            # documented transformation, rather than their unshifted results.
            shift = 2*shapes[1]*scale*np.log(scale)/np.pi
            x = np.asarray(values)
            fn = getattr(stats.levy_stable, method)
            if method in QUANTILES:
                return loc+shift+scale*np.asarray(fn(x, *shapes))
            result = np.asarray(fn((x-loc-shift)/scale, *shapes))
            if method == 'pdf':
                result = result/scale
            elif method == 'logpdf':
                result = result-np.log(scale)
            return result
        result = np.asarray(getattr(getattr(stats, family), method)(
            values, *shapes, loc=loc, scale=scale)).copy()
        if family in ('ncx2', 'ncf') and method in ('pdf', 'logpdf'):
            # The right-hand density limit at zero follows from the j=0
            # Poisson-mixture term. Installed SciPy returns zero there.
            df, nc = shapes[0], shapes[-1]
            density = np.inf if df < 2 else (np.exp(-nc/2)/scale if df == 2 else 0.)
            if family == 'ncx2':
                density /= 2
            result = np.where(np.asarray(values) == loc,
                              np.log(density) if method == 'logpdf' else density, result)
        return result


class FinalProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_references_affine_identities_and_output(self):
        self.assertEqual(len(FAMILIES), 9)
        self.assertTrue(set(FAMILIES).issubset(BUILT_FAMILIES))
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                for method in METHODS:
                    with self.subTest(family=family, method=method):
                        fn = getattr(getattr(api, family), method)
                        values = np.array([.1, .5, .9]) if method in QUANTILES else np.array([-.7, .3, .8, 2.])
                        actual = fn(values, **params, loc=.25, scale=1.5)
                        expected = reference(family, method, values, tuple(params.values()), loc=.25, scale=1.5)
                        np.testing.assert_allclose(actual, expected, rtol=tolerance(family, method)[0], atol=tolerance(family, method)[1])
                        self.assertEqual(actual[1], fn(values[1], **params, loc=.25, scale=1.5))
                        # One output/affine point per method avoids repeating costly
                        # quadrature quantiles already checked against SciPy above.
                        out = np.empty(1)
                        self.assertIs(fn(values[:1], **params, loc=.25, scale=1.5, out=out), out)
                        np.testing.assert_array_equal(out, actual[:1])
                        transformed = fn(values[1], **params) if method in QUANTILES else fn((values[1]-.25)/1.5, **params)
                        if method in QUANTILES:
                            transformed = .25+1.5*transformed
                        elif method == 'pdf':
                            transformed = transformed/1.5
                        elif method == 'logpdf':
                            transformed = transformed-np.log(1.5)
                        np.testing.assert_allclose(actual[1], transformed, rtol=4e-14, atol=4e-14)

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
                        expected = [fn(values[0], **dict(zip(params, row))) for row in rows]
                        np.testing.assert_array_equal(actual[:, 0], expected)
                        self.assertTrue(np.all(np.isnan(actual[len(valid):])))
                        for j, row in enumerate(valid):
                            wanted = reference(family, method, values, row)
                            np.testing.assert_allclose(actual[j], wanted, rtol=tolerance(family, method)[0], atol=tolerance(family, method)[1])
                        out = np.empty((len(rows), 1))
                        self.assertIs(fn(values[:1], **kw, out=out), out)
                        np.testing.assert_array_equal(out, actual[:, :1])

    def test_support_values_across_domains(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                valid, _ = domains(family)
                for row in valid:
                    for method in METHODS:
                        with self.subTest(family=family, shapes=row, method=method):
                            values = np.array([0., 1., np.nan]) if method in QUANTILES else np.array(
                                [-np.inf, -1., 0., .5, 1., 2., np.inf, np.nan])
                            actual = getattr(getattr(api, family), method)(values, **dict(zip(params, row)))
                            expected = reference(family, method, values, row)
                            if method in ('pdf', 'logpdf'):
                                expected[np.isinf(values)] = 0. if method == 'pdf' else -np.inf
                            np.testing.assert_allclose(actual, expected, rtol=tolerance(family, method)[0], atol=tolerance(family, method)[1])

    def test_tails_monotonicity_and_quantile_roundtrips(self):
        q = np.array([1e-4, .1, .5, .9, 1-1e-4])
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                with self.subTest(family=family):
                    g = getattr(api, family)
                    lower, upper = g.ppf(q, **params), g.isf(q, **params)
                    self.assertTrue(np.all(np.diff(lower) > 0))
                    self.assertTrue(np.all(np.diff(upper) < 0))
                    np.testing.assert_allclose(g.cdf(lower, **params), q, rtol=5e-8, atol=5e-11)
                    np.testing.assert_allclose(g.sf(upper, **params), q, rtol=5e-8, atol=5e-11)
                    np.testing.assert_allclose(g.logcdf(lower, **params), np.log(q), rtol=5e-8, atol=5e-7)
                    np.testing.assert_allclose(g.logsf(upper, **params), np.log(q), rtol=5e-8, atol=5e-7)
                    np.testing.assert_allclose(g.cdf(lower, **params)+g.sf(lower, **params), 1., rtol=0, atol=5e-15)
                    self.assertTrue(np.all(g.pdf(lower, **params) >= 0))

    def test_layout_empty_inputs_and_type_alias_guards(self):
        for _, _, api in self.builds:
            for family, params in FIXTURES.items():
                # The runtime is shared; exercise observation and quantile argument paths.
                for method in ('pdf', 'ppf'):
                    fn = getattr(getattr(api, family), method)
                    x = np.array([0., .5, 1.]) if method in QUANTILES else np.array([.2, .5, .8])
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
                    ('ncx2', {'df': 3., 'nc': 0.}, 'chi2', {'df': 3.}),
                    ('ncf', {'dfn': 4., 'dfd': 5., 'nc': 0.}, 'f', {'dfn': 4., 'dfd': 5.}),
                    ('nct', {'df': 5., 'nc': 0.}, 't', {'df': 5.}),
                    ('genhyperbolic', {'p': -.5, 'a': 2., 'b': .3}, 'norminvgauss', {'a': 2., 'b': .3}),
                    ('gausshyper', {'a': 2., 'b': 3., 'c': 0., 'z': .4}, 'beta', {'a': 2., 'b': 3.}),
                    ('levy_stable', {'alpha': 2., 'beta': .3}, 'normal', {'scale': np.sqrt(2.)}),
                    ('levy_stable', {'alpha': 1., 'beta': 0.}, 'cauchy', {}),
                    ('levy_stable', {'alpha': .5, 'beta': 1.}, 'levy', {}),
                ]
                for family, lp, right, rp in cases:
                    with self.subTest(family=family, method=method, params=lp):
                        np.testing.assert_allclose(getattr(getattr(api, family), method)(values, **lp),
                                                   getattr(getattr(api, right), method)(values, **rp),
                                                   rtol=tolerance(family, method)[0],
                                                   atol=tolerance(family, method)[1])
            # GIG(-1/2,b) is an inverse Gaussian with mu=1/b and scale=b.
            np.testing.assert_allclose(api.geninvgauss.cdf(x, p=-.5, b=2.),
                                       api.invgauss.cdf(x, mu=.5, scale=2.), rtol=3e-10, atol=3e-12)

    def test_stable_s1_scaling_and_reflection(self):
        self.assertEqual(stats.levy_stable.parameterization, 'S1')
        for _, _, api in self.builds:
            g = api.levy_stable
            x, q = np.array([-.8, .2, 1.]), np.array([.2, .8])
            beta, scale, loc = .3, 1.7, .4
            shift = 2*beta*scale*np.log(scale)/np.pi
            for method in METHODS:
                values = q if method in QUANTILES else loc+shift+scale*x
                actual = getattr(g, method)(values, alpha=1., beta=beta, loc=loc, scale=scale)
                expected = reference('levy_stable', method, values, (1., beta), loc=loc, scale=scale)
                np.testing.assert_allclose(actual, expected, rtol=6e-10, atol=3e-10)
                if method in ('pdf', 'cdf'):
                    np.testing.assert_allclose(actual, getattr(stats.levy_stable, method)(
                        values, 1., beta, loc=loc, scale=scale), rtol=6e-10, atol=3e-10)
                transformed = getattr(g, method)(q if method in QUANTILES else x, alpha=1., beta=beta)
                if method in QUANTILES:
                    transformed = loc+shift+scale*transformed
                elif method == 'pdf':
                    transformed /= scale
                elif method == 'logpdf':
                    transformed -= np.log(scale)
                np.testing.assert_allclose(actual, transformed, rtol=3e-14, atol=3e-14)
            np.testing.assert_allclose(g.sf(x, alpha=1.4, beta=.3),
                                       g.cdf(-x, alpha=1.4, beta=-.3), rtol=3e-14, atol=3e-14)

    def test_hyperbolic_boundary_and_range_normal_limit(self):
        # At p=-1/2,a=b=2, the GH normal mixture has W~InvGamma(1/2,1/2),
        # X=2*W+sqrt(W)*Z. Thus T=1/sqrt(W) is half-normal and
        # P(X<=x|T=t)=Phi(x*t-2/t). Integrate this independently of native GH.
        def boundary(method, values):
            def probability(x, survival=False):
                return integrate.quad(lambda t: stats.norm.cdf(
                    (2/t-x*t) if survival else (x*t-2/t))*stats.halfnorm.pdf(t),
                    0., np.inf, epsabs=2e-12, epsrel=2e-12)[0]
            result = []
            for value in values:
                if method in QUANTILES:
                    result.append(optimize.brentq(
                        lambda x: probability(x, method == 'isf')-value, -100., 1000., xtol=2e-11))
                elif method in ('pdf', 'logpdf'):
                    density = integrate.quad(lambda t: stats.norm.pdf(value*t-2/t)*t*stats.halfnorm.pdf(t),
                                             0., np.inf, epsabs=2e-12, epsrel=2e-12)[0]
                    result.append(np.log(density) if method == 'logpdf' else density)
                else:
                    p = probability(value, method in ('sf', 'logsf'))
                    result.append(np.log(p) if method.startswith('log') else p)
            return np.asarray(result)
        expected = {method: boundary(method, [.2, .8]) for method in METHODS}
        for _, _, api in self.builds:
            g = api.genhyperbolic
            for method in METHODS:
                # The native API admits equality only for negative p.
                values = np.array([.2, .8])
                fn = getattr(g, method)
                actual = fn(values, p=-.5, a=2., b=2.)
                np.testing.assert_allclose(actual, expected[method],
                                           rtol=3e-8, atol=2e-8)
                self.assertTrue(np.all(np.isnan(fn(values, p=0., a=2., b=2.))))
            x = np.array([.2, .8, 2.])
            # At k=2 and asymptotic finite df the range is sqrt(2)*abs(N(0,1)).
            for method in METHODS:
                values = np.array([.2, .8]) if method in QUANTILES else x
                np.testing.assert_allclose(getattr(api.studentized_range, method)(values, k=2., df=100000.),
                                           getattr(api.halfnorm, method)(values, scale=np.sqrt(2.)),
                                           rtol=5e-8, atol=5e-10)

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='multi-probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy(); env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_final_probability_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for family, params in FIXTURES.items():
                    for method in METHODS:
                        name = 'scifort_'+family+'_'+method
                        declarations = ','.join(n+'[1]={'+str(v)+'}' for n,v in params.items())
                        scalars = ','.join(n+'[0]' for n in params)
                        arrays = ','.join(params)
                        # Native/C tests exercise interior quantiles. C/C++ clients
                        # use endpoints to check every symbol without repeating them.
                        point = '0.0' if method in QUANTILES else '0.5'
                        calls += ['{ double x[1]={'+point+'},'+declarations+',loc[1]={0.25},scale[1]={1.5},out[1],v; int st;',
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
