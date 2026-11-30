# SPDX-License-Identifier: MIT
"""All discrete probability methods: numerical contracts and three C calling forms."""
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
from build_library import build, FAMILIES
from scifort import Scifort
from test_multivariate_t import run
from test_fitting_discrete import FIXTURES as FIT_FIXTURES
from sampling_cases import CASES

ROOT = Path(__file__).resolve().parents[3]
FAMILIES_DISCRETE = tuple(f for f in FIT_FIXTURES if f != 'poisson_binom')
METHODS = ('pmf', 'logpmf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')
ALIASES = {'geometric': 'geom', 'binomial': 'binom', 'negative_binomial': 'nbinom'}


def parameters(family):
    return CASES[family]['parameters'].copy()


def reference(family, method, x, params=None):
    values = list((params or parameters(family)).values())
    distribution = getattr(stats, ALIASES.get(family, family))
    return getattr(distribution, method)(x, *values[:-1], loc=values[-1])


class DiscreteProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'): raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_all_scalar_bulk_scipy_and_integer_shifts(self):
        self.assertEqual(len(FAMILIES_DISCRETE), 20)
        self.assertTrue(set(FAMILIES_DISCRETE).issubset(FAMILIES))
        for _, _, api in self.builds:
            for family in FAMILIES_DISCRETE:
                for method in METHODS:
                    for shift in (0., 2.):
                        params = parameters(family); params['loc'] += shift
                        x = np.array([.2, .5, .8]) if method in ('ppf', 'isf') else np.array(FIT_FIXTURES[family][1])+shift
                        fn = getattr(getattr(api, family), method)
                        with self.subTest(family=family, method=method, shift=shift):
                            actual = fn(x, **params)
                            np.testing.assert_allclose(actual, reference(family, method, x, params),
                                                       rtol=2e-9, atol=2e-12)
                            np.testing.assert_array_equal(actual, [fn(v, **params) for v in x])
                            out = np.empty(3)
                            self.assertIs(fn(x, out=out, **params), out)
                            np.testing.assert_array_equal(out, actual)

    def test_broadcasting_native_results_and_invalid_elements(self):
        for _, _, api in self.builds:
            for family in FAMILIES_DISCRETE:
                params = parameters(family)
                for method in METHODS:
                    fn = getattr(getattr(api, family), method)
                    x = np.array([.2, .5, .8])[None, :] if method in ('ppf', 'isf') else np.array(FIT_FIXTURES[family][1])[None, :]
                    mixed = params.copy(); name = next(iter(params))
                    if family == 'randint': name = 'high'
                    invalid = params['low'] if family == 'randint' else -1.
                    mixed[name] = np.array([params[name], invalid])[:, None]
                    actual = fn(x, **mixed)
                    expected = np.array([[fn(v, **dict(params, **{name: p})) for v in x[0]]
                                         for p in (params[name], invalid)])
                    with self.subTest(family=family, method=method):
                        np.testing.assert_array_equal(actual, expected)
                        self.assertTrue(np.all(np.isnan(actual[1])))
                        out = np.empty((2,3)); self.assertIs(fn(x, out=out, **mixed), out)
                        np.testing.assert_array_equal(out, actual)

    def test_lattice_flooring_endpoints_tails_and_invalid_probabilities(self):
        for _, _, api in self.builds:
            for family in FAMILIES_DISCRETE:
                params = parameters(family); dist = getattr(api, family)
                observations = np.asarray(FIT_FIXTURES[family][1], dtype=float)
                np.testing.assert_array_equal(dist.pmf(observations+.25, **params), np.zeros(3))
                for method in ('cdf', 'sf', 'logcdf', 'logsf'):
                    np.testing.assert_array_equal(getattr(dist, method)(observations+.25, **params),
                                                  getattr(dist, method)(observations, **params))
                for method in ('ppf', 'isf'):
                    actual = getattr(dist, method)([0., 1., -.1, 1.1, np.nan], **params)
                    expected = reference(family, method, [0., 1., -.1, 1.1, np.nan])
                    with self.subTest(family=family, method=method):
                        np.testing.assert_array_equal(actual, expected)
                for method in ('pmf', 'logpmf', 'cdf', 'sf', 'logcdf', 'logsf'):
                    actual = getattr(dist, method)([-np.inf, np.inf, np.nan], **params)
                    # Mathematical limits: some SciPy PMFs form Inf-Inf and return NaN at +Inf.
                    expected = {'pmf': [0.,0.,np.nan], 'logpmf': [-np.inf,-np.inf,np.nan],
                                'cdf': [0.,1.,np.nan], 'sf': [1.,0.,np.nan],
                                'logcdf': [-np.inf,0.,np.nan], 'logsf': [0.,-np.inf,np.nan]}
                    with self.subTest(family=family, method=method, regime='nonfinite'):
                        np.testing.assert_array_equal(actual, expected[method])
                x = np.arange(int(min(observations)), int(max(observations))+5)
                cdf = dist.cdf(x, **params); sf = dist.sf(x, **params)
                self.assertTrue(np.all(np.diff(cdf) >= -2e-15))
                self.assertTrue(np.all(np.diff(sf) <= 2e-15))
                np.testing.assert_allclose(cdf+sf, 1., rtol=0, atol=2e-14)
            # Tiny tails must not collapse through 1-CDF or log(1-CDF).
            self.assertEqual(api.geometric.cdf(1000., .5), 1.)
            self.assertGreater(api.geometric.sf(1000., .5), 0.)
            self.assertAlmostEqual(api.geometric.logsf(10000., .5), 10000*np.log(.5), delta=2e-12)

    def test_array_layout_empty_types_and_alias_guards(self):
        for _, _, api in self.builds:
            for family in FAMILIES_DISCRETE:
                params = parameters(family)
                for method in METHODS:
                    fn = getattr(getattr(api, family), method)
                    x = np.array([.2, .5, .8]) if method in ('ppf','isf') else np.array(FIT_FIXTURES[family][1], dtype=float)
                    storage = np.repeat(x, 2); view = storage[::2]; view.flags.writeable = False
                    np.testing.assert_array_equal(fn(view, **params), fn(x, **params))
                    np.testing.assert_array_equal(fn(x.astype('>f8'), **params), fn(x, **params))
                    self.assertEqual(fn(np.empty((2,0)), **params).shape, (2,0))
                    shaped = dict(params, loc=np.empty((0,1)))
                    self.assertEqual(fn(x, **shaped).shape, (0,3))
                    for bad in ([1+2j], ['x']):
                        with self.assertRaises(TypeError): fn(bad, **params)
                    for out in (np.empty(4), np.empty(3, dtype=np.float32), np.empty(6)[::2], x):
                        with self.assertRaises((TypeError, ValueError)): fn(x, out=out, **params)
                    readonly = np.empty(3); readonly.flags.writeable = False
                    with self.assertRaises(ValueError): fn(x, out=readonly, **params)
                    with self.assertRaises(ValueError): fn(float(x[0]), out=np.empty(1), **params)
                    with self.assertRaises(ValueError): fn(x, **dict(params, loc=np.zeros(2)))

    def test_raw_c_lengths_null_pointers_and_numerical_status(self):
        for _, _, api in self.builds:
            for family in FAMILIES_DISCRETE:
                group = getattr(api, family); params = list(parameters(family).values())
                for method in METHODS:
                    scalar, bulk, elementwise = group._functions[method]
                    out = np.full(2, 77.); x = np.array([.2,.8]); status = C.c_int(-9)
                    varying = x.ctypes.data_as(C.c_void_p); output = out.ctypes.data_as(C.c_void_p)
                    for count in (2**31, C.c_size_t(-1).value):
                        bulk(count, varying, *params, output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        elementwise(count, varying, *[varying]*len(params), output, C.byref(status))
                        self.assertEqual(status.value, 1)
                        np.testing.assert_array_equal(out, [77.,77.])
                    for arg_x,arg_out in ((None,output),(varying,None)):
                        bulk(2, arg_x, *params, arg_out, C.byref(status))
                        self.assertEqual(status.value, 1)
                    bulk(0, None, *params, None, C.byref(status))
                    self.assertEqual(status.value, 0)
                    invalid = params.copy()
                    if family == 'randint': invalid[1] = invalid[0]
                    else: invalid[0] = -1.
                    bulk(2, varying, *invalid, output, C.byref(status))
                    self.assertEqual(status.value, 0)
                    self.assertTrue(np.all(np.isnan(out)))

    def test_affected_sampling_paths_and_quantile_inequalities(self):
        for _, _, api in self.builds:
            for family in ('betanbinom', 'yulesimon', 'zipfian', 'skellam'):
                params = parameters(family); state = api.rng(91); reference_state = api.rng(91)
                q = reference_state.uniform(4)
                actual = getattr(api.sampling, family)(state, 4, **params)
                dist = getattr(api, family)
                np.testing.assert_array_equal(actual, dist.ppf(q, **params))
                np.testing.assert_array_equal(state.state, reference_state.state)
                self.assertTrue(np.all(dist.cdf(actual, **params) >= q-2e-14))
                self.assertTrue(np.all(dist.cdf(actual-1, **params) < q+2e-14))
                inverse = dist.isf(q, **params)
                self.assertTrue(np.all(dist.sf(inverse, **params) <= q+2e-14))
                self.assertTrue(np.all(dist.sf(inverse-1, **params) > q-2e-14))

    def test_native_c_and_c_cpp_clients(self):
        for path, meta, _ in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder = Path(temporary); env = os.environ.copy()
                env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH','')
                flags = ['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,
                     ROOT/'test/test_discrete_probability_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                exe = folder/'nonfinite.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,'-J',folder,
                     ROOT/'test/test_checks.f90',ROOT/'test/test_discrete_nonfinite.f90',
                     path,'-o',exe])
                run([exe],env=env)
                calls = []
                for family in FAMILIES_DISCRETE:
                    params = list(parameters(family).values())
                    for method in METHODS:
                        name = 'scifort_'+family+'_'+method
                        value = .5 if method in ('ppf','isf') else float(FIT_FIXTURES[family][1][0])
                        declarations = ' '.join('double p'+str(i)+'[1]={'+str(float(p))+'};' for i,p in enumerate(params))
                        scalar_args = ','.join(str(float(p)) for p in params)
                        array_args = ','.join('p'+str(i) for i in range(len(params)))
                        calls += ['{ double x[1]={'+str(value)+'},out[1],v; int st; '+declarations,
                                  'v='+name+'_f64(x[0],'+scalar_args+');',
                                  name+'_vec_f64(1,x,'+scalar_args+',out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 1;',
                                  name+'_elementwise_f64(1,x,'+array_args+',out,&st);',
                                  'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 2; }']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'+
                                  '\n'.join(calls)+'\nreturn 0; }\n',encoding='ascii')
                for compiler,standard in (('gcc','c11'),('g++','c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,path,'-o',exe])
                    run([exe],env=env)


if __name__ == '__main__':
    unittest.main()
