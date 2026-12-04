# SPDX-License-Identifier: MIT
"""Specialized native score transport, independent densities and shape contracts."""
import os
from pathlib import Path
import unittest

import numpy as np
from scipy import stats, special
from test_multivariate_t import run
import test_score_batch as existing

ROOT = existing.ROOT

CASES = {
    'gausshyper': ('gausshyper_logpdf_derivatives', dict(q=.37, a=2., b=3., c=.7, z=.5),
                  {'da': 'a', 'db': 'b', 'dc': 'c', 'dz_shape': 'z', 'dq': 'q'}),
    'genhyperbolic': ('genhyperbolic_logpdf_derivatives', dict(z=.4, p=.7, a=2.5, b=.3),
                     {'dp_shape': 'p', 'da': 'a', 'db': 'b', 'dz': 'z'}),
    'geninvgauss': ('geninvgauss_logpdf_derivatives', dict(z=1.2, p=.7, b=2.),
                   {'dp_shape': 'p', 'db_shape': 'b', 'dz': 'z'}),
    'norminvgauss': ('norminvgauss_logpdf_derivatives', dict(z=.4, a=2.5, b=.3),
                    {'da': 'a', 'db': 'b', 'dz': 'z'}),
    'landau': ('landau_logpdf_derivatives', dict(z=.4), {'dz': 'z'}),
    'ksone': ('ksone_logpdf_derivative', dict(x=.37, n=8.), {'dx': 'x'}),
    'kstwo': ('kstwo_logpdf_derivative', dict(z=.63, n=8.), {'dz': 'z'}),
    'kstwobign': ('kstwobign_logpdf_derivative', dict(z=.9), {'dz': 'z'}),
    'irwinhall': ('irwinhall_logpdf_derivative', dict(x=1.7, n=4.), {'dx': 'x'}),
}


def logpdf(family, point):
    return float(getattr(stats, family).logpdf(*point.values()))


def derivative(family, point, arg):
    h = 1e-4*max(1., abs(point[arg]))
    f = lambda step: logpdf(family, dict(point, **{arg: point[arg]+step*h}))
    return (f(-2)-8*f(-1)+8*f(1)-f(2))/(12*h)


class SpecializedScoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        existing.ScoreBatchTests.setUpClass()
        cls.builds = existing.ScoreBatchTests.builds

    def test_all_nine_broadcast_densities_and_independent_derivatives(self):
        for api, _ in self.builds:
            for family, (_, parameters, derivatives) in CASES.items():
                first = next(iter(parameters))
                delta = .03 if family in ('ksone', 'kstwo') else .1
                args = dict(parameters, **{first: [[parameters[first]], [parameters[first]+delta]]})
                if len(parameters) > 1:
                    shape = list(parameters)[1]
                    args[shape] = [[parameters[shape], parameters[shape]+(1. if shape == 'n' else .2)]]
                result = getattr(api.score, family)(**args)
                expected_shape = (2, 2) if len(parameters) > 1 else (2, 1)
                self.assertEqual(result.outputs['logf'].shape, expected_shape)
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                for index in np.ndindex(expected_shape):
                    point = {a: float(np.broadcast_to(v, expected_shape)[index]) for a, v in args.items()}
                    with self.subTest(family=family, point=point):
                        np.testing.assert_allclose(result.outputs['logf'][index], logpdf(family, point),
                                                   rtol=0., atol=3e-8 if family == 'landau' else 3e-9)
                        for output, argument in derivatives.items():
                            np.testing.assert_allclose(result.outputs[output][index], derivative(family, point, argument),
                                rtol=3e-5 if family in ('landau', 'kstwo') else 2e-6,
                                atol=3e-7 if family in ('landau', 'kstwo') else 3e-8)

    def test_beta_and_inverse_gaussian_identities(self):
        for api, _ in self.builds:
            q, a, b = np.array([.2, .4, .7]), 2., 3.
            result = api.score.gausshyper(q, a, b, 0., .5)
            np.testing.assert_allclose(result.outputs['logf'], stats.beta.logpdf(q, a, b), atol=2e-13)
            np.testing.assert_allclose(result.outputs['da'], np.log(q)-special.digamma(a)+special.digamma(a+b), atol=2e-13)
            np.testing.assert_allclose(result.outputs['db'], np.log1p(-q)-special.digamma(b)+special.digamma(a+b), atol=2e-13)
            np.testing.assert_allclose(result.outputs['dq'], (a-1)/q-(b-1)/(1-q), atol=2e-13)
            np.testing.assert_array_equal(result.outputs['dz_shape'], 0.)
            result = api.score.gausshyper(q, a, b, .7, 0.)
            np.testing.assert_allclose(result.outputs['logf'], stats.beta.logpdf(q, a, b), atol=2e-13)
            np.testing.assert_allclose(result.outputs['dz_shape'], .7*(a/(a+b)-q), atol=2e-13)
            np.testing.assert_array_equal(result.outputs['dc'], 0.)
            x, b = np.array([.5, 1., 2.]), 2.
            result = api.score.geninvgauss(x, -.5, b)
            np.testing.assert_allclose(result.outputs['logf'], stats.invgauss.logpdf(x, 1/b, scale=b), atol=2e-13)
            np.testing.assert_allclose(result.outputs['dz'], -1.5/x-.5*b*(1-1/x**2), atol=2e-13)
            gh = api.score.genhyperbolic(x, -.5, 2.5, .3)
            nig = api.score.norminvgauss(x, 2.5, .3)
            for name in ('logf', 'da', 'db', 'dz'):
                np.testing.assert_allclose(gh.outputs[name], nig.outputs[name], atol=3e-13)

    def test_uniform_triangular_and_knot_conventions(self):
        for api, _ in self.builds:
            result = api.score.irwinhall([.2, .8], 1.)
            np.testing.assert_array_equal(result.outputs['logf'], 0.)
            np.testing.assert_array_equal(result.outputs['dx'], 0.)
            x = np.array([.3, 1.7])
            result = api.score.irwinhall(x, 2.)
            np.testing.assert_allclose(result.outputs['logf'], np.log([.3, .3]), atol=3e-15)
            np.testing.assert_allclose(result.outputs['dx'], [1/.3, -1/.3], atol=3e-14)
            # Native conventions at nonsmooth points are not finite-difference identities.
            self.assertEqual(api.score.irwinhall(1., 2.).outputs['dx'], 0.)
            self.assertEqual(api.score.ksone(.5, 8.).outputs['point_status'], 1)
            self.assertEqual(api.score.ksone(.37, 1.).outputs['dx'], 0.)

    def test_tail_and_series_regions(self):
        for api, _ in self.builds:
            for family, points in (('landau', [-4., 0., 5., 25., 100.]),
                                   ('kstwobign', [.3, .7, .9, 2.])):
                for x in points:
                    result = getattr(api.score, family)(x)
                    with self.subTest(family=family, x=x):
                        self.assertEqual(result.outputs['point_status'], 0)
                        np.testing.assert_allclose(result.outputs['logf'], logpdf(family, {'z': x}), atol=3e-7)
                        np.testing.assert_allclose(result.outputs['dz'], derivative(family, {'z': x}, 'z'),
                                                   rtol=3e-5, atol=3e-7)
            # Large observation arguments use the existing Bessel asymptotic path.
            result = api.score.norminvgauss(1e30, 2.5, .3)
            self.assertEqual(result.outputs['point_status'], 0)

    def test_invalid_nonfinite_endpoints_and_continuation(self):
        for api, _ in self.builds:
            for family, (_, params, _) in CASES.items():
                observation = next(iter(params))
                for invalid in (np.nan, np.inf, -np.inf):
                    args = dict(params, **{observation: [params[observation], invalid, params[observation]]})
                    result = getattr(api.score, family)(**args)
                    np.testing.assert_array_equal(result.outputs['point_status'], [0, 1, 0])
                    for name, value in result.outputs.items():
                        if name != 'point_status':
                            self.assertEqual(value[0], value[2])
                if len(params) > 1:
                    shape = 'a' if family in ('gausshyper', 'genhyperbolic', 'norminvgauss') else 'b' if family == 'geninvgauss' else 'n'
                    result = getattr(api.score, family)(**dict(params, **{shape: [params[shape], -1., params[shape]]}))
                    np.testing.assert_array_equal(result.outputs['point_status'], [0, 1, 0])
                    for shape in list(params)[1:]:
                        for invalid in (np.nan, np.inf, -np.inf):
                            result = getattr(api.score, family)(**dict(params, **{shape: invalid}))
                            self.assertEqual(result.outputs['point_status'], 1)
            for call in (lambda: api.score.gausshyper(0., 2., 3., .7, .5),
                         lambda: api.score.gausshyper(1., 2., 3., .7, .5),
                         lambda: api.score.geninvgauss(0., .7, 2.),
                         lambda: api.score.kstwobign(0.), lambda: api.score.kstwobign(-1.),
                         lambda: api.score.kstwo(.5/8., 8.), lambda: api.score.irwinhall(0., 4.)):
                self.assertEqual(call().outputs['point_status'], 1)
            result = api.score.genhyperbolic(.4, -.5, 2., 2.)
            self.assertEqual(result.outputs['point_status'], 1)
            self.assertTrue(np.isnan(result.outputs['da']))

    def test_integer_and_quadrature_guards(self):
        for api, _ in self.builds:
            for family in ('ksone', 'kstwo', 'irwinhall'):
                for n in (np.nan, np.inf, -np.inf, 1e100, -1e100, 2147483647., 1.5):
                    result = getattr(api.score, family)(.37, n)
                    self.assertEqual(result.outputs['point_status'], 1)
                    self.assertTrue(np.isnan(result.outputs['logf']))
            for call in (lambda: api.score.gausshyper(.4, 1e-320, 2., .7, .5),
                         lambda: api.score.geninvgauss(1., 1e30, 2.),
                         lambda: api.score.geninvgauss(1., 1e308, 2.),
                         lambda: api.score.geninvgauss(1., .7, 1e-320),
                         lambda: api.score.genhyperbolic(.4, .7, 1e30, .3)):
                result = call()
                self.assertEqual(result.outputs['point_status'], 1)
                self.assertTrue(all(np.isnan(value) for name, value in result.outputs.items() if name != 'point_status'))

    def test_layouts_empty_scalar_outputs_and_rejections(self):
        for api, _ in self.builds:
            for family, (_, params, _) in CASES.items():
                first = next(iter(params))
                args = dict(params, **{first: np.full((4, 2), params[first], dtype='>f8')[::2]})
                expected = getattr(api.score, family)(**args)
                for order in ('C', 'F'):
                    out = {name: np.empty((2, 2), dtype=np.intc if name == 'point_status' else np.float64, order=order)
                           for name in expected.outputs}
                    actual = getattr(api.score, family)(**args, out=out)
                    for name, value in out.items():
                        self.assertIs(actual.outputs[name], value)
                        np.testing.assert_array_equal(value, expected.outputs[name])
                empty = getattr(api.score, family)(**dict(params, **{first: np.empty((0, 2))}))
                self.assertTrue(all(v.shape == (0, 2) for v in empty.outputs.values()))
                scalar = getattr(api.score, family)(**params)
                self.assertTrue(all(v.shape == () for v in scalar.outputs.values()))
                original = np.full(3, params[first]); protected = np.full(3, 777.)
                for out in (dict(logf=original), dict(logf=np.empty(3, dtype=np.float32)),
                            dict(logf=np.empty(3, dtype='>f8')), dict(logf=np.empty(2)),
                            dict(logf=protected, **{next(k for k in expected.outputs if k not in ('logf', 'point_status')): protected})):
                    with self.assertRaises((TypeError, ValueError)):
                        getattr(api.score, family)(**dict(params, **{first: original}), out=out)
                np.testing.assert_array_equal(original, params[first])
                np.testing.assert_array_equal(protected, 777.)

    def test_native_and_c_agreement(self):
        for _, meta in self.builds:
            folder = Path(meta['folder']); exe = folder/'native_specialized_score.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_specialized_score_batch.f90', meta['path'], meta['baseline_library'], '-o', exe])
            run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_c_and_cpp_all_nine_clients(self):
        for api, meta in self.builds:
            folder = Path(meta['folder'])
            lines = ['#include "scifort_generated_score_batch.h"', '#include <math.h>', 'int main(void) {', 'int point,status=-1;']
            for index, (family, (name, values, _)) in enumerate(CASES.items()):
                spec = api.score_batch._specs[name]; names = {}; lines += ['point=777;']
                for argument in spec['arguments']:
                    if argument in ('status', 'point_status'):
                        names[argument] = '&status' if argument == 'status' else '&point'
                    else:
                        variable = 'b'+str(index)+'_'+argument; names[argument] = '&'+variable
                        lines += ['double '+variable+'='+str(values.get(argument, 777.))+';']
                call = lambda n: spec['symbol']+'('+','.join([str(n), *[names[a] for a in spec['arguments']]])+');'
                lines += [call(0), 'if(status || point!=777) return 1;', call(-1), 'if(status!=1 || point!=777) return 2;',
                          call(1), 'if(status || point || !isfinite(b'+str(index)+'_logf)) return 3;']
            lines += ['return 0;', '}']; source = folder/'specialized_score_client.c'
            source.write_text('\n'.join(lines)+'\n', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('specialized_client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))


if __name__ == '__main__':
    unittest.main()
