# SPDX-License-Identifier: MIT
"""Native/C agreement and independent distribution score references."""
import ctypes as C
from fractions import Fraction
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import stats
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.score import Scores

ROOT = helpers.ROOT
CASES = {
    'ncf': ('ncf_logpdf_derivatives', dict(x=1.5, dfn=4., dfd=9., nc=2.), ('ddfn', 'ddfd', 'dnc', 'dx')),
    'nct': ('nct_logpdf_derivatives', dict(z=.7, df=6., nc=.5), ('ddf', 'dnc', 'dz')),
    'ncx2': ('ncx2_logpdf_derivatives', dict(x=3., df=5., nc=2.), ('ddf', 'dnc', 'dx')),
    'skellam': ('skellam_logpmf_derivatives', dict(k=1., mu1=3., mu2=2.), ('dmu1', 'dmu2')),
    'nchypergeom_fisher': ('nchypergeom_fisher_logpmf_derivative_odds',
                         dict(count=2., m=14., n=6., draws=5., odds=1.5), ('dodds',)),
    'nchypergeom_wallenius': ('nchypergeom_wallenius_logpmf_derivative_odds',
                            dict(count=2., m=14., n=6., draws=5., odds=1.5), ('dodds',)),
}


def reference(family, parameters):
    values = list(parameters.values())
    dist = getattr(stats, family)
    return float((dist.logpdf if family in ('ncf', 'nct', 'ncx2') else dist.logpmf)(*values))


def derivative(family, parameters, argument):
    value = parameters[argument]
    h = 1e-4*max(1., abs(value))
    f = lambda step: reference(family, dict(parameters, **{argument: value+step*h}))
    return (f(-2)-8*f(-1)+8*f(1)-f(2))/(12*h)


def finite_population(family, m, n, draws, odds):
    """Independent rational combinatorics or enumeration of ordered draw types."""
    odds = Fraction(odds)
    if family == 'nchypergeom_fisher':
        weights = [Fraction(math.comb(n, k)*math.comb(m-n, draws-k))*odds**k
                   if 0 <= k <= n and 0 <= draws-k <= m-n else Fraction(0)
                   for k in range(draws+1)]
        total = sum(weights)
        means = sum(k*w for k, w in enumerate(weights))/total
        return [w/total for w in weights], [(k-means)/odds for k in range(draws+1)]
    masses, derivatives = [Fraction(0)]*(draws+1), [Fraction(0)]*(draws+1)
    for sequence in itertools.product((0, 1), repeat=draws):
        first, second = n, m-n
        probability, score = Fraction(1), Fraction(0)
        for bit in sequence:
            selected = first if bit else second
            if selected == 0:
                probability = Fraction(0)
                break
            denominator = odds*first+second
            probability *= (odds*first if bit else second)/denominator
            score += (1/odds if bit else 0)-first/denominator
            first -= bit
            second -= 1-bit
        masses[sum(sequence)] += probability
        derivatives[sum(sequence)] += probability*score
    return masses, [d/p if p else None for d, p in zip(derivatives, masses)]


class ScoreBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if getattr(cls, '_initialized', False):
            return
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds, cls.handles = [], []
        baseline = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if baseline:
            if os.name != 'nt':
                raise ValueError('focused baseline mode is Windows-only')
            baseline = Path(baseline).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('score-batch-checked' if checked else 'score-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'score_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                 ROOT/'src/c_api/score_batch_bridge.f90', ROOT/'src/c_api/generated/score_batch_generated.f90',
                 baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            owner = types.SimpleNamespace(score_batch=_generated.Score_batch(C.CDLL(str(path))))
            owner.score = Scores(owner)
            cls.builds = [(owner, dict(meta, flags=flags, folder=str(folder), baseline=str(baseline),
                                      baseline_library=str(baseline/'scifort.dll'), path=str(path)))]
        else:
            for checked in (True, False):
                path, meta = helpers.build(checked=checked)
                cls.builds.append((Scifort(path, dll_directories=meta['dll_directories']),
                                   dict(meta, folder=str(path.parent), path=str(path), baseline=str(path.parent),
                                        baseline_library=str(path))))
        cls._initialized = True

    def test_all_families_broadcast_log_values_and_independent_derivatives(self):
        for api, _ in self.builds:
            for family, (_, parameters, derivatives) in CASES.items():
                args = dict(parameters)
                observation = next(iter(args))
                # Observation and parameter axes vary independently.
                args[observation] = np.array([[parameters[observation]], [parameters[observation]+1]])
                shape_arg = next(a for a in parameters if a not in (observation, 'm', 'n', 'draws'))
                args[shape_arg] = np.array([[parameters[shape_arg], parameters[shape_arg]*1.2]])
                result = getattr(api.score, family)(**args)
                self.assertEqual(result.outputs['logf'].shape, (2, 2))
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                for i, j in np.ndindex(2, 2):
                    point = {a: float(np.broadcast_to(v, (2, 2))[i, j]) for a, v in args.items()}
                    with self.subTest(family=family, point=point):
                        tolerance = 2e-6 if family == 'nct' else 2e-10
                        np.testing.assert_allclose(result.outputs['logf'][i, j], reference(family, point),
                                                   rtol=0., atol=tolerance)
                        score_args = {'ddfn': 'dfn', 'ddfd': 'dfd', 'dnc': 'nc', 'dx': 'x', 'ddf': 'df',
                                      'dz': 'z', 'dmu1': 'mu1', 'dmu2': 'mu2', 'dodds': 'odds'}
                        for output in derivatives:
                            expected = derivative(family, point, score_args[output])
                            np.testing.assert_allclose(result.outputs[output][i, j], expected,
                                rtol=5e-5 if family == 'nct' else 3e-7,
                                atol=3e-6 if family == 'nct' else 3e-9)

    def test_exact_finite_population_scores_including_degenerate_support(self):
        for api, _ in self.builds:
            for family in ('nchypergeom_fisher', 'nchypergeom_wallenius'):
                for m, n, draws in ((9, 4, 4), (9, 0, 3), (9, 9, 3), (9, 4, 0)):
                    for odds in (.5, 1., 2.):
                        masses, scores = finite_population(family, m, n, draws, odds)
                        result = getattr(api.score, family)(np.arange(draws+1), m, n, draws, odds)
                        for k, mass in enumerate(masses):
                            if mass:
                                np.testing.assert_allclose(result.outputs['logf'][k], math.log(float(mass)), atol=2e-14)
                                np.testing.assert_allclose(result.outputs['dodds'][k], float(scores[k]), atol=3e-14)
                                self.assertEqual(result.outputs['point_status'][k], 0)
                            else:
                                self.assertEqual(result.outputs['logf'][k], -np.inf)
                                self.assertTrue(np.isnan(result.outputs['dodds'][k]))
                                self.assertEqual(result.outputs['point_status'][k], 1)

    def test_central_and_infinite_df_identities(self):
        from scipy.special import digamma
        for api, _ in self.builds:
            x, df = np.array([.5, 3., 15.]), 5.
            result = api.score.ncx2(x, df, 0.)
            np.testing.assert_allclose(result.outputs['logf'], stats.chi2.logpdf(x, df), atol=3e-14)
            np.testing.assert_allclose(result.outputs['ddf'], .5*(np.log(x/2)-digamma(df/2)), atol=3e-14)
            np.testing.assert_allclose(result.outputs['dnc'], .5*(x/df-1), atol=3e-14)
            np.testing.assert_allclose(result.outputs['dx'], (df/2-1)/x-.5, atol=3e-14)
            result = api.score.ncf(x, 4., 9., 0.)
            np.testing.assert_allclose(result.outputs['logf'], stats.f.logpdf(x, 4., 9.), atol=3e-14)
            result = api.score.nct(x, np.inf, .5)
            np.testing.assert_allclose(result.outputs['logf'], stats.norm.logpdf(x, loc=.5), atol=3e-14)
            np.testing.assert_array_equal(result.outputs['ddf'], 0.)
            np.testing.assert_allclose(result.outputs['dnc'], x-.5, atol=0.)
            np.testing.assert_allclose(result.outputs['dz'], .5-x, atol=0.)

    def test_invalid_points_nonfinite_endpoints_and_integer_guards(self):
        for api, _ in self.builds:
            for family, (_, parameters, _) in CASES.items():
                bad_arg = 'dfn' if family == 'ncf' else 'df' if family in ('nct', 'ncx2') else 'mu1' if family == 'skellam' else 'odds'
                result = getattr(api.score, family)(**dict(parameters, **{bad_arg: [parameters[bad_arg], -1., parameters[bad_arg]]}))
                np.testing.assert_array_equal(result.outputs['point_status'], [0, 1, 0])
                for name, value in result.outputs.items():
                    if name != 'point_status':
                        self.assertTrue(np.isnan(value[1]))
                        self.assertEqual(value[0], value[2])
                observation = next(iter(parameters))
                for value in (np.nan, -np.inf, np.inf):
                    result = getattr(api.score, family)(**dict(parameters, **{observation: value}))
                    self.assertEqual(result.outputs['point_status'], 1)
            for call in (lambda: api.score.ncf(1., 4., 9., 1e100), lambda: api.score.ncx2(1., 5., 1e100),
                         lambda: api.score.skellam(1e100, 2., 3.), lambda: api.score.skellam(1., 1e100, 1e100),
                         lambda: api.score.nchypergeom_wallenius(1e100, 9., 4., 3., 2.),
                         lambda: api.score.nchypergeom_wallenius(1., 2147483647., 4., 2147483647., 2.),
                         lambda: api.score.nchypergeom_fisher(2147483647., 2147483647.,
                                                            2147483647., 2147483647., 2.)):
                result = call()
                self.assertEqual(result.outputs['point_status'], 1)
                self.assertTrue(np.isnan(result.outputs['logf']))
            # Positive-support density derivatives are undefined at the lower endpoint.
            for family in ('ncf', 'ncx2'):
                _, args, _ = CASES[family]
                result = getattr(api.score, family)(**dict(args, x=0.))
                self.assertEqual(result.outputs['point_status'], 1)
            for family in ('skellam', 'nchypergeom_fisher', 'nchypergeom_wallenius'):
                _, args, _ = CASES[family]
                result = getattr(api.score, family)(**dict(args, **{next(iter(args)): 1.5}))
                self.assertEqual(result.outputs['point_status'], 1)

    def test_layouts_empty_batches_and_caller_outputs(self):
        for api, _ in self.builds:
            for family, (_, parameters, _) in CASES.items():
                first = next(iter(parameters))
                args = dict(parameters, **{first: np.full((4, 2), parameters[first], dtype='>f8')[::2]})
                expected = getattr(api.score, family)(**args)
                for order in ('C', 'F'):
                    out = {name: np.empty((2, 2), dtype=np.intc if name == 'point_status' else np.float64, order=order)
                           for name in expected.outputs}
                    actual = getattr(api.score, family)(**args, out=out)
                    for name, value in out.items():
                        self.assertIs(actual.outputs[name], value)
                        np.testing.assert_array_equal(value, expected.outputs[name])
                empty = getattr(api.score, family)(**dict(parameters, **{first: np.empty((0, 2))}))
                self.assertTrue(all(value.shape == (0, 2) for value in empty.outputs.values()))
                scalar = getattr(api.score, family)(**parameters)
                self.assertTrue(all(value.shape == () for value in scalar.outputs.values()))

    def test_type_shape_alias_rejections_preserve_outputs(self):
        for api, _ in self.builds:
            x = np.ones(3)
            for invalid in ([True], [1j], ['1']):
                with self.assertRaises(TypeError):
                    api.score.ncx2(invalid, 5., 2.)
            buffers = dict(logf=np.full(3, 777.), dx=np.full(3, 777.))
            for out in (dict(logf=x), dict(logf=np.empty(3, dtype=np.float32)),
                        dict(logf=np.empty(3, dtype='>f8')), dict(logf=np.empty(2)),
                        dict(logf=buffers['logf'], dx=buffers['logf']), dict(unknown=np.empty(3))):
                with self.assertRaises((TypeError, ValueError)):
                    api.score.ncx2(x, 5., 2., out=out)
            with self.assertRaises(ValueError):
                api.score.ncx2(x, np.ones(2), 2., out=buffers)
            np.testing.assert_array_equal(x, 1.)
            np.testing.assert_array_equal(buffers['logf'], 777.)
            np.testing.assert_array_equal(buffers['dx'], 777.)

    def test_native_and_c_agreement(self):
        for _, meta in self.builds:
            folder = Path(meta['folder']); exe = folder/'native_score_batch.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_score_batch.f90', meta['path'], meta['baseline_library'], '-o', exe])
            run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_c_and_cpp_clients(self):
        for api, meta in self.builds:
            folder = Path(meta['folder'])
            lines = ['#include "scifort_generated_score_batch.h"', '#include <math.h>',
                     'int main(void) {', 'int point=777,status=-1;']
            for index, (family, (name, values, _)) in enumerate(CASES.items()):
                spec = api.score_batch._specs[name]
                lines += ['point=777;']
                names = {}
                for argument in spec['arguments']:
                    if argument in ('status', 'point_status'):
                        names[argument] = '&status' if argument == 'status' else '&point'
                    else:
                        variable = 'b'+str(index)+'_'+argument
                        names[argument] = '&'+variable
                        lines += ['double '+variable+'='+str(values.get(argument, 777.))+';']
                call = lambda n: spec['symbol']+'('+','.join([str(n), *[names[a] for a in spec['arguments']]])+');'
                lines += [call(0), 'if(status || point!=777) return 1;', call(-1), 'if(status!=1 || point!=777) return 2;',
                          call(1), 'if(status || point || !isfinite(b'+str(index)+'_logf)) return 3;']
            lines += ['return 0;', '}']
            source = folder/'score_client.c'; source.write_text('\n'.join(lines)+'\n', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_documentation_and_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            registered = Scifort('not-loaded')
        self.assertIs(registered.score._bridge, registered.score_batch)
        self.assertEqual(len(registered.score_batch._specs), 15)
        for api, _ in self.builds:
            namespace = dict(api=api)
            for source in re.findall(r'```python\n(.*?)```', (ROOT/'docs/score_batch_c_api.md').read_text(), re.S):
                exec(compile(source, '<score-example>', 'exec'), namespace)


if __name__ == '__main__':
    unittest.main()
