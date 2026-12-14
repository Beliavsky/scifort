# SPDX-License-Identifier: MIT
"""Every aggregate-score overload, native agreement and Python/C memory contracts."""
import ctypes as C
import os
from pathlib import Path
import shutil
from types import SimpleNamespace
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import stats
from scifort import _generated, AggregateScores, Scores
import test_quadrature_c_api as fixture
from aggregate_score_cases import ROOT, score_cases, variant, reference_source


class AggregateScoreTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',
             'src/c_api/generated/aggregate_scores_generated.f90')
    build_label = os.environ.get('AGGREGATE_SCORE_BUILD_LABEL', 'aggregate-scores')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.raw = _generated.Aggregate_scores(cls.library)
        cls.aggregate = AggregateScores(cls.raw)
        cls.scores = Scores(SimpleNamespace(score_batch=object(), aggregate_scores=cls.raw))
        cls.rows = score_cases()
        source, cls.total = reference_source(cls.rows,
            trace=os.environ.get('AGGREGATE_SCORE_REFERENCE_TRACE') == '1')
        path = cls.folder/'all_score_reference.f90'
        path.write_text(source, encoding='ascii')
        target = cls.folder/('score_reference.dll' if os.name == 'nt' else 'score_reference.so')
        fixture.run([cls.compiler, *cls.flags, '-shared', '-fPIC', '-I', cls.folder,
                     '-J', cls.folder, path, *cls.objects, '-o', target], cwd=cls.folder)
        cls.reference_library = C.CDLL(str(target))
        cls.reference = cls.reference_library.aggregate_score_reference
        cls.reference.argtypes = [C.c_int, C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS'),
            C.POINTER(C.c_int)]
        cls.reference.restype = None

    def parameters(self, row, values):
        aliases = self.raw._specs[row['name']].get('input_names', {})
        return {aliases.get(name, name): value for name, value in values.items()}

    def test_all_151_entries_match_native_in_six_regimes(self):
        self.assertEqual(len(self.rows), 151)
        self.assertEqual(len(self.aggregate.families), 130)
        self.assertEqual(set(self.raw._specs), {row['name'] for row in self.rows})
        for mode in range(6):
            expected = np.empty(self.total, dtype=np.float64)
            status = C.c_int(-1)
            self.reference(mode, self.total, expected, C.byref(status))
            self.assertEqual(status.value, 0)
            offset = 0
            for row in self.rows:
                with self.subTest(entry=row['name'], regime=mode):
                    data, parameters = variant(row, mode)
                    result = getattr(self.raw, row['name'])(data, **self.parameters(row, parameters))
                    self.assertEqual(result.status, 0)
                    gradient = result.outputs['gradient']
                    self.assertEqual(gradient.shape, (row['size'],))
                    np.testing.assert_array_equal(gradient, expected[offset:offset+row['size']])
                    if mode == 0:
                        self.assertTrue(np.isfinite(gradient).all())
                offset += row['size']

    def test_facade_dispatches_every_family_and_typed_overload(self):
        self.assertEqual(self.scores.aggregate.families, self.aggregate.families)
        for row in self.rows:
            for mode in (0, 1, 3, 4):
                with self.subTest(entry=row['name'], regime=mode):
                    data, parameters = variant(row, mode)
                    parameters = self.parameters(row, parameters)
                    expected = getattr(self.raw, row['name'])(data, **parameters).outputs['gradient']
                    actual = getattr(self.scores.aggregate, row['family'])(data, **parameters)
                    np.testing.assert_array_equal(actual, expected)
        self.assertIn('normal', dir(self.aggregate))
        old = Scores(SimpleNamespace(score_batch=object()))
        with self.assertRaises(AttributeError):
            old.aggregate

    def test_component_order_and_fixed_count_exclusions(self):
        for row in self.rows:
            options = {'p': row['parameters']['p']} if row['family'] == 'poisson_binom' else {}
            names = self.aggregate.component_names(row['family'], **options)
            self.assertEqual(len(names), row['size'], row['name'])
        self.assertEqual(self.aggregate.component_names('gamma'), ('a', 'loc', 'scale'))
        self.assertEqual(self.aggregate.component_names('binomial'), ('p',))
        self.assertEqual(self.aggregate.component_names('negative_binomial'), ('n', 'p'))
        self.assertEqual(self.aggregate.component_names('irwinhall'), ('loc', 'scale'))
        self.assertEqual(self.aggregate.component_names('hypergeom'), ())
        self.assertEqual(self.aggregate.component_names('poisson_binom', p=[.2, .4]),
                         ('p[0]', 'p[1]'))

    def test_analytic_and_independent_density_derivatives(self):
        data = np.array([-1., .5, 2.])
        np.testing.assert_allclose(self.aggregate.normal(data, loc=.2, scale=1.3),
                                  [.9/1.3**2, (4.77/1.3**2-3)/1.3], rtol=2e-14)
        np.testing.assert_allclose(self.aggregate.bernoulli([0, 1, 1], p=.4),
                                  [2/.4-1/.6], rtol=2e-14)
        np.testing.assert_allclose(self.aggregate.planck([0, 1, 2], lambda_=.8),
                                  [3/np.expm1(.8)-3], rtol=2e-14)
        data = np.array([.23, .41, .67])
        for family, shapes in (('gamma', {'a': 2.3}), ('beta', {'a': 2.3, 'b': 3.2})):
            parameters = dict(shapes, loc=0., scale=1.)
            expected = []
            for name, value in parameters.items():
                high = dict(parameters); low = dict(parameters)
                high[name] = value+1e-6; low[name] = value-1e-6
                distribution = getattr(stats, family)
                expected.append((distribution.logpdf(data, **high).sum()-
                                 distribution.logpdf(data, **low).sum())/2e-6)
            np.testing.assert_allclose(getattr(self.aggregate, family)(data, **parameters),
                                       expected, rtol=2e-7, atol=5e-9)

    def test_poisson_binomial_vector_gradient_and_input_aliases(self):
        probabilities = np.array([.2, .4, .7])
        def likelihood(p):
            coefficients = np.array([1.])
            for value in p:
                coefficients = np.convolve(coefficients, [1-value, value])
            return np.log(coefficients[[1, 2]]).sum()
        expected = []
        for index in range(3):
            high = probabilities.copy(); low = probabilities.copy()
            high[index] += 1e-6; low[index] -= 1e-6
            expected.append((likelihood(high)-likelihood(low))/2e-6)
        np.testing.assert_allclose(self.aggregate.poisson_binom([1, 2], p=probabilities),
                                   expected, rtol=2e-8, atol=2e-10)
        shared = probabilities.copy()
        actual = self.aggregate.poisson_binom(shared, p=shared)
        baseline = self.aggregate.poisson_binom(shared.copy(), p=shared.copy())
        np.testing.assert_array_equal(actual, baseline)
        np.testing.assert_array_equal(shared, probabilities)

    def test_buffers_types_strides_and_invalid_calls(self):
        data = np.array([-.4, .3, 1.2])
        expected = self.aggregate.normal(data)
        for values in (data.astype('>f8'), np.repeat(data, 2)[::2], data.copy()):
            values.setflags(write=False)
            np.testing.assert_array_equal(self.aggregate.normal(values), expected)
        destination = np.empty(2)
        self.assertIs(self.aggregate.normal(data, out=destination), destination)
        np.testing.assert_array_equal(destination, expected)
        self.assertTrue(np.isnan(self.aggregate.normal(data, scale=-1.)).all())
        self.assertEqual(self.aggregate.hypergeom([1], m=12, n=5, draws=4).shape, (0,))
        for bad in ([[1.]], [1j], ['bad'], np.ma.array([1.], mask=[True])):
            with self.subTest(bad=repr(bad)):
                with self.assertRaises((TypeError, ValueError)):
                    self.aggregate.normal(bad)
        with self.assertRaises(TypeError):
            self.aggregate.normal(data, loc=np.ma.array(.2, mask=True))
        with self.assertRaises(TypeError):
            self.aggregate.poisson_binom([1, 2], p=np.ma.array([.2, .4], mask=[True, False]))
        shared = np.ones(2)
        with self.assertRaises(ValueError):
            self.aggregate.normal(shared, out=shared)
        with self.assertRaises(ValueError):
            self.aggregate.poisson([0, 2**40], mu=2.)
        with self.assertRaises(TypeError):
            self.aggregate.normal(data, nscore=1)
        with self.assertRaises(ValueError):
            self.aggregate.evaluate('missing', data)
        with self.assertRaises(AttributeError):
            self.aggregate.missing
        with self.assertRaises((TypeError, ValueError)):
            self.aggregate.normal(np.ones(2), out=np.ones(1))
        result = self.raw.normal_score(data, nscore=1)
        self.assertEqual(result.status, 9)
        np.testing.assert_array_equal(result.outputs['gradient'], np.zeros(1))

    def test_independent_concurrent_calls(self):
        observations = [np.linspace(-.5, 1.2, 2000)+index*.01 for index in range(32)]
        expected = [self.aggregate.normal(data) for data in observations]
        with ThreadPoolExecutor(max_workers=8) as pool:
            for actual, reference in zip(pool.map(self.aggregate.normal, observations), expected):
                np.testing.assert_array_equal(actual, reference)

    def test_concurrent_family_calls(self):
        calls = [(row, self.parameters(row, row['parameters'])) for row in self.rows]
        expected = [getattr(self.aggregate, row['family'])(row['data'], **parameters)
                    for row, parameters in calls]
        def evaluate(call):
            row, parameters = call
            return getattr(self.aggregate, row['family'])(row['data'], **parameters)
        with ThreadPoolExecutor(max_workers=8) as pool:
            for actual, reference in zip(pool.map(evaluate, calls*2), expected*2):
                np.testing.assert_array_equal(actual, reference)

    def test_strict_c_and_cpp_clients(self):
        source = ROOT/'bindings/python/tests/fixtures/aggregate_score_client.c'
        for variable, default, standard in (('CC', 'gcc', 'c11'), ('CXX', 'g++', 'c++11')):
            compiler = shutil.which(os.environ.get(variable, default))
            if compiler is None:
                self.skipTest(default+' required')
            target = self.folder/(default.replace('+', 'p')+'_aggregate_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', ROOT/'include', source, self.path, '-o', target],
                        cwd=self.folder, env=self.environment)
            fixture.run([target], cwd=self.folder, env=self.environment)

    def test_native_integer_shape_regression(self):
        source = ROOT/'test/test_integer_shape_validation.f90'
        target = self.folder/'integer_shape_validation.exe'
        fixture.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                     source, *self.objects, '-o', target], cwd=self.folder, env=self.environment)
        fixture.run([target], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
