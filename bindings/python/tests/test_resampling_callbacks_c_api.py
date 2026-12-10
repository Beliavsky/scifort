# SPDX-License-Identifier: MIT
"""Generated custom bootstrap/permutation calls, explicit RNG and callback failures."""
import hashlib
import shutil
from pathlib import Path
from types import SimpleNamespace
import unittest
import warnings

import numpy as np
from scipy import stats

from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.random import RandomState
from scifort.resampling import Resampling
import test_resampling_c_api as original


def one(x):
    return np.mean(x*x)


def two(x, y):
    return one(x)-one(y)


class ResamplingCallbackTests(unittest.TestCase):
    roots = (*_Fixture.roots, 'src/c_api/generated/resampling_generated.f90',
             'src/c_api/generated/resampling_callbacks_generated.f90')
    setup_fixture = staticmethod(_Fixture.setUpClass.__func__)
    test_original_native_resampling_programs = original.ResamplingTests.test_original_native_resampling_programs

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.resampling = Resampling(_generated.Resampling_slices(cls.library),
                                    _generated.Resampling_callbacks(cls.library))

    def stream(self, seed=114):
        return RandomState(SimpleNamespace(_library=self.library), seed)

    def test_bootstrap_saved_scipy_replicates_all_methods(self):
        x, y = np.array([1., 3., 2., 6., 4., 5.]), np.array([2., 4., 3., 7., 5., 1.])
        for data, function in (((x,), one), ((x, y), two), ((x, y[:4]), two)):
            for paired in (False, True) if len(data) == 2 and len(data[0]) == len(data[1]) else (False,):
                for method in ('percentile', 'basic', 'BCa'):
                    for alternative in ('two-sided', 'less', 'greater'):
                        actual = self.resampling.bootstrap(data, function, state=self.stream(),
                            n_resamples=31, confidence_level=.9, method=method,
                            alternative=alternative, paired=paired)
                        saved = SimpleNamespace(bootstrap_distribution=actual.outputs['bootstrap_distribution'])
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore')
                            reference = stats.bootstrap(data, function, n_resamples=0, bootstrap_result=saved,
                                confidence_level=.9, method=method, alternative=alternative,
                                paired=paired, vectorized=False)
                        self.assertEqual(actual.status, 0)
                        self.assertEqual(actual.outputs['count'], 31)
                        np.testing.assert_allclose(actual.outputs['statistic'], function(*data), rtol=3e-15)
                        for name, expected in (('standard_error', reference.standard_error),
                                               ('confidence_low', reference.confidence_interval.low),
                                               ('confidence_high', reference.confidence_interval.high)):
                            np.testing.assert_allclose(actual.outputs[name], expected, rtol=2e-12, atol=2e-13,
                                                       equal_nan=True)

    def test_permutation_exact_and_randomized_replay(self):
        x, y = np.array([1., 3., 2.]), np.array([2., 4., 1.])
        for kind in ('independent', 'samples', 'pairings'):
            for alternative in ('two-sided', 'less', 'greater'):
                state = self.stream()
                before = state.state
                actual = self.resampling.permutation_test((x, y), two, state=state, n_resamples=100,
                    permutation_type=kind, alternative=alternative)
                reference = stats.permutation_test((x, y), two, n_resamples=np.inf,
                    permutation_type=kind, alternative=alternative, vectorized=False)
                self.assertEqual(actual.outputs['exact'], 1)
                self.assertEqual(actual.outputs['count'], reference.null_distribution.size)
                np.testing.assert_allclose(actual.outputs['pvalue'], reference.pvalue, atol=1e-15)
                n = int(actual.outputs['count'])
                np.testing.assert_allclose(np.sort(actual.outputs['null_distribution'][:n]),
                                           np.sort(reference.null_distribution), atol=2e-14)
                self.assertTrue(np.isnan(actual.outputs['null_distribution'][n:]).all())
                np.testing.assert_array_equal(state.state, before)
                left, right = self.stream(), self.stream()
                a = self.resampling.permutation_test((x, y), two, state=left, n_resamples=3,
                                                     permutation_type=kind, alternative=alternative)
                b = self.resampling.permutation_test((x, y), two, state=right, n_resamples=3,
                                                     permutation_type=kind, alternative=alternative)
                for key in a.outputs:
                    np.testing.assert_array_equal(a.outputs[key], b.outputs[key])
                np.testing.assert_array_equal(left.state, right.state)
                self.assertFalse(np.array_equal(left.state, before))

    def test_axes_batches_singletons_and_nan_rules(self):
        for rank in range(1, 16):
            shape = (5,) if rank == 1 else (5,)+(1,)*(rank-2)+(2,)
            x = np.arange(np.prod(shape), dtype=float).reshape(shape)+1
            actual = self.resampling.bootstrap((x,), one, state=self.stream(), n_resamples=9,
                                               method='percentile', axis=0, keepdims=True)
            self.assertEqual(actual.outputs['statistic'].shape, (1,)+shape[1:])
            np.testing.assert_allclose(actual.outputs['statistic'], np.mean(x*x, axis=0, keepdims=True))
        for operation in ('bootstrap', 'bootstrap_percentile'):
            if operation == 'bootstrap':
                r = self.resampling.bootstrap(([3.],), one, state=self.stream(), n_resamples=7,
                                              method='percentile', allow_singleton=True)
            else:
                r = self.resampling.bootstrap_percentile([3.], one, state=self.stream(), n_resamples=7)
            np.testing.assert_array_equal(r.outputs['bootstrap_distribution'], 9.)
            self.assertEqual(r.outputs['confidence_low'], 9.)
            self.assertEqual(r.outputs['confidence_high'], 9.)
        x, y = np.array([1., np.nan, 3., 4.]), np.array([2., 5., np.nan, 7.])
        r = self.resampling.bootstrap((x, y), two, state=self.stream(), n_resamples=9, paired=True,
                                      nan_policy='omit', method='percentile')
        reference = self.resampling.bootstrap(([1., 4.], [2., 7.]), two, state=self.stream(),
                                              n_resamples=9, paired=True, method='percentile')
        for key in r.outputs:
            np.testing.assert_array_equal(r.outputs[key], reference.outputs[key])
        forwarded = self.resampling.bootstrap((x,), np.nansum, state=self.stream(),
                                               n_resamples=9, method='percentile')
        self.assertEqual(forwarded.outputs['statistic'], np.nansum(x))
        for method in ('bootstrap', 'permutation_test'):
            state = self.stream()
            before = state.state
            with self.assertRaises(ValueError):
                getattr(self.resampling, method)((x, y), two, state=state, n_resamples=9, nan_policy='raise')
            np.testing.assert_array_equal(state.state, before)
        def never(x): raise AssertionError('empty batch invoked statistic')
        r = self.resampling.bootstrap((np.empty((5, 0)),), never, state=self.stream(), n_resamples=9)
        self.assertEqual(r.outputs['statistic'].shape, (0,))

    def test_exception_rollback_owner_guards_and_output_canaries(self):
        x = np.array([1., 2., 4., 6.])
        reference = self.resampling.bootstrap((x,), one, state=self.stream(), n_resamples=9, method='basic')
        out = {k: np.full_like(v, -77, order='F') for k, v in reference.outputs.items()}
        class Failure(BaseException): pass
        error = Failure('statistic failed')
        calls = []
        def broken(x):
            calls.append(1)
            if len(calls) == 3: raise error
            return one(x)
        state = self.stream()
        before = state.state
        with self.assertRaises(Failure) as caught:
            self.resampling.bootstrap((x,), broken, state=state, n_resamples=9, method='basic', out=out)
        self.assertIs(caught.exception, error)
        np.testing.assert_array_equal(state.state, before)
        for value in out.values(): np.testing.assert_array_equal(value, -77)
        for operation in (lambda: state.uniform(1), lambda: state.set_state(before),
                          lambda: self.resampling.bootstrap((x,), one, state=state, n_resamples=3)):
            def reuse(x):
                operation()
                return one(x)
            with self.assertRaises(RuntimeError):
                self.resampling.bootstrap((x,), reuse, state=state, n_resamples=9)
            np.testing.assert_array_equal(state.state, before)
        independent = self.stream(19)
        def nested(x):
            return self.resampling.bootstrap_percentile([2.], one, state=independent,
                                                        n_resamples=3).outputs['statistic']+one(x)
        self.assertEqual(self.resampling.bootstrap((x,), nested, state=state, n_resamples=3,
                                                   method='percentile').outputs['statistic'], 4+one(x))
        state.set_state(before)
        written = self.resampling.bootstrap((x,), one, state=state, n_resamples=9, method='basic', out=out)
        for key in out:
            self.assertIs(written.outputs[key], out[key])
            np.testing.assert_array_equal(out[key], reference.outputs[key])

    def test_direct_rng_replay_validation_and_snapshot(self):
        a, b = self.stream(91), self.stream(91)
        before = a.state
        self.assertEqual(a.uniform(0).shape, (0,))
        np.testing.assert_array_equal(a.state, before)
        out = np.empty(11)
        self.assertIs(a.uniform(11, out=out), out)
        np.testing.assert_array_equal(out, b.uniform(11))
        np.testing.assert_array_equal(a.state, b.state)
        a.set_state(before)
        np.testing.assert_array_equal(a.uniform(11), out)
        current = a.state
        for value in (np.zeros(6, dtype=np.int64), [1], [-1]*6):
            with self.assertRaises(ValueError): a.set_state(value)
            np.testing.assert_array_equal(a.state, current)
        with self.assertRaises(ValueError): a.uniform(-1)
        np.testing.assert_array_equal(a.state, current)
        def inspect(x):
            np.testing.assert_array_equal(a.state, current)
            return one(x)
        self.resampling.bootstrap(([1., 2., 3.],), inspect, state=a,
                                  n_resamples=7, method='percentile')

    def test_pairing_association_and_independent_unequal_lengths(self):
        x, y = np.array([1., 3., 2.]), np.array([2., 4., 1.])
        def association(a, b): return np.sum(a*b)
        for kind, data, statistic in (('pairings', (x, y), association),
                                      ('independent', (x, y[:2]), two)):
            actual = self.resampling.permutation_test(data, statistic, state=self.stream(),
                n_resamples=100, permutation_type=kind)
            reference = stats.permutation_test(data, statistic, n_resamples=np.inf,
                                               permutation_type=kind, vectorized=False)
            n = int(actual.outputs['count'])
            self.assertEqual(n, len(reference.null_distribution))
            np.testing.assert_array_equal(np.sort(actual.outputs['null_distribution'][:n]),
                                          np.sort(reference.null_distribution))
            np.testing.assert_allclose(actual.outputs['pvalue'], reference.pvalue, atol=1e-15)

    def test_builtin_replay_state_and_direct_native_c_agreement(self):
        x, y = np.array([1., 3., 2., 6.]), np.array([2., 4., 3., 7.])
        for data in ((x,), (x, y)):
            function = np.mean if len(data) == 1 else lambda a, b: np.mean(a)-np.mean(b)
            a, b = self.stream(), self.stream()
            actual = self.resampling.bootstrap(data, function, state=a, n_resamples=11, method='percentile')
            reference = self.resampling.bootstrap(data, 'mean', state=b, n_resamples=11, method='percentile')
            for key in actual.outputs:
                if actual.outputs[key].dtype.kind in 'iu':
                    np.testing.assert_array_equal(actual.outputs[key], reference.outputs[key])
                else:
                    # Native online means and NumPy sums can differ at an exact-zero contrast.
                    np.testing.assert_allclose(actual.outputs[key], reference.outputs[key], rtol=3e-15,
                                               atol=2e-15, equal_nan=True)
            np.testing.assert_array_equal(a.state, b.state)
        build = __import__('json').loads((self.folder/'build.json').read_text())
        objects = [self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        exe = self.folder/'resampling_callbacks_native.exe'
        base.run([self.compiler, *self.flags, *objects,
                  base.ROOT/'test/test_resampling_callbacks_c_api.f90', '-o', exe], cwd=self.folder)
        self.assertIn('PASS', base.run([exe], cwd=self.folder))

    def test_c_cpp_callbacks_context_and_headers(self):
        build = __import__('json').loads((self.folder/'build.json').read_text())
        objects = [self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            obj = self.folder/(compiler+'_resampling_callbacks.o')
            base.run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                      '-I', base.ROOT/'include', '-c', base.ROOT/'bindings/cabi_config/tests/fixtures/resampling_callbacks_client.c',
                      '-o', obj], cwd=self.folder)
            exe = self.folder/(compiler+'_resampling_callbacks.exe')
            base.run([self.compiler, obj, *objects, '-o', exe], cwd=self.folder)
            base.run([exe], cwd=self.folder)


del _Fixture
