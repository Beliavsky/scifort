# SPDX-License-Identifier: MIT
"""Focused all-pairs, treatment-control and Poisson E-test integration."""
from dataclasses import replace
import math
import os
from pathlib import Path
import unittest
import warnings

import numpy as np
from scipy import stats

from test_contingency_c_api import ContingencyTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.multiple_comparisons import MultipleComparisons


class MultipleComparisonsTests(unittest.TestCase):
    roots = (*_Fixture.roots, 'src/c_api/generated/multiple_comparisons_generated.f90')
    setup_fixture = staticmethod(_Fixture.setup_fixture)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw_multiple = _generated.Multiple_comparisons_slices(cls.library)
        cls.multiple = MultipleComparisons(cls.raw_multiple)

    def test_alexandergovern_reference_unequal_groups(self):
        groups = ([1., 2., 4., 5.], [3., 4., 5., 8., 10.], [-1., 2., 3.])
        actual = self.multiple.alexandergovern(*groups)
        expected = stats.alexandergovern(*groups)
        self.assertEqual(actual.status, 0)
        for name in ('statistic', 'pvalue'):
            np.testing.assert_allclose(actual.outputs[name], getattr(expected, name), rtol=4e-13)
        self.assertEqual(actual.outputs['native_status'], 0)

    def test_tukey_kramer_and_games_howell_full_summaries(self):
        unequal = ([1.2, 2.1, 1.7, 2.4], [3.2, 2.8, 3.6, 3.1, 2.9, 3.7],
                   [2., 1.8, 2.6, 2.5, 2.3])
        for groups in (unequal, tuple(g[:4] for g in unequal)):
            for pooled in (True, False):
                actual = self.multiple.tukey_hsd(*groups, equal_var=pooled)
                sizes = np.array([len(g) for g in groups])
                means = np.array([np.mean(g) for g in groups])
                variances = np.array([np.var(g, ddof=1) for g in groups])
                difference = means[:, None]-means[None, :]
                if pooled:
                    dof = np.full((3, 3), sum(sizes)-3)
                    mse = np.dot(variances, sizes-1)/(sum(sizes)-3)
                    error = np.sqrt(mse*(1/sizes[:, None]+1/sizes[None, :])/2)
                    reference = stats.tukey_hsd(*groups)
                    np.testing.assert_allclose(actual.outputs['pvalue'], reference.pvalue, atol=8e-10)
                else:
                    terms = variances/sizes
                    error = np.sqrt((terms[:, None]+terms[None, :])/2)
                    dof = (terms[:, None]+terms[None, :])**2/(
                        terms[:, None]**2/(sizes[:, None]-1)+terms[None, :]**2/(sizes[None, :]-1))
                np.testing.assert_allclose(actual.outputs['statistic'], difference, atol=2e-15)
                np.testing.assert_allclose(actual.outputs['df'], dof, rtol=3e-15)
                np.testing.assert_allclose(actual.outputs['stand_err'], error, rtol=3e-15)
                expected = stats.studentized_range.sf(abs(difference)/error, 3, dof)
                np.testing.assert_allclose(actual.outputs['pvalue'], expected, atol=8e-10)
                np.testing.assert_allclose(actual.outputs['pvalue'], actual.outputs['pvalue'].T, atol=0)
                for level in (.8, .95):
                    ci = actual.confidence_interval(level)
                    allowance = stats.studentized_range.ppf(level, 3, dof)*error
                    np.testing.assert_allclose(ci.outputs['low'], difference-allowance, atol=1e-8)
                    np.testing.assert_allclose(ci.outputs['high'], difference+allowance, atol=1e-8)
                    self.assertEqual(ci.outputs['native_status'], 0)

    def test_dunnett_alternatives_summaries_intervals_and_replay(self):
        groups = ([3.8, 2.7, 4., 2.4], [2.8, 3.4, 3.7, 2.2, 2.])
        control = [2.9, 3., 2.5, 2.6, 3.2]
        for alternative in ('two-sided', 'less', 'greater'):
            actual = self.multiple.dunnett(*groups, control=control, alternative=alternative, maxpts=8000)
            repeat = self.multiple.dunnett(*groups, control=control, alternative=alternative, maxpts=8000)
            expected = stats.dunnett(*groups, control=control, alternative=alternative, rng=391)
            for name in actual.outputs:
                np.testing.assert_array_equal(actual.outputs[name], repeat.outputs[name])
            np.testing.assert_allclose(actual.outputs['statistic'], expected.statistic, atol=3e-14)
            np.testing.assert_allclose(actual.outputs['pvalue'], expected.pvalue, atol=8e-4)
            np.testing.assert_array_equal(actual.outputs['n_samples'], [4, 5])
            self.assertEqual(actual.outputs['n_control_used'], 5)
            self.assertEqual(actual.outputs['residual_df'], 11)
            np.testing.assert_allclose(actual.outputs['rho'], [[1., 1/math.sqrt(2.25*2)],
                                                              [1/math.sqrt(2.25*2), 1.]])
            np.testing.assert_allclose(actual.outputs['mean_samples'], [np.mean(g) for g in groups])
            self.assertEqual(actual.outputs['mean_control'], np.mean(control))
            ci = actual.confidence_interval(.95, maxpts=8000)
            reference = expected.confidence_interval(.95)
            np.testing.assert_allclose(ci.outputs['low'], reference.low, atol=.015)
            np.testing.assert_allclose(ci.outputs['high'], reference.high, atol=.015)
            self.assertEqual(ci.outputs['native_status'], 0)

    def test_poisson_means_grid_references_and_invalid_parameters(self):
        k1 = np.array([0, 5, 12])[:, None]
        k2 = np.array([3, 1, 8])[:, None]
        for alternative in ('two-sided', 'less', 'greater'):
            actual = self.multiple.poisson_means_test(k1, 40., k2, 25., diff=[0., .05],
                                                     alternative=alternative)
            for i, j in np.ndindex(3, 2):
                expected = stats.poisson_means_test(int(k1[i, 0]), 40., int(k2[i, 0]), 25.,
                                                     diff=[0., .05][j], alternative=alternative)
                np.testing.assert_allclose(actual.outputs['statistic'][i, j], expected.statistic, atol=3e-14)
                np.testing.assert_allclose(actual.outputs['pvalue'][i, j], expected.pvalue, atol=3e-10)
        for k, n, diff in ((-1, 1., 0.), (1, 0., 0.), (1, np.inf, 0.), (1, 1., np.nan)):
            result = self.multiple.poisson_means_test(k, n, 1, 2., diff)
            self.assertTrue(np.isnan(result.outputs['statistic']))
            self.assertTrue(np.isnan(result.outputs['pvalue']))
            self.assertEqual(result.outputs['native_status'], 1)
        result = self.multiple.poisson_means_test(0, 100., 0, 100., diff=1.)
        self.assertEqual(result.outputs['statistic'], 0.)
        self.assertEqual(result.outputs['pvalue'], 1.)

    def test_dunnett_retained_batch_summary_layout(self):
        x = np.array([1., 2., 4., 5.])[:, None]
        y = np.array([[3., 4., 6.], [4., 6., 5.], [8., 7., 8.]])
        control = np.array([2., 3., 5., 4., 6.])[:, None]
        batch = self.multiple.dunnett(x, y, control=control, maxpts=100)
        intervals = batch.confidence_interval(maxpts=100)
        self.assertEqual(batch.outputs['statistic'].shape, (2, 3))
        self.assertEqual(batch.outputs['rho'].shape, (2, 2, 3))
        for j in range(3):
            scalar = self.multiple.dunnett(x[:, 0], y[:, j], control=control[:, 0], maxpts=100)
            limits = scalar.confidence_interval(maxpts=100)
            for name in scalar.outputs:
                np.testing.assert_array_equal(batch.outputs[name][..., j], scalar.outputs[name])
            for name in limits.outputs:
                np.testing.assert_array_equal(intervals.outputs[name][..., j], limits.outputs[name])

    def test_group_axes_broadcast_keepdims_and_ranks(self):
        for rank in range(1, 16):
            shape = (4,) if rank == 1 else (4,)+(1,)*(rank-2)+(2,)
            x = np.arange(np.prod(shape), dtype=float).reshape(shape)+1
            y = 1.4*x+2
            for axis in (0, -1, None, (), tuple(range(0, rank, 2))):
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    actual = self.multiple.alexandergovern(x, y, axis=axis, keepdims=True)
                    if axis == ():
                        # Empty-axis reduction is a SciFort extension: singleton samples.
                        self.assertEqual(actual.outputs['statistic'].shape, x.shape)
                        self.assertTrue(np.all(np.isnan(actual.outputs['statistic'])))
                        continue
                    expected = stats.alexandergovern(x, y, axis=axis, keepdims=True)
                np.testing.assert_allclose(actual.outputs['statistic'], expected.statistic,
                                           rtol=8e-13, equal_nan=True)
                np.testing.assert_allclose(actual.outputs['pvalue'], expected.pvalue,
                                           atol=3e-14, equal_nan=True)
        # Matrix/vector axes precede the retained broadcast coordinates.
        x = np.array([1., 2., 4., 5.])[:, None]
        y = np.array([[3., 4.], [4., 6.], [8., 7.]])
        tr = self.multiple.tukey_hsd(x, y, axis=0, keepdims=True)
        self.assertEqual(tr.outputs['statistic'].shape, (2, 2, 1, 2))
        self.assertEqual(tr.confidence_interval().outputs['low'].shape, (2, 2, 1, 2))
        for j in range(2):
            scalar = self.multiple.tukey_hsd(x[:, 0], y[:, j])
            for name in ('statistic', 'pvalue', 'df', 'stand_err'):
                np.testing.assert_array_equal(tr.outputs[name][:, :, 0, j], scalar.outputs[name])
        dr = self.multiple.dunnett(x, control=y, axis=0, keepdims=True, maxpts=100)
        self.assertEqual(dr.outputs['rho'].shape, (1, 1, 1, 2))
        self.assertEqual(dr.confidence_interval(maxpts=100).outputs['low'].shape, (1, 1, 2))
        # Rank-zero through rank-fifteen parameter grids use the same C batch.
        for rank in range(16):
            shape = (1,)*rank
            r = self.multiple.poisson_means_test(np.zeros(shape, dtype=np.intc), 2., 0, 1.)
            self.assertEqual(r.outputs['pvalue'].shape, shape)
            np.testing.assert_array_equal(r.outputs['pvalue'], 1.)

    def test_missing_values_degenerate_groups_and_empty_batches(self):
        x = [1., np.nan, 2., 4.]
        y = [3., 4., 7.]
        for method in ('alexandergovern', 'tukey_hsd', 'dunnett'):
            options = dict(control=y, maxpts=100) if method == 'dunnett' else {}
            samples = (x,) if method == 'dunnett' else (x, y)
            operation = getattr(self.multiple, method)
            actual = operation(*samples, **options)
            self.assertTrue(np.all(np.isnan(actual.outputs['statistic'])))
            clean = ([1., 2., 4.],) if method == 'dunnett' else ([1., 2., 4.], y)
            omitted = operation(*samples, nan_policy='omit', **options)
            reference = operation(*clean, **options)
            for name in reference.outputs:
                np.testing.assert_array_equal(omitted.outputs[name], reference.outputs[name])
            with self.assertRaises(ValueError):
                operation(*samples, nan_policy='raise', **options)
        d = self.multiple.dunnett(y, control=x, nan_policy='omit', maxpts=100)
        self.assertEqual(d.outputs['n_control_used'], 3)
        for samples in (([], y), ([1.], y), ([np.inf, 1.], y), ([1., 1.], [2., 2.])):
            r = self.multiple.alexandergovern(*samples)
            self.assertTrue(np.isnan(r.outputs['statistic']))
        r = self.multiple.tukey_hsd([1., 1.], [2., 2.])
        np.testing.assert_array_equal(np.diag(r.outputs['pvalue']), 1.)
        self.assertTrue(np.isnan(r.outputs['pvalue'][0, 1]))
        for method in ('alexandergovern', 'tukey_hsd', 'dunnett'):
            a = np.empty((3, 0))
            kw = dict(control=a) if method == 'dunnett' else {}
            samples = (a,) if method == 'dunnett' else (a, a)
            r = getattr(self.multiple, method)(*samples, **kw)
            self.assertEqual(r.status, 0)
            for value in r.outputs.values():
                self.assertEqual(value.shape[-1], 0)
            if method != 'alexandergovern':
                self.assertEqual(r.confidence_interval().status, 0)

    def test_out_buffers_aliases_options_and_saved_summary_validation(self):
        groups = ([1., 2., 4., 5.], [3., 4., 8.])
        result = self.multiple.tukey_hsd(*groups)
        buffers = {k: np.full_like(v, -771, order='F') for k, v in result.outputs.items()}
        written = self.multiple.tukey_hsd(*groups, out=buffers)
        for k in buffers:
            self.assertIs(written.outputs[k], buffers[k])
            np.testing.assert_array_equal(buffers[k], result.outputs[k])
        ci = written.confidence_interval()
        out = {k: np.full_like(v, -773, order='F') for k, v in ci.outputs.items()}
        interval = written.confidence_interval(out=out)
        for k in out:
            self.assertIs(interval.outputs[k], out[k])
        for level in (0., 1., np.nan, np.inf, -.1):
            with self.assertRaises(ValueError):
                written.confidence_interval(level, out=out)
        for k in out:
            np.testing.assert_array_equal(out[k], interval.outputs[k])
        alias = dict(buffers, pvalue=buffers['statistic'])
        with self.assertRaises(ValueError):
            self.multiple.tukey_hsd(*groups, out=alias)
        alias = dict(out, low=written.outputs['statistic'])
        with self.assertRaises(ValueError):
            written.confidence_interval(out=alias)
        broken = replace(result, outputs={**result.outputs, 'df': np.ones((1, 1))})
        with self.assertRaises(ValueError):
            broken.confidence_interval()
        broken = replace(result, status=1)
        with self.assertRaises(ValueError):
            broken.confidence_interval()
        for fn in (lambda: self.multiple.alexandergovern([1., 2.]),
                   lambda: self.multiple.tukey_hsd(*groups, equal_var=3),
                   lambda: self.multiple.dunnett(*groups, control=[1., 2.], maxpts=0),
                   lambda: self.multiple.poisson_means_test(2**31-1, 1., 0, 1.),
                   lambda: self.multiple.poisson_means_test(.5, 1., 0, 1.)):
            with self.assertRaises((ValueError, TypeError)):
                fn()

    def test_native_original_assertions(self):
        source = self.folder/'multiple-original.f90'
        text = (base.ROOT/'test/test_multiple_comparisons.f90').read_text()
        start = text.index('    use scifort_stats, only :')
        stop = text.index('    implicit none', start)
        text = text[:start]+('    use scifort_multiple_comparisons\n'
                            '    use scifort_hypothesis_extended, only : sample_group, make_sample_group\n')+text[stop:]
        source.write_text(text)
        exe = self.folder/'multiple-original.exe'
        base.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                  base.ROOT/'test/multiple_comparisons_reference.f90', source, self.path, '-o', exe],
                 cwd=self.folder)
        self.assertIn('passed', base.run([exe], env=self.environment).lower())

    def test_native_and_c_cpp_clients(self):
        exe = self.folder/'multiple-native.exe'
        base.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                  base.ROOT/'test/test_multiple_comparisons_c_api.f90', self.path, '-o', exe], cwd=self.folder)
        self.assertIn('PASS', base.run([exe], env=self.environment))
        for name, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if os.name == 'nt' else ''))
            exe = self.folder/(name.replace('+', 'p')+'-multiple.exe')
            base.run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', base.ROOT/'include',
                      base.ROOT/'bindings/python/tests/fixtures/multiple_comparisons_client.c',
                      self.path, '-o', exe], cwd=self.folder)
            self.assertIn('PASS', base.run([exe], env=self.environment))

    def test_raw_statuses_staging_and_capacity_guards(self):
        raw = self.raw_multiple
        values = np.asfortranarray(np.array([1., 2., 4., 5., 3., 4., 8.])[:, None])
        lengths = np.array([4, 3], dtype=np.intc)
        good = raw.tukey_hsd(values=values, lengths=lengths, equal_var=1, nan_policy=0)
        ci_input = {k: good.outputs[k] for k in ('statistic', 'df', 'stand_err')}
        d = raw.dunnett(values=values, lengths=lengths, control=np.array([[2.], [3.], [5.]]),
                        alternative_code=0, maxpts=100, nan_policy=0)
        d_input = {k: d.outputs[k] for k in ('statistic', 'rho', 'mean_samples', 'n_samples',
                   'residual_df', 'n_control_used', 'pooled_std', 'mean_control')}
        cases = (
            ('alexandergovern', dict(values=values, lengths=lengths, nan_policy=0), {'nan_policy': 9}),
            ('tukey_hsd', dict(values=values, lengths=lengths, equal_var=1, nan_policy=0), {'equal_var': 9}),
            ('tukey_hsd_confidence_interval', dict(**ci_input, confidence_level=.95), {'confidence_level': np.nan}),
            ('dunnett', dict(values=values, lengths=lengths, control=np.array([[1.], [2.]]),
                            alternative_code=0, maxpts=100, nan_policy=0), {'maxpts': 0}),
            ('dunnett_confidence_interval', dict(**d_input, alternative_code=0, maxpts=100,
                                                 confidence_level=.95), {'alternative_code': 9}),
            ('poisson_means_test', dict(k1=np.array([2], dtype=np.intc), k2=np.array([1], dtype=np.intc),
                                        n1=np.array([3.]), n2=np.array([2.]), diff=np.array([0.]),
                                        alternative_code=0), {'alternative_code': 9}),
        )
        for name, arguments, bad in cases:
            operation = getattr(raw, name)
            r = operation(**arguments)
            self.assertEqual(r.status, 0, name)
            buffers = {k: np.full_like(v, -881, order='F') for k, v in r.outputs.items()}
            invalid = operation(**{**arguments, **bad}, out=buffers)
            self.assertEqual(invalid.status, 1, name)
            for k in buffers:
                np.testing.assert_array_equal(buffers[k], -881)
        invalid = raw.alexandergovern(values=values, lengths=np.array([4, -3], dtype=np.intc), nan_policy=0)
        self.assertEqual(invalid.status, 1)
        # Alexander-Govern has no pairwise matrix and does not need that bound.
        large_groups = raw.alexandergovern(values=np.empty((0, 0)),
            lengths=np.zeros(46341, dtype=np.intc), nan_policy=0)
        self.assertEqual(large_groups.status, 0)
        invalid = raw.poisson_means_test(k1=np.array([2**31-1], dtype=np.intc),
                                        k2=np.array([0], dtype=np.intc), n1=np.array([1.]),
                                        n2=np.array([2.]), diff=np.array([0.]), alternative_code=0)
        self.assertEqual(invalid.status, 1)
        nan_values = values.copy(); nan_values[0, 0] = np.nan
        # Sum fits C int, but the native upper truncation quantile does not.
        invalid = raw.poisson_means_test(k1=np.array([2**31-2], dtype=np.intc),
                                        k2=np.array([0], dtype=np.intc), n1=np.array([1e9]),
                                        n2=np.array([1.]), diff=np.array([0.]), alternative_code=0)
        self.assertEqual(invalid.status, 1)
        invalid = raw.alexandergovern(values=nan_values, lengths=lengths, nan_policy=2)
        self.assertEqual(invalid.status, 2)
        invalid = raw.dunnett(values=values, lengths=lengths, control=np.array([[1.], [np.nan]]),
                              alternative_code=0, maxpts=100, nan_policy=2)
        self.assertEqual(invalid.status, 2)
        # Zero batches exercise the matrix arithmetic guard without large allocation.
        shape = (46341, 46341, 0)
        invalid = raw.tukey_hsd_confidence_interval(statistic=np.empty(shape), df=np.empty(shape),
                                                   stand_err=np.empty(shape), confidence_level=.95)
        self.assertEqual(invalid.status, 1)
        invalid = raw.dunnett_confidence_interval(**{**d_input, 'n_samples': np.zeros((2, 1), dtype=np.intc)},
                                                  alternative_code=0, maxpts=100, confidence_level=.95)
        self.assertEqual(invalid.status, 0)
        self.assertTrue(np.all(np.isnan(invalid.outputs['low'])))
        self.assertEqual(invalid.outputs['native_status'], 1)


del _Fixture
if __name__ == '__main__':
    unittest.main()
