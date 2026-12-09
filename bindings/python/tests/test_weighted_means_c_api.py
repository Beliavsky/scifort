# SPDX-License-Identifier: MIT
"""Mean-family slices, optional-array regression and existing descriptive ABI."""
import warnings

import numpy as np
from scipy import stats

import test_descriptive_c_api as base


class WeightedMeanTests(base.DescriptiveTests):
    def compare_means(self, x, weights, axis, policy='propagate', keepdims=False, p=2.):
        for name in ('gmean', 'hmean', 'pmean'):
            kwargs = dict(weights=weights, axis=axis, nan_policy=policy, keepdims=keepdims)
            power = dict(p=p) if name == 'pmean' else {}
            with warnings.catch_warnings(), np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                if axis == ():
                    # Empty-axis reduction is a SciFort extension. Reference
                    # each singleton with SciPy's vector operation.
                    data = np.asarray(x)
                    data, w = np.broadcast_arrays(data, 1. if weights is None else weights)
                    expected = np.array([getattr(stats, name)([v], weights=None if weights is None else [b],
                                                              nan_policy=policy, **power)
                                         for v, b in zip(data.flat, w.flat)]).reshape(data.shape)
                else:
                    expected = getattr(stats, name)(x, **kwargs, **power)
                actual = getattr(self.api, name)(x, **kwargs, **power)
            self.assertEqual(actual.status, 0)
            np.testing.assert_allclose(actual.outputs['value'], expected, rtol=6e-13, atol=2e-14,
                                       err_msg=str((name, np.shape(x), axis, policy, p)))

    def test_means_all_ranks_broadcast_axes_and_layouts(self):
        for rank in range(1, 16):
            shape = (6,) if rank == 1 else (2,)+(1,)*(rank-2)+(3,)
            x = (np.arange(6.)+.25).reshape(shape)
            w = (np.arange(6.)+1.).reshape(shape)
            for axis in (None, 0, -1, tuple(range(0, rank, 2)), ()):
                for weights in (None, w, 2.):
                    for keep in (False, True):
                        self.compare_means(x, weights, axis, keepdims=keep)
            for view in (np.asfortranarray(x), x[(slice(None, None, -1),)*rank], x.astype('>f8')):
                self.compare_means(view, w, None)
        # Joint broadcasting expands the data before axes are interpreted.
        self.compare_means([[1., 2., 4.]], np.array([[1.], [2.]]), 0)
        self.compare_means([1., 2., 4.], np.ones((2, 1, 3)), (0, 2), keepdims=True)

    def test_mean_powers_nan_pairs_and_rejection(self):
        x = np.array([[1., 2., 4.], [3., 5., 8.], [7., 9., 13.]])
        weights = np.array([[1., 2., 3.], [2., 1., 4.], [4., 5., 2.]])
        for p in (-3., -1., 0., .5, 1., 2., 8.):
            self.compare_means(x, weights, 0, p=p)
            self.compare_means(x, weights, (0, 1), p=p)
        x[1, 1] = np.nan
        weights[0, 2] = np.nan
        for policy in ('propagate', 'omit'):
            for axis in (None, 0, 1, (0, 1), ()):
                self.compare_means(x, weights, axis, policy=policy)
        for method in ('gmean', 'hmean', 'pmean'):
            opts = dict(p=2.) if method == 'pmean' else {}
            for data, w in ((x, np.ones_like(weights)), (np.ones_like(x), weights)):
                out = np.full(3, 91.)
                with self.assertRaises(ValueError):
                    getattr(self.api, method)(data, weights=w, nan_policy='raise', out={'value': out}, **opts)
                np.testing.assert_array_equal(out, 91.)

    def test_mean_endpoints_empty_and_identities(self):
        for x in (np.empty((0, 3)), np.empty((2, 0, 3)), np.ones((3, 2)), np.full((2, 3), np.nan)):
            for axis in (None, 0, -1):
                for policy in ('propagate', 'omit'):
                    self.compare_means(x, None, axis, policy=policy)
        x = np.array([1.e-200, 1., 1.e200])
        self.assertAlmostEqual(float(self.api.gmean(x).outputs['value']), 1., places=13)
        self.assertEqual(float(self.api.hmean([0., 1., 4.]).outputs['value']), 0.)
        for method in ('gmean', 'hmean', 'pmean'):
            opts = dict(p=2.) if method == 'pmean' else {}
            self.assertTrue(np.isnan(getattr(self.api, method)([-1., 2.], **opts).outputs['value']))
            self.assertTrue(np.isnan(getattr(self.api, method)([1., 2.], weights=[0., 0.], **opts).outputs['value']))
        for p, method in ((0., 'gmean'), (-1., 'hmean')):
            actual = self.api.pmean([1., 3., 7.], p, weights=[1., 2., 3.]).outputs['value']
            expected = getattr(self.api, method)([1., 3., 7.], weights=[1., 2., 3.]).outputs['value']
            np.testing.assert_allclose(actual, expected, rtol=8e-15)

    def test_mean_buffers_aliases_and_validation(self):
        x = np.arange(1., 13.).reshape(4, 3)
        w = np.ones_like(x)
        for method in ('gmean', 'hmean', 'pmean'):
            opts = dict(p=2.) if method == 'pmean' else {}
            out = np.empty((1, 3), order='F')
            actual = getattr(self.api, method)(x, weights=w, keepdims=True, out={'value': out}, **opts)
            self.assertIs(actual.outputs['value'], out)
            with self.assertRaises(ValueError):
                getattr(self.api, method)(x, weights=w, axis=(), out={'value': w}, **opts)
            for bad in ([1j], ['x']):
                with self.assertRaises(TypeError):
                    getattr(self.api, method)(x, weights=bad, **opts)
            with self.assertRaises(ValueError):
                getattr(self.api, method)(x, weights=np.ones((1,)*15+(3,)), **opts)
        with self.assertRaises(TypeError):
            self.api.pmean(x, [2.])

    def test_raw_mean_status_and_ignored_weights(self):
        x = np.arange(1., 7.).reshape(3, 2)
        weights = np.full_like(x, np.nan)
        for method in ('gmean', 'hmean', 'pmean'):
            opts = dict(p=2.) if method == 'pmean' else {}
            out = np.full(2, 91.)
            result = getattr(self.raw, method)(x, weights, 1, nan_policy=2, out={'value': out}, **opts)
            self.assertEqual(result.status, 2)
            np.testing.assert_array_equal(out, 91.)
            result = getattr(self.raw, method)(x, weights, 2, nan_policy=0, out={'value': out}, **opts)
            self.assertEqual(result.status, 1)
            np.testing.assert_array_equal(out, 91.)
            result = getattr(self.raw, method)(x, weights, 0, nan_policy=2, **opts)
            self.assertEqual(result.status, 0)
            np.testing.assert_allclose(result.outputs['value'], getattr(stats, method)(x, axis=0, **opts), rtol=5e-14)

    def test_native_optional_weights_regression(self):
        exe = self.folder/'native-optional-means.exe'
        base.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                  base.ROOT/'test/test_descriptive_mean_optional_weights.f90', self.path, '-o', exe], cwd=self.folder)
        self.assertIn('PASS', base.run([exe], env=self.environment))

    def test_existing_native_matrix_keepdims(self):
        source = (base.ROOT/'test/test_descriptive_axis_keepdims.f90').read_text()
        source = source.replace('use scifort_stats,', 'use scifort_descriptive_lowrank,')
        source = source.replace('only : dp,', 'only :')
        source = source.replace('    implicit none', '    use scifort_kinds, only : dp\n    implicit none', 1)
        path = self.folder/'native-axis-keepdims.f90'
        path.write_text(source)
        exe = path.with_suffix('.exe')
        base.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                  path, self.path, '-o', exe], cwd=self.folder)
        base.run([exe], env=self.environment)
