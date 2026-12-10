# SPDX-License-Identifier: MIT
"""Standardization slice interfaces and previous descriptive regressions."""
import warnings

import numpy as np
from scipy import stats

import test_weighted_means_c_api as previous
import test_descriptive_c_api as base


class StandardizeTests(previous.WeightedMeanTests):
    def gstd_reference(self, x, axis, ddof=1, policy='propagate', keepdims=False):
        from scifort.reductions import _axes
        axes = tuple(sorted(_axes(axis, np.ndim(x))))
        retained = tuple(i for i in range(np.ndim(x)) if i not in axes)
        import math
        shape = tuple(np.shape(x)[i] for i in retained)
        rows = math.prod(np.shape(x)[i] for i in axes)
        columns = math.prod(shape)
        packed = np.transpose(x, axes+retained).reshape((rows,columns),order='F')
        def reference(column):
            if policy == 'omit':
                column = column[~np.isnan(column)]
            if len(column) <= ddof:
                return np.nan
            return stats.gstd(column, ddof=ddof)
        values = np.array([reference(packed[:,i]) for i in range(columns)])
        target = tuple(1 if i in axes else n for i,n in enumerate(np.shape(x))) if keepdims else shape
        return values.reshape(target,order='F')

    def check_scores(self, x, axis, ddof=0, policy='propagate', compare=None):
        for method in (('zscore', 'gzscore') if compare is None else ('zmap',)):
            with warnings.catch_warnings(), np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                if method == 'zmap':
                    expected = stats.zmap(x, compare, axis=axis, ddof=ddof, nan_policy=policy)
                    result = self.api.zmap(x, compare, axis=axis, ddof=ddof, nan_policy=policy)
                else:
                    if axis == ():
                        expected = np.array([getattr(stats, method)([v], ddof=ddof,
                                             nan_policy=policy)[0] for v in np.asarray(x).flat]).reshape(np.shape(x))
                    else:
                        expected = getattr(stats, method)(x, axis=axis, ddof=ddof, nan_policy=policy)
                    result = getattr(self.api, method)(x, axis=axis, ddof=ddof, nan_policy=policy)
            self.assertEqual(result.status, 0)
            np.testing.assert_allclose(result.outputs['value'], expected, rtol=9e-13, atol=3e-14,
                                       err_msg=str((method, np.shape(x), axis, ddof, policy)))

    def test_standardize_ranks_axes_layouts(self):
        for rank in range(1, 16):
            shape = (6,) if rank == 1 else (2,)+(1,)*(rank-2)+(3,)
            x = (np.arange(6.)+1).reshape(shape)
            for axis in (None, 0, -1, tuple(range(rank)), ()):
                self.check_scores(x, axis)
            self.check_scores(x, None, compare=x+1.)
            for view in (np.asfortranarray(x), x[(slice(None,None,-1),)*rank], x.astype('>f8')):
                self.check_scores(view, None, ddof=1)
            for axis in (None, 0, -1, tuple(range(rank)), ()):
                for keep in (False, True):
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        expected = self.gstd_reference(x, axis, keepdims=keep)
                    actual = self.api.gstd(x, axis=axis, keepdims=keep)
                    np.testing.assert_allclose(actual.outputs['value'], expected, rtol=8e-13)

    def test_zmap_independent_lengths_and_broadcast(self):
        x = np.arange(6.).reshape(3,2)+.5
        compare = np.arange(10.).reshape(5,2)
        for axis in (0, None):
            for ddof in (0,1,2):
                self.check_scores(x, axis, ddof, compare=compare)
        self.check_scores(x[:, :1], 0, compare=compare)
        self.check_scores(x, 0, compare=compare[:, :1])
        # Leading dimensions broadcast after rank padding, a facade extension.
        expected = stats.zmap(np.broadcast_to(x, (2,3,2)), compare[None,:,:], axis=1)
        actual = self.api.zmap(x, np.broadcast_to(compare, (2,5,2)), axis=1)
        np.testing.assert_allclose(actual.outputs['value'], expected, rtol=9e-13, atol=3e-14)
        # Tuple-axis reference: collapse reduced coordinates for each retained slice.
        x = np.arange(24.).reshape(2,3,4)+1
        compare = np.arange(60.).reshape(3,5,4)
        expected = np.column_stack([stats.zmap(x[:,:,i].ravel(), compare[:,:,i].ravel())
                                    for i in range(4)]).reshape(x.shape)
        actual = self.api.zmap(x, compare, axis=(0,1))
        np.testing.assert_allclose(actual.outputs['value'], expected, rtol=9e-13, atol=3e-14)

    def test_standardize_nan_policies_and_buffers(self):
        x = np.arange(12.).reshape(4,3)+1
        x[1,1] = np.nan
        compare = np.arange(15.).reshape(5,3)+1
        compare[0,2] = np.nan
        for policy in ('propagate', 'omit'):
            for axis in (0, None):
                self.check_scores(x, axis, policy=policy)
                self.check_scores(x, axis, policy=policy, compare=compare)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    expected = self.gstd_reference(x, axis, policy=policy)
                np.testing.assert_allclose(self.api.gstd(x, axis=axis, nan_policy=policy).outputs['value'],
                                           expected, rtol=9e-13)
        for method in ('zscore','gzscore','zmap','gstd'):
            args = (x, compare) if method == 'zmap' else (x,)
            shape = (3,) if method == 'gstd' else x.shape
            out = np.full(shape, 99., order='F')
            with self.assertRaises(ValueError):
                getattr(self.api, method)(*args, nan_policy='raise', out={'value':out})
            np.testing.assert_array_equal(out, 99.)
        x = np.arange(12.).reshape(4,3)+1
        out = np.empty(x.shape, order='F')
        result = self.api.zscore(x, out={'value':out})
        self.assertIs(result.outputs['value'], out)
        np.testing.assert_allclose(out, stats.zscore(x), atol=2e-14)
        with self.assertRaises(ValueError):
            self.api.zscore(x, out={'value':x})
        compare = np.asfortranarray(x)
        with self.assertRaises(ValueError):
            self.api.zmap(x, compare, out={'value':compare})

    def test_standardize_endpoints_validation_raw(self):
        for x in (np.empty((0,3)), np.empty((2,0)), np.ones((3,2)),
                  np.array([[1.,np.inf],[2.,3.],[3.,4.]])):
            self.check_scores(x, 0)
        for method in ('zscore','gzscore','gstd'):
            for ddof in (0,1,4):
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    expected = getattr(stats, method)([1.,2.,3.], ddof=ddof)
                actual = getattr(self.api, method)([1.,2.,3.], ddof=ddof)
                # Native insufficient-divisor gstd is NaN; SciPy may return infinity.
                if method == 'gstd' and ddof >= 3:
                    self.assertTrue(np.isnan(actual.outputs['value']))
                else:
                    np.testing.assert_allclose(actual.outputs['value'],expected,rtol=9e-13,atol=3e-14)
            with self.assertRaises(ValueError):
                getattr(self.api, method)([1.,2.,3.], ddof=-1)
        self.assertTrue(np.all(np.isfinite(self.api.zscore([-1e308,0.,1e308]).outputs['value'])))
        # Native geometric omission treats negative inputs as transformed NaNs.
        for method in ('gzscore','gstd'):
            actual = getattr(self.api, method)([-1.,1.,2.,4.],nan_policy='omit').outputs['value']
            if method == 'gzscore':
                self.assertTrue(np.isnan(actual[0]))
                np.testing.assert_allclose(actual[1:], stats.gzscore([1.,2.,4.]),atol=3e-14)
            else:
                np.testing.assert_allclose(actual,stats.gstd([1.,2.,4.]),rtol=9e-13)
        x = np.asfortranarray([[1.,2.],[3.,4.]])
        for method in ('zscore','gzscore','zmap','gstd'):
            out = np.full((2,) if method=='gstd' else (2,2),91.,order='F')
            kwargs = dict(compare=x.copy(order='F')) if method=='zmap' else {}
            for ddof, policy in ((-1,0),(0,7)):
                result = getattr(self.raw,method)(x,ddof=ddof,nan_policy=policy,out={'value':out},**kwargs)
                self.assertEqual(result.status,1)
                np.testing.assert_array_equal(out,91.)
        # Compare-NaN rejection also preserves every score output.
        compare = x.copy(order='F');compare[0,0]=np.nan
        out = np.full((2,2),92.,order='F')
        self.assertEqual(self.raw.zmap(x,compare=compare,ddof=0,nan_policy=2,out={'value':out}).status,2)
        np.testing.assert_array_equal(out,92.)
        # Independent empty score/reference lengths and native constant-reference behavior.
        self.check_scores(np.empty((0,2)), 0, compare=np.arange(6.).reshape(3,2))
        self.assertTrue(np.all(np.isnan(self.api.zmap(x,np.empty((0,2))).outputs['value'])))
        constant = self.api.zmap([0.,1.,2.],[1.,1.,1.]).outputs['value']
        self.assertTrue(np.isneginf(constant[0]) and np.isnan(constant[1]) and np.isposinf(constant[2]))
        for args in ((np.ones((2,3)),np.ones((4,2))),):
            with self.assertRaises(ValueError):
                self.api.zmap(*args,axis=0)
        for method in ('zscore','gzscore','gstd'):
            with self.assertRaises(TypeError):
                getattr(self.api,method)([1+2j,3+4j])
            with self.assertRaises(ValueError):
                getattr(self.api,method)(np.ones((1,)*16))

    def test_standardize_native_regression(self):
        source = (base.ROOT/'test/test_descriptive_standardize.f90').read_text()
        source = source.replace('use scifort_stats, only :',
                                'use scifort_descriptive_standardize_1_9\n'
                                '    use scifort_descriptive_standardize_10_15, only :')
        path = self.folder/'native-standardize-original.f90'
        path.write_text(source)
        exe = path.with_suffix('.exe')
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'src/descriptive_standardize_1_9.f90',
                  base.ROOT/'src/descriptive_standardize_10_15.f90',path,self.path,'-o',exe],cwd=self.folder)
        base.run([exe],env=self.environment)
