# SPDX-License-Identifier: MIT
"""Normality adapters plus the earlier hypothesis integration regressions."""
from pathlib import Path
import re
import unittest
import warnings

import numpy as np
from scipy import stats
from test_hypothesis_groups_c_api import GroupTests as _GroupTests
import test_hypothesis_c_api as base


class NormalityTests(_GroupTests):
    normality = ('skewtest','kurtosistest','normaltest','jarque_bera','shapiro')

    def test_normality_axes_and_ranks(self):
        rng = np.random.default_rng(3207)
        for rank in range(1,16):
            shape = (24,) if rank==1 else (24,)+(1,)*(rank-2)+(8,)
            x = rng.normal(size=shape)
            for axis in (None,0,-1,tuple(range(0,rank,2)),()):
                axes = tuple(range(rank)) if axis is None else ((axis % rank,) if isinstance(axis,int) else axis)
                retained = tuple(i for i in range(rank) if i not in axes)
                result_shape = tuple(shape[i] for i in retained)
                for method in self.normality:
                    r = getattr(self.api,method)(x,axis=axis,keepdims=True)
                    self.assertEqual(r.status,0)
                    self.assertEqual(r.outputs['pvalue'].shape,tuple(1 if i in axes else shape[i] for i in range(rank)))
                    expected = {key:np.empty(result_shape) for key in ('statistic','pvalue')}
                    for coord in np.ndindex(result_shape):
                        index = [slice(None)]*rank
                        for i,j in zip(retained,coord):index[i] = j
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore')
                            ref = getattr(stats,method)(x[tuple(index)].ravel())
                        for key in expected:expected[key][coord] = getattr(ref,key)
                    for key in expected:
                        np.testing.assert_allclose(r.outputs[key].reshape(result_shape),expected[key],
                            rtol=3e-10,atol=2e-12,equal_nan=True,err_msg=f'{method}, rank={rank}, axis={axis}, {key}')

    def test_normality_alternatives_and_omission(self):
        rng = np.random.default_rng(430)
        x = rng.gamma(3,size=(30,2));x[3,0] = np.nan;x[8,1] = np.nan
        for method in self.normality:
            for alternative in (('two-sided','less','greater') if method in ('skewtest','kurtosistest') else (None,)):
                kw = {} if alternative is None else dict(alternative=alternative)
                r = getattr(self.api,method)(x,axis=0,nan_policy='omit',**kw)
                for col in range(2):
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        ref = getattr(stats,method)(x[~np.isnan(x[:,col]),col],**kw)
                    for key in ('statistic','pvalue'):
                        np.testing.assert_allclose(r.outputs[key][col],getattr(ref,key),rtol=3e-11,atol=1e-13)
                propagated = getattr(self.api,method)(x,axis=0)
                self.assertTrue(np.all(np.isnan(propagated.outputs['pvalue'])))

    def test_anderson_families_tables_fits_and_interpolation(self):
        rng = np.random.default_rng(88)
        x = rng.exponential(2,size=(32,2,3))+.3
        for family in ('norm','expon','logistic','gumbel_l','gumbel_r'):
            r = self.api.anderson(x,dist=family,axis=0,keepdims=True)
            self.assertEqual(r.status,0)
            levels = 6 if family=='logistic' else 5
            self.assertEqual(r.outputs['critical_values'].shape,(1,2,3,levels))
            self.assertEqual(r.outputs['fit_params'].shape,(1,2,3,2))
            self.assertTrue(np.all(np.isnan(r.outputs['pvalue'])))
            self.assertTrue(np.all(r.outputs['native_status']==0))
            interpolated = self.api.anderson(x,dist=family,axis=0,interpolate_pvalue=True)
            for coord in np.ndindex(2,3):
                ref = stats.anderson(x[(slice(None),)+coord],dist=family)
                parameters = np.array(ref.fit_result.params)
                statistic = ref.statistic
                if family=='logistic' and parameters[1]<0:
                    # SciPy 1.15.3 can solve its unconstrained logistic fit at
                    # a negative scale. Verify AD independently at the valid
                    # positive-scale fit instead of adopting that invalid law.
                    parameters[1] = abs(parameters[1])
                    sample = np.sort(x[(slice(None),)+coord])
                    weights = (2*np.arange(1,len(sample)+1)-1)/len(sample)
                    statistic = -len(sample)-np.sum(weights*(stats.logistic.logcdf(sample,*parameters)+
                                                              stats.logistic.logsf(sample[::-1],*parameters)))
                np.testing.assert_allclose(r.outputs['statistic'][(0,)+coord],statistic,
                                          rtol=3e-7,atol=2e-8,err_msg=family)
                # Normal/exponential tables intentionally retain the native
                # SciPy-1.17 reference values, which differ from SciPy 1.15.3.
                if family not in ('norm','expon'):
                    np.testing.assert_array_equal(r.outputs['critical_values'][(0,)+coord],ref.critical_values)
                np.testing.assert_array_equal(r.outputs['significance_level'][(0,)+coord],ref.significance_level)
                np.testing.assert_allclose(r.outputs['fit_params'][(0,)+coord],parameters,
                                          rtol=3e-7,atol=2e-8,err_msg=family)
                p = np.interp(interpolated.outputs['statistic'][coord],
                              r.outputs['critical_values'][(0,)+coord],r.outputs['significance_level'][(0,)+coord]/100)
                np.testing.assert_allclose(interpolated.outputs['pvalue'][coord],p,rtol=3e-14)
        for alias in ('gumbel','extreme1',' GUMBEL_L '):
            a = self.api.anderson(x,dist=alias);b = self.api.anderson(x,dist='gumbel_l')
            np.testing.assert_array_equal(a.outputs['statistic'],b.outputs['statistic'])
        x[1,0,0] = np.nan
        omitted = self.api.anderson(x,nan_policy='omit')
        ref = stats.anderson(x[~np.isnan(x[:,0,0]),0,0])
        np.testing.assert_allclose(omitted.outputs['statistic'][0,0],ref.statistic,rtol=1e-12)
        for rank in range(1,16):
            a = np.linspace(.1,3,24).reshape((24,)+(1,)*(rank-1))
            for axis in (None,0,tuple(range(rank))):
                r = self.api.anderson(a,axis=axis)
                np.testing.assert_allclose(r.outputs['statistic'],stats.anderson(a.ravel()).statistic,rtol=2e-13)

    def test_anderson_saved_reference_tables(self):
        # Existing committed references were generated with SciPy 1.17.0.
        text = (base.ROOT/'test/goodness_of_fit_reference.f90').read_text()
        x = np.array([.2,.4,.6,.9,1.1,1.3,1.8,2.,2.5,3.1])
        for family in ('norm','expon','logistic','gumbel_l','gumbel_r'):
            result = self.api.anderson(x+.1 if family=='expon' else x,dist=family)
            for field, suffix in (('critical_values','critical'),('significance_level','sig'),('fit_params','fit')):
                match = re.search(rf':: and_{family}_{suffix}\(\d+\) = \[ &(.*?)\]',text,re.S)
                self.assertIsNotNone(match)
                values = np.array([float(v) for v in re.findall(r'([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)_dp',match.group(1))])
                np.testing.assert_allclose(result.outputs[field],values,
                                          rtol=3e-8 if field=='fit_params' else 0,atol=1e-9 if field=='fit_params' else 0)

    def test_normality_native_statuses_and_empty(self):
        for method in (*self.normality,'anderson'):
            for x in (np.empty(0),np.array([np.nan]),np.array([0.,1.,np.inf])):
                r = getattr(self.api,method)(x)
                self.assertEqual(r.status,0)
                self.assertTrue(np.all(np.isnan(r.outputs['statistic'])))
                if method in ('shapiro','anderson'):
                    self.assertEqual(r.outputs['native_status'],1)
            r = getattr(self.api,method)(np.empty((8,0)),axis=0)
            self.assertEqual(r.status,0);self.assertEqual(r.outputs['statistic'].shape,(0,))
        constant = self.api.shapiro(np.ones(8))
        self.assertEqual(constant.outputs['native_status'],6)
        self.assertEqual(constant.outputs['statistic'],1)
        self.assertEqual(constant.outputs['pvalue'],1)
        large = np.random.default_rng(5).normal(size=5001)
        r = self.api.shapiro(large)
        self.assertEqual(r.status,0);self.assertEqual(r.outputs['native_status'],2)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore');ref = stats.shapiro(large)
        np.testing.assert_allclose(r.outputs['pvalue'],ref.pvalue,rtol=2e-9)
        for method in ('skewtest','kurtosistest','normaltest','jarque_bera','anderson'):
            r = getattr(self.api,method)(np.ones(12))
            self.assertTrue(np.isnan(r.outputs['statistic']))

    def test_normality_buffers_and_rejections(self):
        x = np.random.default_rng(199).normal(size=(24,2,3))
        for method in (*self.normality,'anderson'):
            template = getattr(self.api,method)(x,axis=0,keepdims=True)
            out = {key:np.full(value.shape,91,dtype=value.dtype,order='F') for key,value in template.outputs.items()}
            r = getattr(self.api,method)(x,axis=0,keepdims=True,out=out)
            for key in out:
                self.assertIs(r.outputs[key],out[key]);np.testing.assert_array_equal(out[key],template.outputs[key])
                out[key][...] = 91
            nan = x.copy();nan[-1,-1,-1] = np.nan
            with self.assertRaises(ValueError):getattr(self.api,method)(nan,axis=0,keepdims=True,nan_policy='raise',out=out)
            for value in out.values():np.testing.assert_array_equal(value,91)
            with self.assertRaises(ValueError):getattr(self.api,method)(x,axis=0,out={})
        fields = dict(statistic=x[0],pvalue=np.empty((2,3),order='F'))
        with self.assertRaises(ValueError):self.api.normaltest(x,out=fields)
        overlap = np.empty((2,3),order='F')
        with self.assertRaises(ValueError):self.api.normaltest(x,out=dict(statistic=overlap,pvalue=overlap))
        for method in (*self.normality,'anderson'):
            for kw in (dict(axis=(0,0)),dict(axis=3),dict(nan_policy='bad')):
                with self.assertRaises(ValueError):getattr(self.api,method)(x,**kw)
            with self.assertRaises(TypeError):getattr(self.api,method)(x,keepdims=1)
            with self.assertRaises(TypeError):getattr(self.api,method)(x.astype(complex))
        for kw in (dict(dist='bad'),dict(dist='weibull_min')):
            with self.assertRaises(ValueError):self.api.anderson(x,**kw)
        with self.assertRaises(TypeError):self.api.anderson(x,interpolate_pvalue=1)
        with self.assertRaises(ValueError):self.api.skewtest(x,alternative='bad')

    def test_normality_raw_guards_and_staging(self):
        x = np.arange(48.,dtype=float).reshape((24,2),order='F')
        for method in (*self.normality,'anderson'):
            opts = dict(nan_policy=0)
            if method in ('skewtest','kurtosistest'):opts['alternative_code'] = 0
            if method=='anderson':opts.update(dist_code=0,interpolate_pvalue=0)
            template = getattr(self.raw,method)(x,**opts)
            out = {key:np.full(v.shape,91,dtype=v.dtype,order='F') for key,v in template.outputs.items()}
            for key in opts:
                bad = dict(opts);bad[key] = 8
                self.assertEqual(getattr(self.raw,method)(x,out=out,**bad).status,1)
                for value in out.values():np.testing.assert_array_equal(value,91)
            nan = x.copy();nan[-1,-1] = np.nan
            self.assertEqual(getattr(self.raw,method)(nan,out=out,**dict(opts,nan_policy=2)).status,2)
            for value in out.values():np.testing.assert_array_equal(value,91)
        # Caller table extents are checked against every staged native result.
        for dims in (dict(n_levels=6,n_fit=2),dict(n_levels=5,n_fit=3)):
            out = dict(statistic=np.full(2,91.),pvalue=np.full(2,91.),native_status=np.full(2,91,dtype=np.intc),
                critical_values=np.full((dims['n_levels'],2),91.,order='F'),
                significance_level=np.full((dims['n_levels'],2),91.,order='F'),
                fit_params=np.full((dims['n_fit'],2),91.,order='F'))
            self.assertEqual(self.raw.anderson(x,0,0,0,out=out,**dims).status,3)
            for value in out.values():np.testing.assert_array_equal(value,91)
        for method,limit in (('skewtest',46300),('kurtosistest',1290),('normaltest',1290),('anderson',46340)):
            opts = dict(nan_policy=0)
            if method in ('skewtest','kurtosistest'):opts['alternative_code'] = 0
            if method=='anderson':opts.update(dist_code=0,interpolate_pvalue=0)
            self.assertEqual(getattr(self.raw,method)(np.empty((limit+1,0)),**opts).status,1)
            self.assertEqual(getattr(self.raw,method)(np.empty((limit,0)),**opts).status,0)
            with self.assertRaises(ValueError):getattr(self.api,method)(np.empty((limit+1,0)),axis=0)
        limit = np.iinfo(np.intc).max//2
        for method, opts, facade in (('shapiro',dict(nan_policy=0),{}),
                                     ('anderson',dict(dist_code=1,interpolate_pvalue=0,nan_policy=0),dict(dist='expon'))):
            self.assertEqual(getattr(self.raw,method)(np.empty((limit+1,0)),**opts).status,1)
            self.assertEqual(getattr(self.raw,method)(np.empty((limit,0)),**opts).status,0)
            with self.assertRaises(ValueError):getattr(self.api,method)(np.empty((limit+1,0)),axis=0,**facade)

    def test_original_goodness_of_fit_regression(self):
        source = (base.ROOT/'test/test_goodness_of_fit.f90').read_text()
        source = source.replace('use scifort_stats, only : anderson,',
            'use scifort_normal, only : normal_cdf\n    use scifort_goodness_of_fit, only : anderson,')
        source = source.replace('kurtosistest, normal_cdf, normaltest,','kurtosistest, normaltest,')
        path = self.folder/'native-goodness.f90';path.write_text(source)
        exe = path.with_suffix('.exe')
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/goodness_of_fit_reference.f90',path,self.path,'-o',exe],cwd=self.folder)
        self.assertIn('goodness-of-fit tests passed',base.run([exe],env=self.environment))

    def test_normality_native_and_c_clients(self):
        exe = self.folder/'normality-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/test_hypothesis_normality_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if base.os.name=='nt' else ''))
            exe = self.folder/(name.replace('+','p')+'-normality.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                base.ROOT/'bindings/python/tests/fixtures/hypothesis_normality_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))


del _GroupTests
if __name__ == '__main__':unittest.main()
