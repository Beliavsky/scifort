# SPDX-License-Identifier: MIT
"""Ranking, circular and k-statistic adapters with existing descriptive checks."""
import math
import warnings

import numpy as np
from scipy import stats

import test_descriptive_c_api as base


class RankCircularTests(base.DescriptiveTests):
    def test_rankdata_methods_ranks_order_and_layouts(self):
        for rank in range(1,16):
            shape=(8,) if rank==1 else (2,)+(1,)*(rank-2)+(4,)
            x=np.array([3.,1.,3.,2.,1.,3.,2.,1.]).reshape(shape)
            for method in ('average','min','max','dense','ordinal'):
                for axis in (None,0,-1):
                    expected=stats.rankdata(x,method=method,axis=axis)
                    result=self.api.rankdata(x,method=method,axis=axis)
                    self.assertEqual(result.status,0)
                    np.testing.assert_array_equal(result.outputs['value'],expected)
            for view in (np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype('>f8')):
                np.testing.assert_array_equal(self.api.rankdata(view,method='ordinal').outputs['value'],
                                              stats.rankdata(view,method='ordinal'))
        # Ordinal ties follow C-order flattening even for F-contiguous observations.
        x=np.asfortranarray([[2.,1.],[1.,2.]])
        np.testing.assert_array_equal(self.api.rankdata(x,method='ordinal').outputs['value'],[3.,1.,2.,4.])
        for x in (np.array([1.,np.inf,-np.inf,1.,np.inf]),np.array([True,False,True])):
            np.testing.assert_array_equal(self.api.rankdata(x).outputs['value'],stats.rankdata(x))

    def test_rankdata_nan_empty_buffers_and_validation(self):
        x=np.array([[1.,np.nan,2.],[2.,3.,2.]])
        for policy in ('propagate','omit'):
            for axis in (None,0,1):
                expected=stats.rankdata(x,axis=axis,nan_policy=policy)
                np.testing.assert_array_equal(self.api.rankdata(x,axis=axis,nan_policy=policy).outputs['value'],expected)
        for shape in ((0,3),(2,0),(1,)*14+(0,)):
            for axis in (None,0,-1):
                a=np.empty(shape)
                np.testing.assert_array_equal(self.api.rankdata(a,axis=axis).outputs['value'],stats.rankdata(a,axis=axis))
        out=np.full(x.shape,91.,order='F')
        with self.assertRaises(ValueError):self.api.rankdata(x,axis=0,nan_policy='raise',out={'value':out})
        np.testing.assert_array_equal(out,91.)
        x=np.asfortranarray(np.arange(6.).reshape(2,3))
        result=self.api.rankdata(x,axis=1,out={'value':out})
        self.assertIs(result.outputs['value'],out)
        np.testing.assert_array_equal(out,stats.rankdata(x,axis=1))
        with self.assertRaises(ValueError):self.api.rankdata(x,axis=0,out={'value':x})
        with self.assertRaises(ValueError):self.api.rankdata(x,method='unknown')
        with self.assertRaises(TypeError):self.api.rankdata(x,axis=(0,1))
        with self.assertRaises(TypeError):self.api.rankdata([1+2j])

    def packed_reference(self, method, x, axis, opts, policy='propagate', keep=False):
        from scifort.reductions import _axes
        axes=tuple(sorted(_axes(axis,np.ndim(x))))
        retained=tuple(i for i in range(np.ndim(x)) if i not in axes)
        shape=tuple(np.shape(x)[i] for i in retained)
        rows=math.prod(np.shape(x)[i] for i in axes)
        columns=math.prod(shape)
        packed=np.asarray(np.transpose(x,axes+retained).reshape((rows,columns),order='F'),dtype=np.float64)
        values=[]
        for column in packed.T:
            if method=='tiecorrect':
                values.append(stats.tiecorrect(column))
                continue
            if policy=='omit':column=column[~np.isnan(column)]
            if not len(column) or (policy=='propagate' and np.any(np.isnan(column))):
                values.append(np.nan)
            elif method.startswith('kstat') and len(column)<(opts['n'] if method=='kstat' else 2*opts['n']):
                values.append(np.nan)
            else:values.append(getattr(stats,method)(column,**opts))
        target=tuple(1 if i in axes else n for i,n in enumerate(np.shape(x))) if keep else shape
        return np.asarray(values).reshape(target,order='F')

    def compare_reductions(self,x,axis,opts=None,policy='propagate',keep=False):
        opts=opts or {}
        for method in ('circmean','circvar','circstd','kstat','kstatvar','tiecorrect'):
            options=opts.get(method,dict(n=2) if method.startswith('kstat') else {})
            kwargs=dict(axis=axis,keepdims=keep,**options)
            if method!='tiecorrect':kwargs['nan_policy']=policy
            with warnings.catch_warnings(),np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                expected=self.packed_reference(method,x,axis,options,policy,keep)
                result=getattr(self.api,method)(x,**kwargs)
            self.assertEqual(result.status,0)
            actual=result.outputs['value']
            if method=='circmean':
                period=options.get('high',math.tau)-options.get('low',0.)
                # Compare angles modulo a period, including branch-cut roundoff.
                residual=(actual-expected+period/2)%period-period/2
                np.testing.assert_allclose(residual[np.isfinite(expected)],0.,atol=3e-12*period)
                np.testing.assert_array_equal(np.isnan(actual),np.isnan(expected))
            elif method=='circstd':
                # sqrt(-2*log(r)) amplifies unit-resultant rounding near zero.
                factor=(options.get('high',math.tau)-options.get('low',0.))/math.tau
                if options.get('normalize',False):factor=1.
                near_zero=np.isfinite(expected) & (np.abs(expected)<=1e-6*factor)
                np.testing.assert_allclose(actual[near_zero],expected[near_zero],atol=4e-8*factor,rtol=0.)
                np.testing.assert_allclose(actual[~near_zero],expected[~near_zero],rtol=8e-12,atol=3e-14*factor)
            else:np.testing.assert_allclose(actual,expected,rtol=9e-12,atol=3e-14)

    def test_reductions_ranks_axes_and_layouts(self):
        for rank in range(1,16):
            shape=(8,) if rank==1 else (2,)+(1,)*(rank-2)+(4,)
            x=np.array([.1,.2,.5,.9,.1,.3,.6,1.]).reshape(shape)
            for axis in (None,0,-1,tuple(range(0,rank,2)),()):
                for keep in (False,True):self.compare_reductions(x,axis,keep=keep)
            for view in (np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype('>f8')):
                self.compare_reductions(view,None)

    def test_circular_bounds_units_and_endpoints(self):
        x=np.array([20.,30.,50.,80.,110.,130.,155.,170.]).reshape(4,2)
        for high,low in ((360.,0.),(180.,-180.),(12.,2.)):
            opts={m:dict(high=high,low=low) for m in ('circmean','circvar','circstd')}
            for normalize in (False,True):
                opts['circstd']['normalize']=normalize
                self.compare_reductions(x,0,opts)
                self.compare_reductions(x,None,opts,keep=True)
        for method in ('circmean','circvar','circstd'):
            for values in ([np.inf,1.],[-np.inf,1.],[np.nan,np.inf]):
                self.assertTrue(np.isnan(getattr(self.api,method)(values,nan_policy='omit').outputs['value']))
            self.assertTrue(np.isnan(getattr(self.api,method)([1e308],high=1e-100).outputs['value']))
            for high,low in ((0.,0.),(0.,1.),(np.nan,0.),(np.inf,0.),(1e308,-1e308),
                             (np.nextafter(0.,1.),0.),(np.finfo(float).tiny,0.)):
                with self.assertRaises(ValueError):getattr(self.api,method)([1.,2.],high=high,low=low)
        # Exact zero and a concentrated finite sample have defined limiting dispersion.
        self.assertEqual(float(self.api.circvar([0.,0.]).outputs['value']),0.)
        self.assertEqual(float(self.api.circstd([0.,0.]).outputs['value']),0.)
        self.assertEqual(float(self.api.circmean([0.,0.]).outputs['value']),0.)

    def test_kstat_orders_nan_policies_and_defaults(self):
        x=np.array([1.,2.,3.,5.,7.,8.,9.,12.]).reshape(4,2)
        for n in range(1,5):
            self.compare_reductions(x,None,dict(kstat=dict(n=n)))
        for n in (1,2):self.compare_reductions(x,None,dict(kstatvar=dict(n=n)))
        for method in ('kstat','kstatvar','circmean','circvar','circstd','tiecorrect'):
            expected=self.packed_reference(method,x,None,dict(n=2) if method.startswith('kstat') else {})
            np.testing.assert_allclose(getattr(self.api,method)(x).outputs['value'],expected,rtol=9e-12,atol=3e-14)
        x[0,1]=np.nan
        for policy in ('propagate','omit'):
            for axis in (None,0,1):self.compare_reductions(x,axis,policy=policy)
        for shape in ((0,3),(2,0)):
            self.compare_reductions(np.empty(shape),0)
        for method,upper in (('kstat',4),('kstatvar',2)):
            for n in (0,upper+1,-1):
                with self.assertRaises(ValueError):getattr(self.api,method)([1.,2.,3.],n=n)
            for n in range(1,upper+1):
                needed=n if method=='kstat' else 2*n
                self.assertTrue(np.isnan(getattr(self.api,method)(np.arange(needed-1.),n=n).outputs['value']))

    def test_new_raw_statuses_and_output_canaries(self):
        x=np.asfortranarray([[1.,np.nan],[2.,3.],[3.,4.],[4.,5.]])
        options=dict(rankdata=dict(method_code=1),tiecorrect={},circmean=dict(high=math.tau,low=0.),
                     circvar=dict(high=math.tau,low=0.),circstd=dict(high=math.tau,low=0.,normalize=0),
                     kstat=dict(order=2),kstatvar=dict(order=2))
        for method,opts in options.items():
            out=np.full(x.shape if method=='rankdata' else (2,),91.,order='F')
            for policy,status in ((2,2),(9,1)):
                self.assertEqual(getattr(self.raw,method)(x,nan_policy=policy,out={'value':out},**opts).status,status)
                np.testing.assert_array_equal(out,91.)
            if method not in ('rankdata','tiecorrect'):
                with self.assertRaises(ValueError):getattr(self.api,method)(x,axis=0,nan_policy='raise',out={'value':out})
                np.testing.assert_array_equal(out,91.)
        for method,opts in (('rankdata',dict(method_code=0)),('rankdata',dict(method_code=6)),
                             ('kstat',dict(order=5)),('kstatvar',dict(order=3)),
                             ('circmean',dict(high=0.,low=0.)),('circvar',dict(high=np.inf,low=0.)),
                             ('circstd',dict(high=math.tau,low=0.,normalize=2))):
            out=np.full(x.shape if method=='rankdata' else (2,),92.,order='F')
            self.assertEqual(getattr(self.raw,method)(x,nan_policy=0,out={'value':out},**opts).status,1)
            np.testing.assert_array_equal(out,92.)
        # Tie correction preserves the native NaN denominator; raw omission is explicit.
        a=np.asfortranarray([[1.],[1.],[np.nan]])
        self.assertAlmostEqual(float(self.raw.tiecorrect(a,nan_policy=0).outputs['value'][0]),.75)
        self.assertEqual(float(self.raw.tiecorrect(a,nan_policy=1).outputs['value'][0]),0.)

    def test_new_native_and_c_clients(self):
        exe=self.folder/'native-rank-circular.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/test_rank_circular_kstat_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler=base.Path(self.compiler).with_name(name+('.exe' if base.os.name=='nt' else ''))
            exe=self.folder/(name.replace('+','p')+'-rank-circular.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                      base.ROOT/'bindings/python/tests/fixtures/rank_circular_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))

    def test_original_native_rank_circular_kstat_regressions(self):
        for family,test_name in (('rank','rankdata'),('circular','circular'),('kstat','kstat')):
            source=(base.ROOT/f'test/test_descriptive_{test_name}.f90').read_text()
            first=f'scifort_descriptive_{family}_1_8';second=f'scifort_descriptive_{family}_9_15'
            source=source.replace('use scifort_stats, only :',f'use {first}\n    use {second}, only :')
            if family=='rank':
                source=source.replace(f'use {second}, only : rankdata, tiecorrect',
                                      f'use {second}, only : rankdata')
            path=self.folder/('native-original-'+test_name+'.f90');path.write_text(source)
            exe=path.with_suffix('.exe')
            base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                      base.ROOT/f'src/descriptive_{family}_1_8.f90',
                      base.ROOT/f'src/descriptive_{family}_9_15.f90',path,self.path,'-o',exe],cwd=self.folder)
            base.run([exe],env=self.environment)
