# SPDX-License-Identifier: MIT
"""Focused contingency/effect/meta-analysis bindings and native regression checks."""
import os
from pathlib import Path
import unittest
import warnings

import numpy as np
from scipy import stats

from test_association_c_api import AssociationTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.contingency import Contingency


class ContingencyTests(unittest.TestCase):
    roots=(*_Fixture.roots,'src/c_api/generated/contingency_generated.f90')
    setup_fixture=staticmethod(_Fixture.setup_fixture)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.contingency_raw=_generated.Contingency_slices(cls.library)
        cls.contingency=Contingency(cls.contingency_raw)

    def compare(self,result,reference,fields=('statistic','pvalue'),rtol=6e-11,atol=3e-14):
        self.assertEqual(result.status,0)
        for name in fields:
            np.testing.assert_allclose(result.outputs[name],getattr(reference,name),rtol=rtol,atol=atol,
                                       equal_nan=True,err_msg=name)

    def test_contingency_binomial_broadcast_endpoints_and_intervals(self):
        k=np.array([0,3,10])[:,None];p=np.array([0.,.2,.5,1.])
        for alternative in ('two-sided','less','greater'):
            r=self.contingency.binomtest(k,10,p,alternative)
            for i in range(3):
                for j in range(4):
                    ref=stats.binomtest(int(k[i,0]),10,p[j],alternative)
                    for name in ('statistic','pvalue'):
                        np.testing.assert_allclose(r.outputs[name][i,j],getattr(ref,name),rtol=5e-12,atol=2e-15)
            for method in ('exact','wilson','wilsoncc'):
                for level in (0.,.8,.95,.999,1.):
                    values=np.array([0,1,5,10])
                    ci=self.contingency.binomtest_proportion_ci(values,10,level,method,alternative)
                    for i,value in enumerate(values):
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore',RuntimeWarning)
                            ref=stats.binomtest(int(value),10,alternative=alternative).proportion_ci(level,method)
                        for name in ('low','high'):
                            np.testing.assert_allclose(ci.outputs[name][i],getattr(ref,name),rtol=2e-10,atol=2e-13)
        r=self.contingency.binomtest([0,1,2,3],[0,0,1,4],[.5,.5,.5,np.nan])
        np.testing.assert_array_equal(r.outputs['native_status'],1)
        self.assertTrue(np.all(np.isnan(r.outputs['statistic'])))
        for p in (-.1,1.1,np.nan,np.inf):
            r=self.contingency.binomtest(1,3,p);self.assertTrue(np.isnan(r.outputs['pvalue']))
        ci=self.contingency.binomtest_proportion_ci([0,1],[0,0])
        self.assertTrue(np.all(np.isnan(ci.outputs['low'])))

    def test_contingency_unconditional_exact_tests(self):
        tables=(np.array([[7,12],[8,3]]),np.array([[1,2],[3,4]]))
        for table in tables:
            for alternative in ('two-sided','less','greater'):
                for n in (8,32):
                    for pooled in (False,True):
                        r=self.contingency.barnard_exact(table,alternative,pooled,n)
                        ref=stats.barnard_exact(table,alternative,pooled,n)
                        self.compare(r,ref,rtol=2e-10,atol=8e-13)
                    r=self.contingency.boschloo_exact(table,alternative,n)
                    self.compare(r,stats.boschloo_exact(table,alternative,n),rtol=2e-10,atol=8e-13)
        zero=np.array([[0,0],[0,2]])
        barnard=self.contingency.barnard_exact(zero)
        self.assertTrue(np.isnan(barnard.outputs['statistic']));self.assertEqual(barnard.outputs['pvalue'],1.)
        boschloo=self.contingency.boschloo_exact(zero)
        self.assertTrue(np.isnan(boschloo.outputs['pvalue']))

    def test_contingency_odds_estimates_and_type_bound_intervals(self):
        tables=(np.array([[7,15],[58,472]]),np.array([[1,2],[3,4]]),np.array([[0,1],[1,0]]),np.array([[1,0],[0,1]]))
        for table in tables:
            for kind in ('conditional','sample'):
                ref=stats.contingency.odds_ratio(table,kind=kind)
                r=self.contingency.odds_ratio(table,kind=kind)
                self.compare(r,ref,fields=('statistic',),rtol=2e-11)
                for level in (.8,.95):
                    for alternative in ('two-sided','less','greater'):
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore')
                            ci=ref.confidence_interval(level,alternative)
                        r=self.contingency.odds_ratio_confidence_interval(table,level,alternative,kind=kind)
                        # Native limiting sample-OR intervals return their early limit
                        # before applying one-sided bounds. Preserve and document it.
                        if kind=='sample' and ref.statistic==0 and alternative=='greater':
                            self.assertEqual(r.outputs['low'],0.)
                            self.assertTrue(np.isnan(r.outputs['high']))
                            self.assertEqual(r.outputs['native_status'],1)
                        elif kind=='sample' and np.isposinf(ref.statistic) and alternative=='less':
                            self.assertTrue(np.isnan(r.outputs['low']))
                            self.assertTrue(np.isposinf(r.outputs['high']))
                            self.assertEqual(r.outputs['native_status'],1)
                        else:self.compare(r,ci,fields=('low','high'),rtol=2e-10,atol=2e-12)
        for table in (np.zeros((2,2),dtype=int),np.array([[0,0],[1,2]])):
            self.assertTrue(np.isnan(self.contingency.odds_ratio(table).outputs['statistic']))
            ci=self.contingency.odds_ratio_confidence_interval(table)
            self.assertEqual(ci.outputs['low'],0);self.assertTrue(np.isposinf(ci.outputs['high']))

    def test_contingency_relative_risk_grids_intervals_and_zero_events(self):
        ec=np.array([0,5,27])[:,None];cc=np.array([0,10,44])
        r=self.contingency.relative_risk(ec,122,cc,487)
        for level in (0.,.9,.95):
            ci=self.contingency.relative_risk_confidence_interval(ec,122,cc,487,level)
            for i in range(3):
                for j in range(3):
                    ref=stats.contingency.relative_risk(int(ec[i,0]),122,int(cc[j]),487)
                    np.testing.assert_allclose(r.outputs['relative_risk'][i,j],ref.relative_risk,rtol=3e-14,equal_nan=True)
                    refci=ref.confidence_interval(level)
                    for name in ('low','high'):
                        np.testing.assert_allclose(ci.outputs[name][i,j],getattr(refci,name),rtol=2e-12,atol=1e-14,equal_nan=True)
        r=self.contingency.relative_risk([1,-1,3],[0,10,2],1,5)
        self.assertTrue(np.all(np.isnan(r.outputs['relative_risk'])))
        ci=self.contingency.relative_risk_confidence_interval([1,-1,3],[0,10,2],1,5)
        self.assertTrue(np.all(np.isnan(ci.outputs['low'])))

    def test_contingency_association_power_divergence_and_margins(self):
        tables=(np.array([[10,20],[30,15]]),np.array([[100,150],[203,322],[420,700],[320,210]]))
        for table in tables:
            for method in ('cramer','tschuprow','pearson'):
                for correction in (False,True):
                    for power in (1.,0.,-1.,2/3,'log-likelihood'):
                        r=self.contingency.association(table,method,correction,power)
                        value=stats.contingency.association(table,method=method,correction=correction,lambda_=power)
                        np.testing.assert_allclose(r.outputs['statistic'],value,rtol=2e-12,atol=2e-14)
        for kind in (int,float):
            data=np.arange(24).reshape(2,3,4).astype(kind)-5
            for axes in ((0,1),(2,0),(-2,-1)):
                r=self.contingency.margins(data,axes=axes)
                np.testing.assert_allclose(r.outputs['row_sums'],np.sum(data,axis=axes[1],keepdims=True))
                np.testing.assert_allclose(r.outputs['column_sums'],np.sum(data,axis=axes[0],keepdims=True))
                self.assertEqual(r.outputs['row_sums'].dtype,np.dtype(np.intc if kind==int else np.float64))
        # Explicit real route avoids the default-integer sum restriction.
        data=np.full((2,2),np.iinfo(np.intc).max,dtype=np.int64)
        with self.assertRaises(ValueError):self.contingency.margins(data)
        r=self.contingency.margins(data,integer=False)
        np.testing.assert_allclose(r.outputs['row_sums'],2.*np.iinfo(np.intc).max)

    def test_contingency_combined_pvalue_references_and_native_endpoints(self):
        ps=np.array([.0001,.01,.2,.5,.99]);weights=np.array([1.,2.,1.,1.,3.])
        for method in ('fisher','pearson','mudholkar_george','tippett','stouffer'):
            r=self.contingency.combine_pvalues(ps,method,weights=weights)
            self.compare(r,stats.combine_pvalues(ps,method,weights),rtol=6e-12,atol=2e-15)
            for values in ([0.,.2],[1.,.2],[0.],[1.],[]):
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    reference=stats.combine_pvalues(values,method)
                r=self.contingency.combine_pvalues(values,method)
                self.compare(r,reference,rtol=1e-11,atol=1e-14)
        r=self.contingency.combine_pvalues([0.,1.],'mudholkar_george')
        self.assertTrue(np.isnan(r.outputs['statistic']));self.assertTrue(np.isnan(r.outputs['pvalue']))
        r=self.contingency.combine_pvalues([0.,1.],'stouffer')
        self.assertTrue(np.isnan(r.outputs['statistic']));self.assertTrue(np.isnan(r.outputs['pvalue']))
        self.assertEqual(r.outputs['native_status'],1)
        # Native Tippett subtraction loses probabilities below binary64 spacing at one.
        r=self.contingency.combine_pvalues([1e-18],'tippett')
        self.assertEqual(r.outputs['pvalue'],0.)
        # Non-Stouffer weights are inactive, including their shape and NaNs.
        self.compare(self.contingency.combine_pvalues(ps,'fisher',weights=[np.nan]),stats.combine_pvalues(ps))
        bad=self.contingency.combine_pvalues([.2,.3],'stouffer',weights=[1.,np.inf])
        self.assertTrue(np.isnan(bad.outputs['statistic']))

    def test_contingency_fdr_laws_omission_positions_and_order(self):
        ps=np.array([[.01,.2,.03],[.5,.001,.7],[.1,.1,.9],[.04,.8,1.]])
        for method in ('bh','by'):
            for axis in (0,1,-1,None):
                r=self.contingency.false_discovery_control(ps,axis=axis,method=method)
                np.testing.assert_allclose(r.outputs['adjusted'],stats.false_discovery_control(ps,axis=axis,method=method),rtol=3e-15)
            for values in ([],[0.],[1.],[.1,.1,.1],[.01,.03,.2,.5]):
                r=self.contingency.false_discovery_control(values,method=method)
                np.testing.assert_allclose(r.outputs['adjusted'],stats.false_discovery_control(values,method=method),atol=2e-16)
        ps[1,0]=np.nan;ps[2,1]=np.nan
        for method in ('bh','by'):
            r=self.contingency.false_discovery_control(ps,method=method,nan_policy='omit')
            for j in range(3):
                keep=~np.isnan(ps[:,j])
                np.testing.assert_allclose(r.outputs['adjusted'][keep,j],stats.false_discovery_control(ps[keep,j],method=method))
                self.assertTrue(np.all(np.isnan(r.outputs['adjusted'][~keep,j])))
        for bad in ([-.1,.2],[1.1,.2],[np.inf,.2],[np.nan,.2]):
            r=self.contingency.false_discovery_control(bad)
            self.assertTrue(np.all(np.isnan(r.outputs['adjusted'])))
        r=self.contingency.false_discovery_control([np.nan,np.nan],nan_policy='omit')
        self.assertEqual(r.outputs['native_status'],0);self.assertTrue(np.all(np.isnan(r.outputs['adjusted'])))

    def test_contingency_parameter_grid_ranks_and_tables(self):
        for rank in range(16):
            k=np.array(3) if rank==0 else np.array([2,3]).reshape((2,)+(1,)*(rank-1))
            r=self.contingency.binomtest(k,10,.3)
            self.assertEqual(r.outputs['statistic'].shape,k.shape)
            ci=self.contingency.binomtest_proportion_ci(k,10)
            self.assertEqual(ci.outputs['low'].shape,k.shape)
            risk=self.contingency.relative_risk(k,10,2,15)
            ci=self.contingency.relative_risk_confidence_interval(k,10,2,15)
            self.assertEqual(risk.outputs['relative_risk'].shape,k.shape);self.assertEqual(ci.outputs['low'].shape,k.shape)
        table=np.array([[1,2],[3,4]])
        for rank in range(2,16):
            batch=table if rank==2 else np.stack((table,table+1),axis=-1).reshape((2,2,2)+(1,)*(rank-3))
            for axes in ((0,1),(1,0),(-rank,-rank+1)):
                for method in ('odds_ratio','association','margins'):
                    options={'kind':'sample'} if method=='odds_ratio' else {}
                    r=getattr(self.contingency,method)(batch,axes=axes,**options)
                    self.assertEqual(r.status,0)
                    original=table.T if axes==(1,0) else table
                    ref=getattr(self.contingency,method)(original,**options)
                    key='row_sums' if method=='margins' else 'statistic'
                    if method!='margins':np.testing.assert_allclose(r.outputs[key].flat[0],ref.outputs[key])
            r=self.contingency.odds_ratio(batch,kind='sample',keepdims=True)
            self.assertEqual(r.outputs['statistic'].shape,(1,1)+batch.shape[2:])

    def test_contingency_array_axes_broadcast_weights_and_omission(self):
        for rank in range(1,16):
            size=(4,) if rank==1 else (4,)+(1,)*(rank-2)+(2,)
            ps=np.linspace(.01,.8,np.prod(size)).reshape(size)
            for axis in (0,-1,None,tuple(range(0,rank,2)),()):
                axes=tuple(range(rank)) if axis is None else ((axis%rank,) if isinstance(axis,int) else tuple(sorted(axis)))
                retained=tuple(i for i in range(rank) if i not in axes);shape=tuple(size[i] for i in retained)
                r=self.contingency.combine_pvalues(ps,'fisher',axis=axis,keepdims=True)
                adjusted=self.contingency.false_discovery_control(ps,axis=axis)
                for index in np.ndindex(shape):
                    select=[slice(None)]*rank
                    for i,j in zip(retained,index):select[i]=j
                    values=ps[tuple(select)].ravel(order='F')
                    ref=stats.combine_pvalues(values)
                    dest=[0]*rank
                    for i,j in zip(retained,index):dest[i]=j
                    np.testing.assert_allclose(r.outputs['pvalue'][tuple(dest)],ref.pvalue,rtol=2e-12,atol=1e-15)
                if isinstance(axis,int) or axis is None:
                    np.testing.assert_allclose(adjusted.outputs['adjusted'],stats.false_discovery_control(ps,axis=axis),rtol=3e-15)
        ps=np.array([[.01,.2],[.1,.3],[np.nan,.4],[.05,.8]])
        weights=np.array([1.,2.,3.,np.nan])
        r=self.contingency.combine_pvalues(ps,'stouffer',weights=weights,nan_policy='omit')
        for j in range(2):
            keep=~(np.isnan(ps[:,j])|np.isnan(weights))
            reference=stats.combine_pvalues(ps[keep,j],'stouffer',weights[keep])
            np.testing.assert_allclose(r.outputs['pvalue'][j],reference.pvalue,rtol=2e-12)

    def test_contingency_outputs_invalid_options_and_integer_guards(self):
        cases=[('binomtest',(3,10),{}),('binomtest_proportion_ci',(3,10),{}),
               ('relative_risk',(3,10,2,12),{}),('relative_risk_confidence_interval',(3,10,2,12),{}),
               ('odds_ratio',(np.array([[1,2],[3,4]]),),{'kind':'sample'}),
               ('odds_ratio_confidence_interval',(np.array([[1,2],[3,4]]),),{'kind':'sample'}),
               ('association',(np.array([[1,2],[3,4]]),),{}),
               ('combine_pvalues',(np.array([[.01,.2],[.1,.5]]),),{}),
               ('false_discovery_control',(np.array([[.01,.2],[.1,.5]]),),{}),
               ('margins',(np.arange(6).reshape(2,3),),{})]
        for name,args,kwargs in cases:
            function=getattr(self.contingency,name);r=function(*args,**kwargs)
            out={key:np.full_like(value,91,order='F') for key,value in r.outputs.items()}
            actual=function(*args,**kwargs,out=out)
            for key,value in out.items():self.assertIs(actual.outputs[key],value);np.testing.assert_array_equal(value,r.outputs[key])
            bad={key:value.copy(order='F') for key,value in out.items()};first=next(iter(bad));bad[first]=bad[first].astype(np.float32)
            with self.assertRaises(TypeError):function(*args,**kwargs,out=bad)
        for operation in ('combine_pvalues','false_discovery_control'):
            function=getattr(self.contingency,operation);ps=np.array([[.01,.2],[.1,np.nan]])
            r=function(np.nan_to_num(ps));out={key:np.full_like(value,91,order='F') for key,value in r.outputs.items()}
            with self.assertRaises(ValueError):function(ps,nan_policy='raise',out=out)
            for value in out.values():np.testing.assert_array_equal(value,91)
        for bad in (np.nan,np.inf,2**40,1.2):
            with self.assertRaises((ValueError,TypeError)):self.contingency.binomtest(bad,10)
        with self.assertRaises(ValueError):self.contingency.binomtest(1,np.iinfo(np.intc).max)
        with self.assertRaises(ValueError):self.contingency.barnard_exact(np.ones((2,2),dtype=int),n=2**24+1)
        with self.assertRaises(ValueError):self.contingency.odds_ratio(np.ones((3,2),dtype=int))
        with self.assertRaises(ValueError):self.contingency.odds_ratio(np.full((2,2),np.iinfo(np.intc).max))
        with self.assertRaises(ValueError):self.contingency.binomtest_proportion_ci(1,10,confidence_level=np.nan)
        with self.assertRaises(ValueError):self.contingency.combine_pvalues([.1,.2],method='wrong')
        # Empty grids preserve all dimensions without statistical work.
        for operation in ('binomtest','binomtest_proportion_ci'):
            r=getattr(self.contingency,operation)(np.empty((0,2),dtype=int),10)
            for value in r.outputs.values():self.assertEqual(value.shape,(0,2))
        r=self.contingency.margins(np.empty((0,3)))
        self.assertEqual(r.outputs['row_sums'].shape,(0,1));np.testing.assert_array_equal(r.outputs['column_sums'],0)

    def test_contingency_native_and_c_clients(self):
        exe=self.folder/'contingency-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/test_contingency_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler=Path(self.compiler).with_name(name+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(name.replace('+','p')+'-contingency.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                      base.ROOT/'bindings/python/tests/fixtures/contingency_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))

    def test_contingency_original_native_program(self):
        source=self.folder/'contingency-original.f90'
        source.write_text((base.ROOT/'test/test_contingency_meta.f90').read_text().replace(
            'use scifort_stats, only :','use scifort_contingency_meta, only :'))
        exe=self.folder/'contingency-original.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/contingency_meta_reference.f90',source,self.path,'-o',exe],cwd=self.folder)
        self.assertIn('passed',base.run([exe],env=self.environment).lower())

    def test_contingency_raw_statuses_and_error_canaries(self):
        counts=np.array([3,2],dtype=np.intc);trials=np.array([10,8],dtype=np.intc)
        table=np.repeat(np.array([[1,2],[3,4]],dtype=np.intc)[:,:,None],2,axis=2)
        ps=np.array([[.01,.2],[.1,.3],[.05,.8]],order='F')
        cases={
            'binomtest':(dict(k=counts,n=trials,p=np.array([.4,.5]),alternative_code=0),{'alternative_code':9}),
            'binomtest_proportion_ci':(dict(k=counts,n=trials,alternative_code=0,confidence_level=.9,method_code=0),{'confidence_level':np.nan}),
            'barnard_exact':(dict(table=table,alternative_code=0,pooled=1,sampling_points=8),{'sampling_points':2**24+1}),
            'boschloo_exact':(dict(table=table,alternative_code=0,sampling_points=8),{'alternative_code':9}),
            'odds_ratio':(dict(table=table,kind_code=1),{'kind_code':9}),
            'odds_ratio_confidence_interval':(dict(table=table,kind_code=1,confidence_level=.9,alternative_code=0),{'confidence_level':2.}),
            'relative_risk':(dict(exposed_cases=counts,exposed_total=trials,control_cases=counts.copy(),control_total=trials.copy()),None),
            'relative_risk_confidence_interval':(dict(exposed_cases=counts,exposed_total=trials,
                 control_cases=counts.copy(),control_total=trials.copy(),confidence_level=.9),{'confidence_level':np.nan}),
            'association':(dict(table=table,method_code=0,correction=0,lambda_=1.),{'lambda_':np.inf}),
            'combine_pvalues':(dict(ps=ps,weights=np.ones_like(ps),has_weights=1,method_code=4,nan_policy=0),{'method_code':9}),
            'false_discovery_control':(dict(ps=ps,method_code=0,nan_policy=0),{'method_code':9}),
        }
        for name,(options,invalid) in cases.items():
            function=getattr(self.contingency_raw,name);template=function(**options)
            self.assertEqual(template.status,0)
            out={key:np.full_like(value,91,order='F') for key,value in template.outputs.items()}
            if invalid is not None:
                r=function(**dict(options,**invalid),out=out)
                self.assertEqual(r.status,1)
                for key,value in out.items():self.assertIs(r.outputs[key],value);np.testing.assert_array_equal(value,91)
            if 'ps' in options:
                bad=ps.copy(order='F');bad[-1,-1]=np.nan
                r=function(**dict(options,ps=bad,nan_policy=2),out=out)
                self.assertEqual(r.status,2)
                for value in out.values():np.testing.assert_array_equal(value,91)
            if 'table' in options:
                wrong=np.ones((1,2,2),dtype=np.intc)
                # Association accepts general shapes but rejects the deliberately huge total below.
                if name!='association':
                    r=function(**dict(options,table=wrong),out=out)
                    self.assertEqual(r.status,1)
                huge=np.full_like(table,np.iinfo(np.intc).max)
                r=function(**dict(options,table=huge),out=out)
                self.assertEqual(r.status,1)
                for value in out.values():np.testing.assert_array_equal(value,91)
        # Whole-batch integer margins preflight precedes publication of the first column.
        large=table.copy(order='F');large[:,:,1]=np.iinfo(np.intc).max
        out=dict(row_sums=np.full((2,2),91,dtype=np.intc,order='F'),
                 column_sums=np.full((2,2),92,dtype=np.intc,order='F'))
        r=self.contingency_raw.margins_integer(large,out=out)
        self.assertEqual(r.status,1)
        np.testing.assert_array_equal(out['row_sums'],91);np.testing.assert_array_equal(out['column_sums'],92)
        for name in ('barnard_exact','boschloo_exact'):
            kwargs=dict(table=np.array([[[50000],[0]],[[0],[50000]]],dtype=np.intc),alternative_code=0,sampling_points=8)
            if name=='barnard_exact':kwargs['pooled']=1
            r=getattr(self.contingency_raw,name)(**kwargs)
            self.assertEqual(r.status,1)

    def test_contingency_output_aliases_and_nan_weight_rules(self):
        ps=np.array([[.01,.2],[.1,.3]],order='F')
        for operation in ('combine_pvalues','false_discovery_control'):
            function=getattr(self.contingency,operation);r=function(ps)
            out={key:np.empty_like(value,order='F') for key,value in r.outputs.items()}
            if operation=='combine_pvalues':out['pvalue']=out['statistic']
            else:out['adjusted']=ps
            with self.assertRaises(ValueError):function(ps,out=out)
        a=np.array([[1,2],[3,4]],dtype=np.intc,order='F')
        out=dict(row_sums=a[:,:1],column_sums=np.empty((1,2),dtype=np.intc,order='F'))
        with self.assertRaises(ValueError):self.contingency.margins(a,out=out)
        # Inactive weights do not cause rejection; active Stouffer NaNs do.
        weights=np.array([1.,np.nan])
        r=self.contingency.combine_pvalues(ps,'fisher',weights=weights,nan_policy='raise')
        self.assertEqual(r.status,0)
        with self.assertRaises(ValueError):self.contingency.combine_pvalues(ps,'stouffer',weights=weights,nan_policy='raise')
        r=self.contingency.combine_pvalues(ps,'stouffer',weights=np.zeros(2))
        self.assertTrue(np.all(np.isnan(r.outputs['statistic'])))


del _Fixture
if __name__=='__main__':unittest.main()
