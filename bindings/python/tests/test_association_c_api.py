# SPDX-License-Identifier: MIT
"""Focused association/regression integration without unrelated numerical suites."""
import itertools
import math
import os
from pathlib import Path
from types import SimpleNamespace
import unittest
import warnings

import numpy as np
from scipy import stats

from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.association import Association
from scifort.random import RandomState
from scifort._runtime import StateBuffer


def xi(x,y,continuous=False):
    n=len(x);ordered=y[np.argsort(x,kind='stable')]
    r=stats.rankdata(ordered,method='max');l=stats.rankdata(-ordered,method='max')
    numerator=np.sum(abs(np.diff(r)))
    return 1-3*numerator/(n*n-1) if continuous else 1-n*numerator/(2*np.sum((n-l)*l))


def shuffled(values,stream):
    result=np.array(values,copy=True);grid=2**52
    for j in range(len(result),1,-1):
        while True:
            bucket=int(stream.uniform(1)[0]*grid)
            if bucket<(grid//j)*j:break
        k=bucket%j;result[j-1],result[k]=result[k],result[j-1]
    return result


class AssociationTests(unittest.TestCase):
    roots=(*_Fixture.roots,'src/c_api/generated/resampling_generated.f90',
           'src/c_api/generated/association_generated.f90')
    setup_fixture=staticmethod(_Fixture.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.association_raw=_generated.Association_slices(cls.library)
        cls.association=Association(cls.association_raw)

    def stream(self,seed=19):
        return RandomState(SimpleNamespace(_library=self.library),seed)

    def compare(self,result,reference,fields=('statistic','pvalue'),rtol=5e-12,atol=2e-14):
        self.assertEqual(result.status,0)
        for field in fields:
            np.testing.assert_allclose(result.outputs[field],getattr(reference,field),rtol=rtol,atol=atol,
                                       equal_nan=True,err_msg=field)

    def test_association_kendall_variants_methods_ties_and_alternatives(self):
        samples=[(np.arange(7.),np.array([3.,1.,7.,4.,0.,2.,6.])),
                 (np.array([1.,2.,1.,3.,4.,4.]),np.array([3.,2.,2.,5.,4.,1.]))]
        for x,y in samples:
            for method in ('auto','asymptotic','exact'):
                for variant in ('b','c'):
                    for alternative in ('two-sided','less','greater'):
                        r=self.association.kendalltau(x,y,method=method,variant=variant,alternative=alternative)
                        if method=='exact' and len(set(x))<len(x):
                            self.assertTrue(np.isnan(r.outputs['pvalue']))
                            self.assertEqual(r.outputs['native_status'],0)
                        else:self.compare(r,stats.kendalltau(x,y,method=method,variant=variant,alternative=alternative))
        for n in (2,3,8,34,170):
            x=np.arange(n,dtype=float);y=x.copy();y[0],y[1]=y[1],y[0]
            self.compare(self.association.kendalltau(x,y),stats.kendalltau(x,y),atol=0)
        # Existing factorial-tail limitation: this native probability becomes zero early.
        x=np.arange(171.,dtype=float);y=x.copy();y[0],y[1]=y[1],y[0]
        r=self.association.kendalltau(x,y)
        self.compare(r,stats.kendalltau(x,y),fields=('statistic',),atol=0)
        self.assertEqual(r.outputs['pvalue'],0.)
        self.assertGreater(stats.kendalltau(x,y).pvalue,0.)

    def test_association_weighted_modes_weighers_external_scores_and_nan_order(self):
        x=np.array([12.,2.,1.,12.,2.]);y=np.array([1.,4.,7.,1.,0.])
        for rank in (True,False,None):
            for additive in (False,True):
                for name,weigher in (('hyperbolic',None),('uniform',lambda r:1.),('inverse_square',lambda r:1/(r+1)**2)):
                    r=self.association.weightedtau(x,y,rank=rank,additive=additive,weigher=name)
                    self.compare(r,stats.weightedtau(x,y,rank=rank,weigher=weigher,additive=additive))
        scores=np.array([5.,1.,5.,2.,1.])
        dense=stats.rankdata(scores,method='dense').astype(int)-1
        self.compare(self.association.weightedtau(x,y,rank=scores),stats.weightedtau(x,y,rank=dense))
        y[2]=np.nan
        self.compare(self.association.weightedtau(x,y),stats.weightedtau(x,y))
        self.assertTrue(np.isnan(self.association.weightedtau(x,y,nan_policy='propagate').outputs['statistic']))
        r=self.association.weightedtau(x,y,rank=scores,nan_policy='omit')
        keep=~np.isnan(y);dense=stats.rankdata(scores[keep],method='dense').astype(int)-1
        self.compare(r,stats.weightedtau(x[keep],y[keep],rank=dense))
        scores[0]=np.nan
        r=self.association.weightedtau(x,y,rank=scores,nan_policy='omit')
        keep=~(np.isnan(y)|np.isnan(scores));dense=stats.rankdata(scores[keep],method='dense').astype(int)-1
        self.compare(r,stats.weightedtau(x[keep],y[keep],rank=dense))
        with self.assertRaises(ValueError):self.association.weightedtau(x,y,rank=np.array([2**63-1]*5))

    def test_association_ordinary_and_robust_line_fields(self):
        x=np.array([.2,1.1,2.7,3.,5.2,8.1]);y=np.array([1.,1.7,4.2,4.,8.9,12.3])
        for alternative in ('two-sided','less','greater'):
            self.compare(self.association.linregress(x,y,alternative=alternative),
                stats.linregress(x,y,alternative=alternative),
                fields=('slope','intercept','rvalue','pvalue','stderr','intercept_stderr'))
        for method in ('separate','joint'):
            for alpha in (.1,.5,.9,.99):
                self.compare(self.association.theilslopes(y,x,alpha,method),stats.theilslopes(y,x,alpha,method),
                             fields=('slope','intercept','low_slope','high_slope'))
                self.compare(self.association.theilslopes(y,alpha=alpha,method=method),
                             stats.theilslopes(y,alpha=alpha,method=method),
                             fields=('slope','intercept','low_slope','high_slope'))
        for method in ('hierarchical','separate'):
            self.compare(self.association.siegelslopes(y,x,method),stats.siegelslopes(y,x,method),fields=('slope','intercept'))
            self.compare(self.association.siegelslopes(y,method=method),stats.siegelslopes(y,method=method),fields=('slope','intercept'))
        x=np.array([0.,1.,1.,2.,3.,5.]);y=np.array([1.,2.,2.5,4.,3.,8.])
        self.compare(self.association.theilslopes(y,x),stats.theilslopes(y,x),fields=('slope','intercept','low_slope','high_slope'))
        self.compare(self.association.siegelslopes(y,x),stats.siegelslopes(y,x),fields=('slope','intercept'))
        # Native constant-y inference retains NaN r/p/SE while preserving the fitted line.
        r=self.association.linregress(np.arange(5.),np.ones(5))
        self.assertEqual(r.outputs['slope'],0);self.assertEqual(r.outputs['intercept'],1)
        self.assertTrue(np.isnan(r.outputs['rvalue']));self.assertEqual(r.outputs['native_status'],0)

    def test_association_somers_samples_and_tables(self):
        x=np.array([1.,1.,2.,2.,3.,3.,3.]);y=np.array([1.,2.,2.,3.,2.,4.,4.])
        table=np.array([[3.,1.,0.],[2.,4.,1.],[0.,1.,3.]])
        for alternative in ('two-sided','less','greater'):
            for a,b in ((x,y),(y,x),(x[::-1],y[::-1])):
                r=self.association.somersd(a,b,alternative=alternative)
                self.compare(r,stats.somersd(a,b,alternative=alternative))
                np.testing.assert_array_equal(r.outputs['correlation'],r.outputs['statistic'])
            r=self.association.somersd(table,alternative=alternative)
            self.compare(r,stats.somersd(table,alternative=alternative))
        tables=np.stack((table,table.T),axis=0)
        r=self.association.somersd(tables,table_axes=(1,2),keepdims=True)
        self.assertEqual(r.outputs['statistic'].shape,(2,1,1))
        for i in range(2):np.testing.assert_allclose(r.outputs['statistic'][i,0,0],stats.somersd(tables[i]).statistic)
        for invalid in (np.zeros((2,2)),np.array([[1.,-.5],[0.,2.]]),np.ones((1,3)),np.full((2,2),np.inf)):
            r=self.association.somersd(invalid);self.assertTrue(np.isnan(r.outputs['statistic']))
        table[0,0]=np.nan
        r=self.association.somersd(table,nan_policy='omit')
        self.assertTrue(np.isnan(r.outputs['statistic']))

    def test_association_spearman_pointbiserial_and_brunnermunzel(self):
        x=np.array([1.,2.,2.,4.,5.,6.,6.]);y=np.array([5.,4.,4.,3.,1.,2.,3.])
        for alternative in ('two-sided','less','greater'):
            self.compare(self.association.spearmanrho(x,y,alternative=alternative),stats.spearmanr(x,y,alternative=alternative))
            for distribution in ('t','normal'):
                a=x[:-1];b=y[1:-1]
                self.compare(self.association.brunnermunzel(a,b,alternative=alternative,distribution=distribution),
                             stats.brunnermunzel(a,b,alternative=alternative,distribution=distribution))
        for n in (2,7):
            self.compare(self.association.pointbiserialr(x[:n],y[:n]),stats.pointbiserialr(x[:n],y[:n]))
        self.assertEqual(self.association.spearmanrho([1.,2.],[3.,4.]).outputs['pvalue'],1.)

    def test_association_chatterjee_definitions_and_continuous_calibration(self):
        x=np.arange(7.);y=np.array([9.,4.,1.,0.,1.,4.,9.])
        for continuous in (False,True):
            r=self.association.chatterjeexi(x,y,y_continuous=continuous)
            self.assertEqual(r.status,0);np.testing.assert_allclose(r.outputs['statistic'],xi(x,y,continuous),atol=1e-15)
            if continuous:
                np.testing.assert_allclose(r.outputs['pvalue'],stats.norm.sf(xi(x,y,True)*np.sqrt(5*len(x)/2)),atol=2e-15)
        x=np.array([1.,1.,2.,3.,3.,4.]);y=np.array([4.,1.,3.,0.,2.,1.])
        np.testing.assert_allclose(self.association.chatterjeexi(x,y).outputs['statistic'],xi(x,y),atol=1e-15)

    def test_association_randomized_inference_exact_and_replay(self):
        x=np.arange(5.);y=np.array([4.,1.,3.,0.,2.])
        for operation in ('spearmanrho','chatterjeexi'):
            for method in ('permutation','monte_carlo') if operation=='spearmanrho' else ('permutation',):
                for draws in (7,120):
                    for alternative in ('two-sided','less','greater') if operation=='spearmanrho' else ('greater',):
                        state=self.stream(71);replay=self.stream(71)
                        options=dict(method=method,state=state,n_resamples=draws)
                        if operation=='spearmanrho':options['alternative']=alternative
                        r=getattr(self.association,operation)(x,y,**options)
                        observed=stats.spearmanr(x,y).statistic if operation=='spearmanrho' else xi(x,y)
                        exact=method=='permutation' and draws>=math.factorial(len(x))
                        if exact:
                            samples=itertools.permutations(y)
                        elif method=='monte_carlo':
                            samples=(shuffled(np.arange(1.,6.),replay) for _ in range(draws))
                        else:samples=(shuffled(y,replay) for _ in range(draws))
                        null=[]
                        for sample in samples:
                            sample=np.asarray(sample)
                            null.append(stats.spearmanr(x,sample).statistic if operation=='spearmanrho' else xi(x,sample))
                        null=np.asarray(null);gamma=abs(100*np.finfo(float).eps*observed);adjustment=0 if exact else 1
                        greater=(np.count_nonzero(null>=observed-gamma)+adjustment)/(len(null)+adjustment)
                        less=(np.count_nonzero(null<=observed+gamma)+adjustment)/(len(null)+adjustment)
                        p=min(1,2*min(less,greater)) if alternative=='two-sided' else less if alternative=='less' else greater
                        self.assertEqual(r.status,0);self.assertEqual(r.outputs['pvalue'],p)
                        np.testing.assert_allclose(r.outputs['statistic'],observed,atol=2e-15)
                        np.testing.assert_array_equal(state.state,replay.state)
        # Tied Spearman permutation and continuous-rank Monte Carlo nulls are deliberately distinct.
        y=np.array([4.,1.,1.,0.,2.]);state=self.stream();before=state.state
        r=self.association.spearmanrho(x,y,method='permutation',state=state,n_resamples=120)
        null=np.array([stats.spearmanr(x,p).statistic for p in itertools.permutations(y)])
        observed=r.outputs['statistic'];gamma=abs(100*np.finfo(float).eps*observed)
        self.assertEqual(r.outputs['pvalue'],min(1.,2*min(np.mean(null<=observed+gamma),np.mean(null>=observed-gamma))))
        np.testing.assert_array_equal(state.state,before)

    def test_association_page_methods_ranked_order_and_batched_axes(self):
        data=np.array([[3.,1.,4.,2.],[2.,3.,1.,4.],[1.,4.,2.,3.]])
        for method in ('auto','exact','asymptotic'):
            for ranked in (False,True):
                a=stats.rankdata(data,axis=1) if ranked else data
                for predicted in (None,np.array([3,1,4,2])):
                    r=self.association.page_trend_test(a,ranked,predicted,method)
                    ref=stats.page_trend_test(a,ranked,predicted,method)
                    self.compare(r,ref)
                    self.assertEqual(r.outputs['used_method'],1 if ref.method=='exact' else 2)
        batch=np.stack((data,data[::-1]),axis=1)
        batch[0,1,2]=np.nan
        r=self.association.page_trend_test(batch,axes=(0,2),nan_policy='omit',keepdims=True)
        self.assertEqual(r.outputs['statistic'].shape,(1,2,1))
        for j in range(2):
            a=batch[:,j,:];a=a[~np.any(np.isnan(a),axis=1)]
            ref=stats.page_trend_test(a)
            np.testing.assert_allclose(r.outputs['pvalue'][0,j,0],ref.pvalue,atol=1e-14)

    def test_association_ranks_axes_broadcast_and_omission(self):
        for rank in range(1,16):
            shape=(5,) if rank==1 else (5,)+(1,)*(rank-2)+(2,)
            x=np.arange(math.prod(shape),dtype=float).reshape(shape)+.1;y=np.sin(x)+.2*x
            for axis in (0,-1,None,tuple(range(0,rank,2)),()):
                axes=tuple(range(rank)) if axis is None else ((axis%rank,) if isinstance(axis,int) else tuple(sorted(axis)))
                retained=tuple(i for i in range(rank) if i not in axes);sizes=tuple(shape[i] for i in retained)
                for method in ('kendalltau','linregress','theilslopes','siegelslopes','weightedtau','somersd',
                               'spearmanrho','pointbiserialr','chatterjeexi','brunnermunzel'):
                    function=getattr(self.association,method)
                    data=(y,x) if method in ('theilslopes','siegelslopes') else (x,y)
                    r=function(*data,axis=axis,keepdims=True)
                    expected=[]
                    for coord in np.ndindex(sizes[::-1]):
                        coord=coord[::-1];index=[slice(None)]*rank
                        for i,j in zip(retained,coord):index[i]=j
                        a=x[tuple(index)].ravel(order='F');b=y[tuple(index)].ravel(order='F')
                        result=function(*((b,a) if method in ('theilslopes','siegelslopes') else (a,b)))
                        field='slope' if method in ('linregress','theilslopes','siegelslopes') else 'statistic'
                        expected.append(result.outputs[field])
                    np.testing.assert_allclose(r.outputs[field].ravel(order='F'),expected,equal_nan=True,atol=1e-14)
        x=np.arange(15.,dtype=float).reshape(5,3);y=np.cos(x);x[1,0]=np.nan;y[2,1]=np.nan
        for method in ('kendalltau','linregress','theilslopes','siegelslopes','weightedtau','somersd',
                       'spearmanrho','pointbiserialr','chatterjeexi','brunnermunzel'):
            function=getattr(self.association,method);r=function(*((y,x) if method in ('theilslopes','siegelslopes') else (x,y)),nan_policy='omit')
            for j in range(3):
                if method=='brunnermunzel':a=x[~np.isnan(x[:,j]),j];b=y[~np.isnan(y[:,j]),j]
                else:
                    keep=~(np.isnan(x[:,j])|np.isnan(y[:,j]));a=x[keep,j];b=y[keep,j]
                ref=function(*((b,a) if method in ('theilslopes','siegelslopes') else (a,b)))
                for field in r.outputs:np.testing.assert_allclose(r.outputs[field][j],ref.outputs[field],equal_nan=True)
        r=self.association.brunnermunzel(np.arange(14.).reshape(7,2),np.arange(5.)[:,None])
        self.assertEqual(r.outputs['statistic'].shape,(2,))
        r=self.association.weightedtau(np.arange(10.).reshape(5,2),np.sin(np.arange(5.))[:,None],rank=np.array([3,1,4,0,2]))
        self.assertEqual(r.outputs['statistic'].shape,(2,))

    def test_association_buffers_invalid_inputs_and_empty_results(self):
        x=np.arange(10.,dtype=float).reshape(5,2);y=np.cos(x)
        for method in ('kendalltau','linregress','theilslopes','siegelslopes','weightedtau','somersd',
                       'spearmanrho','pointbiserialr','chatterjeexi','brunnermunzel'):
            function=getattr(self.association,method);data=(y,x) if method in ('theilslopes','siegelslopes') else (x,y)
            r=function(*data);out={k:np.full_like(v,91,order='F') for k,v in r.outputs.items()}
            actual=function(*data,out=out)
            for k,v in out.items():self.assertIs(actual.outputs[k],v);np.testing.assert_array_equal(v,r.outputs[k])
            for v in out.values():v[...]=91
            bad=[a.copy() for a in data];bad[-1][0,1]=np.nan
            with self.assertRaises(ValueError):function(*bad,out=out,nan_policy='raise')
            for v in out.values():np.testing.assert_array_equal(v,91)
            if 'pvalue' in out:
                primary='slope' if 'slope' in out else 'statistic';out['pvalue']=out[primary]
                with self.assertRaises(ValueError):function(*data,out=out)
        for method in ('kendalltau','linregress','theilslopes','siegelslopes','somersd','spearmanrho'):
            function=getattr(self.association,method)
            r=function(np.empty((5,0)),np.empty((5,0)))
            self.assertEqual(r.status,0)
            for v in r.outputs.values():self.assertEqual(v.shape,(0,))
            with self.assertRaises(ValueError):function([1.,2.],[1.,2.,3.])
        with self.assertRaises(ValueError):self.association.kendalltau([1.,2.],[2.,3.],method='wrong')
        with self.assertRaises(ValueError):self.association.theilslopes([1.,2.],alpha=1.)
        with self.assertRaises(ValueError):self.association.page_trend_test(np.ones((3,4)),predicted_ranks=[1,2,2,4])
        with self.assertRaises(ValueError):self.association.somersd(np.full((2,2),float(2**31)))
        with self.assertRaises(ValueError):self.association.theilslopes(np.empty((1024,0)))
        with self.assertRaises(ValueError):self.association.kendalltau(np.empty((46342,0)),np.empty((46342,0)))
        with self.assertRaises(ValueError):self.association.page_trend_test(np.empty((10000000,3,0)))
        with self.assertRaises(TypeError):self.association.spearmanrho([1.,2.],[3.,4.],method='permutation')
        bad=StateBuffer(self.library,np.zeros(6,dtype=np.int64))
        with self.assertRaises(ValueError):self.association.chatterjeexi([1.,2.],[2.,3.],method='permutation',state=bad)

    def test_association_native_clients_and_original_program(self):
        exe=self.folder/'association-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/test_association_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler=Path(self.compiler).with_name(name+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(name.replace('+','p')+'-association.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                      base.ROOT/'bindings/python/tests/fixtures/association_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))
        original=(base.ROOT/'test/test_association_extended.f90').read_text()
        source=self.folder/'association-original.f90'
        source.write_text(original.replace('use scifort_stats, only :','use scifort_association_extended, only :'))
        exe=self.folder/'association-original.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/association_extended_reference.f90',source,self.path,'-o',exe],cwd=self.folder)
        self.assertIn('pass',base.run([exe],env=self.environment).lower())

    def test_association_raw_error_atomicity(self):
        x=np.arange(10.,dtype=float).reshape(5,2,order='F')+.1;y=np.cos(x)
        pair=dict(x=x,y=y,nan_policy=0)
        cases={
            'kendalltau':dict(pair,method_code=0,variant_code=0,alternative_code=0),
            'weightedtau':dict(pair,importance=np.zeros_like(x,order='F'),rank_code=0,weigher_code=0,additive=1),
            'pointbiserialr':dict(pair),
            'linregress':dict(pair,alternative_code=0),
            'theilslopes':dict(pair,alpha=.9,method_code=0),
            'siegelslopes':dict(pair,method_code=0),
            'brunnermunzel':dict(pair,alternative_code=0,distribution_code=0),
            'somersd':dict(pair,alternative_code=0),
            'somersd_table':dict(table=np.ones((2,3,2),order='F'),alternative_code=0,nan_policy=0),
            'spearmanrho':dict(pair,alternative_code=0),
            'spearmanrho_random':dict(pair,state=self.stream(),alternative_code=0,method_code=1,n_resamples=7),
            'chatterjeexi':dict(pair,y_continuous=0),
            'chatterjeexi_random':dict(pair,state=self.stream(),y_continuous=0,n_resamples=7),
            'page_trend_test':dict(data=np.ones((3,3,2),order='F'),predicted_ranks=np.arange(1,4,dtype=np.intc),
                                   method_code=0,ranked=0,nan_policy=0)}
        for name,kw in cases.items():
            function=getattr(self.association_raw,name)
            r=function(**kw);self.assertEqual(r.status,0)
            out={k:np.full_like(v,91,order='F') for k,v in r.outputs.items()}
            state=kw.get('state');before=state.state if state is not None else None
            r=function(**dict(kw,nan_policy=9),out=out)
            self.assertEqual(r.status,1)
            for k,v in out.items():self.assertIs(r.outputs[k],v);np.testing.assert_array_equal(v,91)
            if state is not None:np.testing.assert_array_equal(state.state,before)
            arg='x' if 'x' in kw else 'table' if 'table' in kw else 'data'
            bad=np.array(kw[arg],order='F',copy=True);bad.flat[-1]=np.nan
            r=function(**dict(kw,**{arg:bad},nan_policy=2),out=out)
            self.assertEqual(r.status,2)
            for v in out.values():np.testing.assert_array_equal(v,91)
            if state is not None:
                np.testing.assert_array_equal(state.state,before)
                bad=StateBuffer(self.library,np.zeros(6,dtype=np.int64))
                r=function(**dict(kw,state=bad),out=out)
                self.assertEqual(r.status,4)
                for v in out.values():np.testing.assert_array_equal(v,91)
        # Reject an oversized count before native FLOOR can overflow.
        r=self.association_raw.somersd_table(np.full((2,2,1),float(2**31),order='F'),0,0)
        self.assertEqual(r.status,1)

    def test_association_random_batches_masks_and_buffers(self):
        x=np.arange(36.,dtype=float).reshape(6,2,3);y=np.sin(x)
        x[:4,0,0]=np.nan;x[1,1,0]=np.nan;y[:,0,1]=1.
        for operation in ('spearmanrho','chatterjeexi'):
            state=self.stream(39);serial=self.stream(39)
            function=getattr(self.association,operation)
            result=function(x,y,method='permutation',state=state,n_resamples=13,
                            nan_policy='omit',keepdims=True)
            self.assertEqual(result.status,0)
            for reversed_index in np.ndindex((3,2)):
                index=reversed_index[::-1];a=x[(slice(None),)+index];b=y[(slice(None),)+index]
                keep=~(np.isnan(a)|np.isnan(b))
                ref=function(a[keep],b[keep],method='permutation',state=serial,n_resamples=13)
                for key in result.outputs:
                    np.testing.assert_array_equal(result.outputs[key][(0,)+index],ref.outputs[key])
            np.testing.assert_array_equal(state.state,serial.state)
            out={k:np.full_like(v,91,order='F') for k,v in result.outputs.items()}
            state=self.stream(39);before=state.state
            with self.assertRaises(ValueError):
                function(x,y,method='permutation',state=state,n_resamples=13,
                         nan_policy='raise',keepdims=True,out=out)
            np.testing.assert_array_equal(state.state,before)
            for value in out.values():np.testing.assert_array_equal(value,91)
            replay=function(x,y,method='permutation',state=state,n_resamples=13,
                            nan_policy='omit',keepdims=True,out=out)
            for key,value in out.items():
                self.assertIs(replay.outputs[key],value);np.testing.assert_array_equal(value,result.outputs[key])
            empty=function(np.empty((4,0)),np.empty((4,0)),method='permutation',state=state,n_resamples=13)
            self.assertEqual(empty.status,0)
            np.testing.assert_array_equal(state.state,serial.state)
        # Default robust-fit x uses original flattened indices before omission.
        y=np.array([1.,2.,np.nan,4.,8.,9.])
        r=self.association.theilslopes(y,nan_policy='omit')
        keep=~np.isnan(y)
        self.compare(r,stats.theilslopes(y[keep],np.arange(len(y))[keep]),
                     fields=('slope','intercept','low_slope','high_slope'))

    def test_association_matrix_ranks_axis_order_and_native_limits(self):
        matrix=np.array([[3.,1.,4.],[2.,3.,1.],[1.,4.,2.]])
        for rank in range(2,16):
            data=np.stack((matrix,matrix+1),axis=-1) if rank>2 else matrix
            if rank>3:data=data.reshape((3,3,2)+(1,)*(rank-3))
            for operation in ('somersd','page_trend_test'):
                function=getattr(self.association,operation)
                option='table_axes' if operation=='somersd' else 'axes'
                for axes in ((0,1),(1,0),(-rank,-rank+1)):
                    r=function(data,**{option:axes},keepdims=True)
                    self.assertEqual(r.status,0)
                    out={k:np.empty_like(v,order='F') for k,v in r.outputs.items()}
                    replay=function(data,**{option:axes},keepdims=True,out=out)
                    for k,v in out.items():self.assertIs(replay.outputs[k],v);np.testing.assert_array_equal(v,r.outputs[k])
                    transposed=axes==(1,0)
                    ref=function(matrix.T if transposed else matrix)
                    np.testing.assert_allclose(r.outputs['statistic'].flat[0],ref.outputs['statistic'],atol=1e-14)
                    primary='statistic';out['pvalue']=out[primary]
                    with self.assertRaises(ValueError):function(data,**{option:axes},keepdims=True,out=out)
        # Explicit exact Page is native-limited to ten treatments, without fallback.
        r=self.association.page_trend_test(np.tile(np.arange(11.),(2,1)),method='exact')
        self.assertEqual(r.status,0);self.assertEqual(r.outputs['used_method'],1)
        self.assertEqual(r.outputs['native_status'],0);self.assertTrue(np.isnan(r.outputs['pvalue']))
        for operation,option in (('somersd','table_axes'),('page_trend_test','axes')):
            function=getattr(self.association,operation)
            with self.assertRaises(ValueError):function(matrix,**{option:(0,0)})
            with self.assertRaises(ValueError):function(matrix,**{option:(0,)})
            r=function(np.empty((3,3,0)))
            self.assertEqual(r.status,0)
            for value in r.outputs.values():self.assertEqual(value.shape,(0,))


del _Fixture
if __name__=='__main__':unittest.main()
