# SPDX-License-Identifier: MIT
"""Compiled resampling bridges, SciPy references and prior hypothesis regressions."""
import math
from pathlib import Path
from types import SimpleNamespace
import unittest
import warnings

import numpy as np
from scipy import stats

from test_hypothesis_edf_c_api import EDFTests as _EDFTests
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.resampling import Resampling
from scifort._runtime import StateBuffer


def statistic(name, *samples):
    function = {'mean': np.mean, 'median': np.median,
                'std': lambda x: np.std(x, ddof=1), 'var': lambda x: np.var(x, ddof=1)}[name]
    return function(samples[0]) if len(samples) == 1 else function(samples[0])-function(samples[1])


class ResamplingTests(_EDFTests):
    roots = _EDFTests.roots+('src/c_api/generated/resampling_generated.f90',)

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.resampling_raw = _generated.Resampling_slices(cls.library)
        cls.resampling = Resampling(cls.resampling_raw)

    def test_bootstrap_scipy_intervals_from_saved_replicates(self):
        x = np.array([.2, 1.3, .7, 2.1, 1.8, .6, 2.8, 1.1])
        y = np.array([.8, 1.4, .2, 1.7, 2.2, .5, 1.2, 2.6])
        for two in (False, True):
            for paired in (False, True) if two else (False,):
                for name in ('mean', 'median', 'std', 'var'):
                    for method in ('percentile', 'basic', 'BCa'):
                        for alternative in ('two-sided', 'less', 'greater'):
                            data = (x, y) if two else (x,)
                            r = self.resampling.bootstrap(data, name, state=self.stream(114),
                                n_resamples=41, confidence_level=.9, method=method,
                                alternative=alternative, paired=paired)
                            self.assertEqual(r.status, 0)
                            self.assertEqual(r.outputs['native_status'], 0)
                            self.assertEqual(r.outputs['count'], 41)
                            saved = SimpleNamespace(bootstrap_distribution=r.outputs['bootstrap_distribution'])
                            with warnings.catch_warnings():
                                warnings.simplefilter('ignore')
                                ref = stats.bootstrap(data, lambda *a: statistic(name, *a),
                                    n_resamples=0, bootstrap_result=saved, confidence_level=.9,
                                    alternative=alternative, method=method, paired=paired, vectorized=False)
                            np.testing.assert_allclose(r.outputs['statistic'], statistic(name, *data), rtol=2e-14)
                            np.testing.assert_allclose(r.outputs['standard_error'], ref.standard_error, rtol=3e-14)
                            np.testing.assert_allclose(r.outputs['confidence_low'], ref.confidence_interval.low,
                                                       rtol=3e-13, atol=1e-14, equal_nan=True)
                            np.testing.assert_allclose(r.outputs['confidence_high'], ref.confidence_interval.high,
                                                       rtol=3e-13, atol=1e-14, equal_nan=True)

    def test_exact_permutations_match_scipy(self):
        x = np.array([.4, 1.2, 2.3]); y = np.array([.8, 1.7, 3.1])
        for name in ('mean', 'median', 'std', 'var'):
            for kind in ('independent', 'samples', 'pairings'):
                for alternative in ('two-sided', 'less', 'greater'):
                    state = self.stream(17); before = state.state
                    r = self.resampling.permutation_test((x,y), name, state=state,
                        n_resamples=50, permutation_type=kind, alternative=alternative)
                    ref = stats.permutation_test((x,y), lambda a,b: statistic(name,a,b),
                        n_resamples=50, permutation_type=kind, alternative=alternative, vectorized=False)
                    self.assertEqual(r.status, 0)
                    self.assertEqual(r.outputs['native_status'], 0)
                    self.assertEqual(r.outputs['exact'], 1)
                    self.assertEqual(r.outputs['count'], len(ref.null_distribution))
                    np.testing.assert_allclose(r.outputs['pvalue'], ref.pvalue, atol=1e-15)
                    n = int(r.outputs['count'])
                    np.testing.assert_allclose(np.sort(r.outputs['null_distribution'][:n]),
                                               np.sort(ref.null_distribution), rtol=3e-14, atol=2e-15)
                    self.assertTrue(np.all(np.isnan(r.outputs['null_distribution'][n:])))
                    np.testing.assert_array_equal(state.state, before)

    def test_monte_carlo_replay_and_plus_one_pvalues(self):
        x = np.array([.3, .8, 1.1, 1.6]); y = np.array([.2, .5, .9, 1.4, 1.8])
        for two in (False, True):
            for family in ('norm','expon','uniform'):
                for name in ('mean','median','std','var'):
                    for alternative in ('two-sided','less','greater'):
                        state = self.stream(67); replay = self.stream(67); draws=13
                        r = self.resampling.monte_carlo_test((x,y) if two else x,
                            rvs=(family,'norm') if two else family, statistic=name, state=state,
                            args=((.2,1.3),(-.1,.8)) if two else (.2,1.3),
                            n_resamples=draws, alternative=alternative)
                        expected=[]
                        for b in range(draws):
                            a = getattr(stats,family).ppf(replay.uniform(len(x)),loc=.2,scale=1.3)
                            samples = (a,stats.norm.ppf(replay.uniform(len(y)),loc=-.1,scale=.8)) if two else (a,)
                            expected.append(statistic(name,*samples))
                        np.testing.assert_allclose(r.outputs['null_distribution'], expected, rtol=4e-13, atol=2e-14)
                        observed=statistic(name,*((x,y) if two else (x,)))
                        gamma=abs(100*np.finfo(float).eps*observed)
                        less=(np.count_nonzero(np.asarray(expected)<=observed+gamma)+1)/(draws+1)
                        greater=(np.count_nonzero(np.asarray(expected)>=observed-gamma)+1)/(draws+1)
                        p=min(1,2*min(less,greater)) if alternative=='two-sided' else less if alternative=='less' else greater
                        self.assertEqual(r.status,0);self.assertEqual(r.outputs['native_status'],0)
                        self.assertEqual(r.outputs['pvalue'],p)
                        np.testing.assert_array_equal(state.state,replay.state)

    def test_power_replay_scipy_ttests_and_parameter_grids(self):
        for two in (False, True):
            for family in ('norm','expon','uniform'):
                for test in ('ttest_ind','welch','ttest_rel') if two else ('ttest_1samp',):
                    for alternative in ('two-sided','less','greater'):
                        state=self.stream(33);replay=self.stream(33);draws=11
                        loc=np.array([[.1,.4],[.8,1.2]],order='F')
                        r=self.resampling.power((family,'norm') if two else family,
                            n_observations=(7,7) if two else 7,state=state,loc=loc,scale=1.3,
                            loc_y=-.1,scale_y=.8,n_resamples=draws,test=test,popmean=.2,
                            significance=.2,alternative=alternative)
                        expected=np.empty(loc.shape+(draws,))
                        for index in np.ndindex(loc.T.shape):
                            index=index[::-1]
                            for b in range(draws):
                                a=getattr(stats,family).ppf(replay.uniform(7),loc=loc[index],scale=1.3)
                                if two:
                                    y=stats.norm.ppf(replay.uniform(7),loc=-.1,scale=.8)
                                    ref=(stats.ttest_rel(a,y,alternative=alternative) if test=='ttest_rel' else
                                         stats.ttest_ind(a,y,equal_var=test=='ttest_ind',alternative=alternative))
                                else:ref=stats.ttest_1samp(a,.2,alternative=alternative)
                                expected[index+(b,)]=ref.pvalue
                        self.assertEqual(r.status,0)
                        np.testing.assert_array_equal(r.outputs['native_status'],0)
                        np.testing.assert_allclose(r.outputs['pvalues'],expected,rtol=3e-12,atol=3e-14)
                        np.testing.assert_allclose(r.outputs['power'],np.mean(expected<.2,axis=-1),atol=0)
                        np.testing.assert_array_equal(state.state,replay.state)
        for alpha in (0.,1.):
            r=self.resampling.power(n_observations=4,state=self.stream(),n_resamples=3,significance=alpha)
            self.assertEqual(r.outputs['power'],float(alpha))

    def test_resampling_axes_broadcast_and_stream_order(self):
        for rank in range(1,16):
            shape=(4,) if rank==1 else (4,)+(1,)*(rank-2)+(2,)
            x=np.arange(math.prod(shape),dtype=float).reshape(shape)+.1
            for axis in (None,0,-1,tuple(range(0,rank,2))):
                for method in ('bootstrap','permutation_test','monte_carlo_test'):
                    state=self.stream(51);replay=self.stream(51)
                    axes=tuple(range(rank)) if axis is None else ((axis%rank,) if isinstance(axis,int) else axis)
                    retained=tuple(i for i in range(rank) if i not in axes)
                    sizes=tuple(shape[i] for i in retained)
                    kwargs=dict(state=state,n_resamples=3,axis=axis,keepdims=True)
                    if method=='bootstrap':kwargs['method']='percentile';data=(x,x+.2)
                    elif method=='permutation_test':data=(x,x+.2)
                    else:data=x
                    r=getattr(self.resampling,method)(data,**kwargs)
                    expected=[]
                    # Column visitation is Fortran order in the retained coordinate grid.
                    for coord in np.ndindex(sizes[::-1]):
                        coord=coord[::-1];index=[slice(None)]*rank
                        for i,j in zip(retained,coord):index[i]=j
                        a=x[tuple(index)].ravel(order='F')
                        d=(a,a+.2) if method!='monte_carlo_test' else a
                        opts={'method':'percentile'} if method=='bootstrap' else {}
                        ref=getattr(self.resampling,method)(d,state=replay,n_resamples=3,**opts)
                        expected.append(ref.outputs['statistic'])
                    np.testing.assert_allclose(r.outputs['statistic'].ravel(order='F'),expected,equal_nan=True)
                    np.testing.assert_array_equal(state.state,replay.state)
        r=self.resampling.bootstrap((np.arange(12.).reshape(4,3),np.arange(4.)[:,None]),
                                   state=self.stream(),n_resamples=3,method='basic')
        self.assertEqual(r.outputs['statistic'].shape,(3,))
        self.assertEqual(r.outputs['bootstrap_distribution'].shape,(3,3))

    def test_resampling_nan_empty_invalid_buffers_and_state(self):
        x=np.array([[1.,2.],[np.nan,3.],[4.,6.],[5.,9.]])
        y=x+.4;y[2,1]=np.nan
        for method in ('bootstrap','permutation_test','monte_carlo_test'):
            data=(x,y) if method!='monte_carlo_test' else x
            opts={'method':'percentile','paired':True} if method=='bootstrap' else {}
            if method=='permutation_test':opts['permutation_type']='samples'
            state=self.stream(81);before=state.state
            with self.assertRaises(ValueError):
                getattr(self.resampling,method)(data,state=state,n_resamples=7,nan_policy='raise',**opts)
            np.testing.assert_array_equal(state.state,before)
            r=getattr(self.resampling,method)(data,state=state,n_resamples=7,nan_policy='omit',**opts)
            replay=self.stream(81)
            for j in range(2):
                mask=~np.isnan(x[:,j])
                if method!='monte_carlo_test':mask &= ~np.isnan(y[:,j])
                d=(x[mask,j],y[mask,j]) if method!='monte_carlo_test' else x[mask,j]
                ref=getattr(self.resampling,method)(d,state=replay,n_resamples=7,**opts)
                np.testing.assert_allclose(r.outputs['statistic'][j],ref.outputs['statistic'])
            np.testing.assert_array_equal(state.state,replay.state)
            propagated=getattr(self.resampling,method)(data,state=self.stream(),n_resamples=7,**opts)
            self.assertEqual(propagated.outputs['native_status'][0],1)
            self.assertEqual(propagated.outputs['count'][0],0)
        for value in ([],[np.nan],[np.inf],[1.]):
            state=self.stream();before=state.state
            r=self.resampling.bootstrap((value,),state=state,n_resamples=3)
            self.assertEqual(r.status,0);self.assertEqual(r.outputs['native_status'],1)
            np.testing.assert_array_equal(state.state,before)
        # Degenerate BCa is a successful sample with undefined confidence endpoints.
        r=self.resampling.bootstrap(([2.,2.,2.],),state=self.stream(),n_resamples=5)
        self.assertEqual(r.outputs['native_status'],0);self.assertTrue(np.isnan(r.outputs['confidence_low']))
        state=self.stream();before=state.state
        r=self.resampling.bootstrap((np.arange(8.),),state=self.stream(),n_resamples=5,method='percentile')
        out={k:np.full_like(v,91,order='F') for k,v in r.outputs.items()}
        actual=self.resampling.bootstrap((np.arange(8.),),state=state,n_resamples=5,method='percentile',out=out)
        for k,v in out.items():self.assertIs(actual.outputs[k],v);np.testing.assert_allclose(v,r.outputs[k])
        state=self.stream();before=state.state
        out['standard_error']=out['statistic']
        with self.assertRaises(ValueError):
            self.resampling.bootstrap((np.arange(8.),),state=state,n_resamples=5,out=out)
        np.testing.assert_array_equal(state.state,before)
        bad=StateBuffer(self.library,np.zeros(6,dtype=np.int64))
        with self.assertRaises(ValueError):self.resampling.bootstrap(([1.,2.],),state=bad,n_resamples=3)
        with self.assertRaises(TypeError):self.resampling.power(n_observations=4,state=object())
        for kwargs in ({'n_resamples':True},{'n_resamples':0},{'method':'bad'},{'confidence_level':1.}):
            with self.assertRaises((TypeError,ValueError)):
                self.resampling.bootstrap(([1.,2.],),state=self.stream(),**kwargs)
        with self.assertRaises(ValueError):
            self.resampling.bootstrap(([1.,2.],[1.]),state=self.stream(),paired=True)
        with self.assertRaises(ValueError):
            self.resampling.power(('norm','norm'),n_observations=(3,4),state=self.stream(),test='ttest_rel')
        # Zero retained columns consume no state and preserve output dimensions.
        state=self.stream();before=state.state
        empty=self.resampling.bootstrap((np.empty((4,0)),),state=state,n_resamples=3)
        self.assertEqual(empty.outputs['bootstrap_distribution'].shape,(0,3))
        np.testing.assert_array_equal(state.state,before)

    def test_resampling_native_and_c_clients(self):
        exe=self.folder/'resampling-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/test_resampling_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler=Path(self.compiler).with_name(name+('.exe' if base.os.name=='nt' else ''))
            exe=self.folder/(name.replace('+','p')+'-resampling.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                base.ROOT/'bindings/python/tests/fixtures/resampling_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))

    def test_resampling_raw_errors_preserve_all_outputs_and_state(self):
        x=np.arange(8.,dtype=float).reshape(4,2,order='F')+.2
        common=dict(n_resamples=5,alternative_code=0)
        cases={
            'bootstrap_one':dict(x=x,statistic_code=0,confidence_level=.9,method_code=1,nan_policy=0),
            'bootstrap_two':dict(x=x,y=x+.4,statistic_code=0,confidence_level=.9,
                                 method_code=1,paired=1,nan_policy=0),
            'permutation_test':dict(x=x,y=x+.4,statistic_code=0,permutation_code=0,nan_policy=0),
            'monte_carlo_one':dict(x=x,statistic_code=0,generator_code=0,loc=0.,scale=1.,nan_policy=0),
            'monte_carlo_two':dict(x=x,y=x+.4,statistic_code=0,generator_code=0,loc=0.,scale=1.,
                                   generator_y_code=1,loc_y=0.,scale_y=1.,nan_policy=0),
            'power_one':dict(loc=np.array([0.,1.]),scale=np.ones(2),generator_code=0,
                             n_observations=4,popmean=0.,significance=.1),
            'power_two':dict(loc=np.array([0.,1.]),scale=np.ones(2),loc_y=np.zeros(2),scale_y=np.ones(2),
                             generator_code=0,generator_y_code=0,n_observations=4,n_observations_y=4,
                             test_code=1,significance=.1)}
        for name,kw in cases.items():
            function=getattr(self.resampling_raw,name)
            template=function(state=self.stream(),**common,**kw)
            self.assertEqual(template.status,0)
            out={k:np.full_like(v,91,order='F') for k,v in template.outputs.items()}
            state=self.stream();before=state.state
            invalid=dict(common,alternative_code=9)
            r=function(state=state,out=out,**invalid,**kw)
            self.assertEqual(r.status,1)
            np.testing.assert_array_equal(state.state,before)
            for k,v in out.items():
                self.assertIs(r.outputs[k],v);np.testing.assert_array_equal(v,91)
            bad=StateBuffer(self.library,np.zeros(6,dtype=np.int64))
            r=function(state=bad,out=out,**common,**kw)
            self.assertEqual(r.status,4)
            np.testing.assert_array_equal(bad.state,np.zeros(6,dtype=np.int64))
            for v in out.values():np.testing.assert_array_equal(v,91)
            if 'x' in kw:
                invalid=dict(kw,x=x.copy(order='F'),nan_policy=2);invalid['x'][0,1]=np.nan
                r=function(state=state,out=out,**common,**invalid)
                self.assertEqual(r.status,2)
                np.testing.assert_array_equal(state.state,before)
                for v in out.values():np.testing.assert_array_equal(v,91)

    def test_resampling_power_grid_buffers_and_empty_axes(self):
        for rank in range(16):
            loc=np.array(.4) if rank==0 else np.array([.2,.8]).reshape((2,)+(1,)*(rank-1))
            state=self.stream(29)
            r=self.resampling.power(n_observations=4,state=state,loc=loc,n_resamples=3)
            self.assertEqual(r.status,0)
            self.assertEqual(r.outputs['power'].shape,loc.shape)
            self.assertEqual(r.outputs['pvalues'].shape,loc.shape+(3,))
            out={k:np.empty_like(v,order='F') for k,v in r.outputs.items()}
            replay=self.resampling.power(n_observations=4,state=self.stream(29),loc=loc,n_resamples=3,out=out)
            for k,v in out.items():
                self.assertIs(replay.outputs[k],v);np.testing.assert_array_equal(v,r.outputs[k])
        state=self.stream(29);before=state.state
        loc=np.array([.1,.4]);r=self.resampling.power(n_observations=4,state=self.stream(),loc=loc,n_resamples=3)
        out={k:np.empty_like(v,order='F') for k,v in r.outputs.items()};out['power']=loc
        with self.assertRaises(ValueError):
            self.resampling.power(n_observations=4,state=state,loc=loc,n_resamples=3,out=out)
        np.testing.assert_array_equal(state.state,before)
        empty=self.resampling.power(n_observations=4,state=state,loc=np.empty((0,2)),n_resamples=3)
        self.assertEqual(empty.outputs['pvalues'].shape,(0,2,3))
        np.testing.assert_array_equal(state.state,before)
        for kwargs in ({'loc':np.inf},{'scale':0.},{'scale':np.nan},{'significance':np.nan},
                       {'test':'other'},{'n_observations':1},{'n_resamples':False}):
            options=dict(n_observations=4,n_resamples=3);options.update(kwargs)
            with self.assertRaises((ValueError,TypeError)):
                self.resampling.power(state=state,**options)
            np.testing.assert_array_equal(state.state,before)
        x=np.arange(6.).reshape(2,3)
        for method in ('bootstrap','permutation_test','monte_carlo_test'):
            data=(x,x+.2) if method!='monte_carlo_test' else x
            r=getattr(self.resampling,method)(data,state=self.stream(),n_resamples=3,axis=())
            self.assertEqual(r.outputs['statistic'].shape,x.shape)
            if method=='bootstrap':np.testing.assert_array_equal(r.outputs['native_status'],1)
            else:np.testing.assert_array_equal(r.outputs['native_status'],0)

    def test_original_native_resampling_programs(self):
        # Keep every original assertion; narrow umbrella imports only in build copies.
        for name in ('test_resampling','test_resampling_inference'):
            text=(base.ROOT/'test'/(name+'.f90')).read_text()
            text=text.replace('use scifort_stats, only : dp, mean',
                'use scifort_kinds, only : dp\n    use scifort_descriptive, only : mean')
            text=text.replace('use scifort_stats, only : bootstrap_percentile, bootstrap_result, dp, &',
                'use scifort_kinds, only : dp\n    use scifort_resampling, only : bootstrap_percentile, bootstrap_result, &')
            text=text.replace('use scifort_stats, only : bootstrap, bootstrap_result, dp, monte_carlo_test, &',
                'use scifort_kinds, only : dp\n    use scifort_resampling, only : bootstrap, bootstrap_result, monte_carlo_test, &')
            source=self.folder/(name+'.f90');source.write_text(text)
            extra=[]
            if name.endswith('inference'):
                reference=self.folder/'resampling_inference_reference.f90'
                reference.write_text((base.ROOT/'test/resampling_inference_reference.f90').read_text().replace(
                    'use scifort_stats, only : dp','use scifort_kinds, only : dp'))
                extra=[reference]
            exe=self.folder/(name+'.exe')
            base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,*extra,
                      source,self.path,'-o',exe],cwd=self.folder)
            self.assertIn('passed',base.run([exe],env=self.environment).lower())


del _EDFTests
if __name__=='__main__':unittest.main()
