# SPDX-License-Identifier: MIT
"""High-level mixed callbacks reuse generated transport and native helper algorithms."""
import hashlib
import json
import shutil
from types import SimpleNamespace
import unittest

import numpy as np
from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.resampling import Resampling
from scifort.random import RandomState


class SimulationFacadeTests(unittest.TestCase):
    roots=(*_Fixture.roots,'src/c_api/generated/resampling_generated.f90',
           'src/c_api/generated/resampling_callbacks_generated.f90',
           'src/c_api/generated/resampling_simulation_generated.f90',
           'src/c_api/generated/resampling_helpers_generated.f90')
    setup_fixture=staticmethod(_Fixture.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.helpers=_generated.Resampling_helpers(cls.library)
        cls.resampling=Resampling(_generated.Resampling_slices(cls.library),
            _generated.Resampling_callbacks(cls.library),
            _generated.Resampling_simulation_callbacks(cls.library),cls.helpers)

    def stream(self,seed=91):return RandomState(SimpleNamespace(_library=self.library),seed)

    def draw(self,family):
        code={'norm':0,'expon':1,'uniform':2}[family]
        def generate(state,size,loc=0.,scale=1.):
            result=self.helpers.generate(state,generator_code=code,loc=loc,scale=scale,n_samples=size)
            self.assertEqual(result.status,0)
            return result.outputs['samples']
        return generate

    def statistic(self,name,two=False):
        code={'mean':0,'median':1,'std':2,'var':3}[name]
        def one(x):return self.helpers.statistic(x,statistic_code=code).outputs['value']
        return (lambda x,y:one(x)-one(y)) if two else one

    def same(self,actual,expected):
        self.assertEqual(actual.status,expected.status)
        self.assertEqual(set(actual.outputs),set(expected.outputs))
        for key,value in actual.outputs.items():
            np.testing.assert_allclose(value,expected.outputs[key],rtol=3e-12,atol=3e-14,equal_nan=True,
                                       err_msg=key)

    def test_monte_carlo_all_builtin_custom_mixtures_and_replay(self):
        x=np.array([.2,.5,.9,1.1]);y=np.array([.1,.3,.8])
        for two in (False,True):
            for family in ('norm','expon','uniform'):
                names=(family,'uniform') if two else family
                data=(x,y) if two else x
                args=((.2,1.3),(-.4,.8)) if two else (.2,1.3)
                variants=((self.draw(family),'uniform'),(family,self.draw('uniform')),
                          (self.draw(family),self.draw('uniform'))) if two else (self.draw(family),)
                for statistic in ('mean','median','std','var'):
                    for alternative in ('two-sided','less','greater'):
                        before=self.stream()
                        expected=self.resampling.monte_carlo_test(data,names,statistic,state=before,
                            args=args,n_resamples=7,alternative=alternative)
                        cases=[(names,self.statistic(statistic,two))]
                        cases.extend((g,statistic) for g in variants)
                        for generators,function in cases:
                            state=self.stream()
                            actual=self.resampling.monte_carlo_test(data,generators,function,state=state,
                                args=args,n_resamples=7,alternative=alternative)
                            self.same(actual,expected)
                            np.testing.assert_array_equal(state.state,before.state)

    def test_monte_carlo_args_axes_nan_rules_and_outputs(self):
        seen=[]
        def generator(state,size,shift):seen.append(size);return state.uniform(size)+shift
        for rank in range(1,16):
            shape=(4,) if rank==1 else (4,)+(1,)*(rank-2)+(2,)
            x=np.arange(np.prod(shape),dtype=float).reshape(shape)/10
            result=self.resampling.monte_carlo_test(x,generator,np.mean,state=self.stream(),
                args=(.3,),n_resamples=3,axis=0,keepdims=True)
            self.assertEqual(result.outputs['statistic'].shape,(1,)+shape[1:])
            np.testing.assert_allclose(result.outputs['statistic'],np.mean(x,axis=0,keepdims=True))
        x=np.array([[.2,.4],[np.nan,.5],[.8,.9]])
        a,b=self.stream(),self.stream()
        result=self.resampling.monte_carlo_test(x,generator,'mean',state=a,args=(0.,),
            n_resamples=5,nan_policy='omit',axis=0)
        for i in range(2):
            sample=x[:,i];sample=sample[~np.isnan(sample)]
            expected=self.resampling.monte_carlo_test(sample,'uniform','mean',state=b,n_resamples=5)
            for key,value in result.outputs.items():
                np.testing.assert_allclose(value[i],expected.outputs[key],equal_nan=True)
        np.testing.assert_array_equal(a.state,b.state)
        output={k:np.empty_like(v,order="F") for k,v in result.outputs.items()}
        actual=self.resampling.monte_carlo_test(x,generator,'mean',state=self.stream(),args=(0.,),
            n_resamples=5,nan_policy='omit',out=output)
        for key in output:self.assertIs(actual.outputs[key],output[key])
        self.same(actual,result)
        state=self.stream();before=state.state
        with self.assertRaises(ValueError):
            self.resampling.monte_carlo_test(x,generator,state=state,args=(0.,),nan_policy='raise')
        np.testing.assert_array_equal(state.state,before)

    def test_power_mixed_generators_native_tests_and_parameter_grids(self):
        for two in (False,True):
            for family in ('norm','expon','uniform'):
                for test in (('ttest_ind','welch','ttest_rel') if two else ('ttest_1samp',)):
                    n=(5,5) if two else 5
                    generators=(family,'uniform') if two else family
                    variants=((self.draw(family),'uniform'),(family,self.draw('uniform')),
                              (self.draw(family),self.draw('uniform'))) if two else (self.draw(family),)
                    for alternative in ('two-sided','less','greater'):
                        common=dict(n_observations=n,test=test,n_resamples=5,alternative=alternative,
                                    loc=np.array([0.,.5]),scale=np.array([1.,1.2]),loc_y=.1,scale_y=.8)
                        reference_state=self.stream()
                        reference=self.resampling.power(generators,state=reference_state,**common)
                        for rvs in variants:
                            state=self.stream()
                            actual=self.resampling.power(rvs,state=state,**common)
                            self.same(actual,reference)
                            np.testing.assert_array_equal(state.state,reference_state.state)
        # Built-in generators with a caller p-value function use the callback route too.
        for two in (False,True):
            def one(x):return self.helpers.pvalue_one(x,popmean=.2,alternative_code=2).outputs['value']
            def pair(x,y):return self.helpers.pvalue_two(x,y,test_code=1,alternative_code=2).outputs['value']
            common=dict(n_observations=(4,6) if two else 4,n_resamples=7,loc=[0.,1.],
                        popmean=.2,alternative='greater')
            a,b=self.stream(),self.stream()
            rvs=('norm','uniform') if two else 'norm'
            self.same(self.resampling.power(rvs,test=pair if two else one,state=a,**common),
                      self.resampling.power(rvs,test='welch' if two else None,state=b,**common))
            np.testing.assert_array_equal(a.state,b.state)

    def test_multiple_axes_alias_checks_and_probability_endpoints(self):
        x=np.arange(12.,dtype=float).reshape(3,1,4)
        y=np.arange(20.,dtype=float).reshape(2,5,2)
        def uniform(stream,size,shift=0.):return stream.uniform(size)+shift
        result=self.resampling.monte_carlo_test((x,y),(uniform,'uniform'),
            lambda a,b:np.mean(a)-np.mean(b),args=((.1,),()),axis=(0,2),
            state=self.stream(),n_resamples=3)
        np.testing.assert_allclose(result.outputs['statistic'],
            np.mean(x,axis=(0,2))-np.mean(y,axis=(0,2)))
        shared=np.empty(3,dtype=float)
        output={k:np.empty_like(v,order='F') for k,v in
            self.resampling.monte_carlo_test([.1,.3],uniform,state=self.stream(),n_resamples=3).outputs.items()}
        output['null_distribution']=shared
        state=self.stream();before=state.state
        with self.assertRaises(ValueError):
            self.resampling.monte_carlo_test([.1,.3],uniform,args=(shared,),state=state,
                                             n_resamples=3,out=output)
        np.testing.assert_array_equal(state.state,before)
        for alpha in (0.,1.):
            result=self.resampling.power(uniform,n_observations=[1,2],test=lambda x:.5,
                state=self.stream(),significance=alpha,n_resamples=3)
            np.testing.assert_array_equal(result.outputs['power'],alpha)
        empty=self.stream();empty._state[:]=0
        with self.assertRaises(ValueError):
            self.resampling.power('uniform',n_observations=np.array([],dtype=np.intc),
                test=lambda x:.1,state=empty,n_resamples=3)

    def test_power_sample_size_grids_singletons_and_early_native_failure(self):
        calls=[]
        def generator(state,size):calls.append(size);return state.uniform(size)
        n=np.array([[1],[3]],dtype=np.intc)
        a,b=self.stream(),self.stream()
        result=self.resampling.power((generator,'uniform'),n_observations=(n,[2,4,5]),
            loc=np.array([0.,1.,2.]),test=lambda x,y:np.mean(x)-np.mean(y),state=a,n_resamples=3,
            significance=.5)
        self.assertEqual(result.outputs['power'].shape,(2,3))
        for j in range(3):
            for i in range(2):
                expected=self.resampling.power((generator,'uniform'),n_observations=(int(n[i,0]),[2,4,5][j]),
                    loc=float(j),test=lambda x,y:np.mean(x)-np.mean(y),state=b,n_resamples=3,significance=.5)
                for key,value in result.outputs.items():
                    np.testing.assert_allclose(value[i,j],expected.outputs[key])
        np.testing.assert_array_equal(a.state,b.state)
        # A native numerical failure can stop a grid cell before all requested experiments.
        # The following cell must still receive its own parameters and sample size.
        a=self.stream();seen=[]
        def record(state,size):seen.append(size);return state.uniform(size)
        r=self.resampling.power(record,n_observations=[1,3],test=lambda x:np.nan if x.size==1 else .1,
                                state=a,n_resamples=4,significance=.5)
        np.testing.assert_array_equal(r.outputs['count'],[0,4])
        np.testing.assert_array_equal(seen,[1,3,3,3,3])
        np.testing.assert_array_equal(r.outputs['power'][1],1.)
        empty=self.resampling.power('uniform',n_observations=np.array([],dtype=np.intc),
                                     state=self.stream(),test=lambda x:.1,n_resamples=3)
        self.assertEqual(empty.outputs['pvalues'].shape,(0,3))

    def test_callback_failures_roll_back_entire_grid_and_output_buffers(self):
        class Failure(BaseException):pass
        error=Failure('second grid cell')
        state=self.stream();before=state.state;calls=[]
        def generator(stream,size):
            calls.append(size);values=stream.uniform(size)
            if len(calls)==4:raise error
            return values
        reference=self.resampling.power('uniform',n_observations=[2,3],state=self.stream(),
                                         test=lambda x:.1,n_resamples=3)
        buffers={k:np.full_like(v,-99,order="F") for k,v in reference.outputs.items()}
        with self.assertRaises(Failure) as raised:
            self.resampling.power(generator,n_observations=[2,3],state=state,test=lambda x:.1,
                                  n_resamples=3,out=buffers)
        self.assertIs(raised.exception,error)
        np.testing.assert_array_equal(state.state,before)
        for array in buffers.values():np.testing.assert_array_equal(array,-99)
        for broken in (lambda s,n:np.ones((n,1)),lambda s,n:np.ones(n,dtype=complex),lambda s,n:None):
            with self.assertRaises((ValueError,TypeError)):
                self.resampling.monte_carlo_test([.1,.3],broken,state=state,n_resamples=3)
            np.testing.assert_array_equal(state.state,before)
        for broken in (lambda x:[],lambda x:complex(1,1)):
            with self.assertRaises((ValueError,TypeError)):
                self.resampling.power('uniform',n_observations=[2,3],state=state,test=broken,n_resamples=3)
            np.testing.assert_array_equal(state.state,before)
        self.assertEqual(self.resampling.power('uniform',n_observations=3,state=state,
                                              test=lambda x:.1,n_resamples=3).status,0)

    def test_validation_owner_guards_and_retained_callback_state(self):
        a=self.stream();before=a.state;retained=[]
        def keep(stream,size):retained.append(stream);return stream.uniform(size)
        self.resampling.power(keep,n_observations=2,test=lambda x:.2,state=a,n_resamples=2)
        snapshot=a.state;retained[0].uniform(3);np.testing.assert_array_equal(a.state,snapshot)
        def reuse(stream,size):return a.uniform(size)
        with self.assertRaises(RuntimeError):
            self.resampling.power(reuse,n_observations=2,test=lambda x:.2,state=a,n_resamples=2)
        np.testing.assert_array_equal(a.state,snapshot)
        def nested(stream,size):
            self.assertEqual(self.resampling.power('uniform',n_observations=2,state=self.stream(),
                                                   test=lambda x:.1,n_resamples=2).status,0)
            return stream.uniform(size)
        self.assertEqual(self.resampling.power(nested,n_observations=2,state=a,test=lambda x:.1,
                                              n_resamples=2).status,0)
        for options in (dict(n_observations=[1.5]),dict(n_observations=[True]),
                        dict(n_observations=[-1]),dict(scale=[1.,0.]),dict(significance=2.),
                        dict(alternative='invalid')):
            args=dict(n_observations=[2,3],test=lambda x:.1,state=a,n_resamples=2);args.update(options)
            current=a.state
            with self.assertRaises((ValueError,TypeError)):self.resampling.power('uniform',**args)
            np.testing.assert_array_equal(a.state,current)
        from concurrent.futures import ThreadPoolExecutor
        def run(seed):
            return self.resampling.power(keep,n_observations=[2,3],test=lambda x:.2,
                                         state=self.stream(seed),n_resamples=2).status
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(v==0 for v in pool.map(run,range(8))))

    def test_c_cpp_native_helpers_and_guard_contracts(self):
        build=json.loads((self.folder/'build.json').read_text())
        objects=[self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            obj=self.folder/(compiler+'_resampling_helpers.o')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                '-c',base.ROOT/'bindings/cabi_config/tests/fixtures/resampling_helpers_client.c',
                '-o',obj],cwd=self.folder)
            exe=self.folder/(compiler+'_resampling_helpers.exe')
            base.run([self.compiler,obj,*objects,'-o',exe],cwd=self.folder)
            base.run([exe],cwd=self.folder)


del _Fixture
