# SPDX-License-Identifier: MIT
"""Generated stateful simulation callbacks: native replay and transactional errors."""
import hashlib
import json
import shutil
from types import SimpleNamespace
import unittest

import numpy as np
from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
import test_resampling_c_api as original
from scifort import _generated
from scifort.random import RandomState


class SimulationCallbackTests(unittest.TestCase):
    roots = (*_Fixture.roots, 'src/c_api/generated/resampling_generated.f90',
             'src/c_api/generated/resampling_simulation_generated.f90')
    setup_fixture = staticmethod(_Fixture.setUpClass.__func__)
    test_original_native_resampling_programs = original.ResamplingTests.test_original_native_resampling_programs

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw = _generated.Resampling_simulation_callbacks(cls.library)
        cls.builtin = _generated.Resampling_slices(cls.library)

    def stream(self, seed=77):
        return RandomState(SimpleNamespace(_library=self.library), seed)

    def generator(self, serialized, values):
        # Project integration converts transport arrays to the existing explicit-state API.
        stream = self.stream()
        stream.set_state(serialized)
        values[:] = stream.uniform(values.size)
        serialized[:] = stream.state

    def invoke(self, operation, state=None, generator=None, statistic=np.mean, **kwargs):
        two = operation.endswith('two')
        options = dict(state=self.stream() if state is None else state,
                       rvs=self.generator if generator is None else generator, n_resamples=11)
        if two:
            options['rvs_y'] = self.generator
        if operation.startswith('monte'):
            options.update(x=np.array([[.2],[.5],[.7]]), nan_policy=0, alternative_code=0,
                           stat_func=statistic)
            if two:
                options['y'] = np.array([[.4],[.8]])
        else:
            options.update(n_observations=[3], significance=.5, test_func=statistic)
            if two:
                options['n_observations_y'] = [2]
        options.update(kwargs)
        return getattr(self.raw, operation)(**options)

    def test_replay_sample_sizes_and_pvalues(self):
        for operation in ('monte_carlo_one','monte_carlo_two','power_one','power_two'):
            two = operation.endswith('two')
            function = (lambda x,y: np.mean(x)-np.mean(y)) if two else np.mean
            a,b = self.stream(),self.stream()
            actual = self.invoke(operation, a, statistic=function)
            draws = []
            for i in range(11):
                x = b.uniform(3)
                draws.append(function(x,b.uniform(2)) if two else function(x))
            self.assertEqual(actual.status,0)
            np.testing.assert_array_equal(a.state,b.state)
            np.testing.assert_array_equal(actual.outputs['distribution'][:,0],draws)
            np.testing.assert_array_equal(actual.outputs['count'],11)
            np.testing.assert_array_equal(actual.outputs['native_status'],0)
            if operation.startswith('power'):
                self.assertEqual(actual.outputs['power'][0], np.mean(np.asarray(draws)<.5))
            else:
                observed = function(np.array([.2,.5,.7]), np.array([.4,.8])) if two else function(np.array([.2,.5,.7]))
                tolerance = abs(100*np.finfo(float).eps*observed)
                less = (1+np.count_nonzero(np.asarray(draws)<=observed+tolerance))/12
                greater = (1+np.count_nonzero(np.asarray(draws)>=observed-tolerance))/12
                self.assertEqual(actual.outputs['statistic'][0],observed)
                self.assertEqual(actual.outputs['pvalue'][0], min(1,2*min(less,greater)))

    def test_batches_nan_selection_and_native_numerical_errors(self):
        x=np.array([[.2,.3],[np.nan,.7],[.8,.9]],order='F')
        a,b=self.stream(),self.stream()
        result=self.invoke('monte_carlo_one',a,x=x,nan_policy=1)
        for column in range(2):
            sample=x[:,column];sample=sample[~np.isnan(sample)]
            reference=self.invoke('monte_carlo_one',b,x=sample[:,None])
            for name,value in result.outputs.items():
                np.testing.assert_array_equal(value[...,column],reference.outputs[name][...,0])
        np.testing.assert_array_equal(a.state,b.state)
        a,b=self.stream(),self.stream()
        result=self.invoke('power_two',a,statistic=lambda x,y:np.mean(x)-np.mean(y),
                           n_observations=[1,4],n_observations_y=[2,3])
        for column,(nx,ny) in enumerate(((1,2),(4,3))):
            ref=self.invoke('power_two',b,statistic=lambda x,y:np.mean(x)-np.mean(y),
                            n_observations=[nx],n_observations_y=[ny])
            for name,value in result.outputs.items():
                np.testing.assert_array_equal(value[...,column],ref.outputs[name][...,0])
        np.testing.assert_array_equal(a.state,b.state)
        for operation in ('monte_carlo_one','power_one'):
            a=self.stream();before=a.state
            r=self.invoke(operation,a,statistic=lambda x:np.nan)
            self.assertEqual(r.status,0)
            self.assertEqual(r.outputs['count'][0],0)
            self.assertEqual(r.outputs['native_status'][0],1)
            self.assertTrue(np.isnan(r.outputs['distribution']).all())
            if operation.startswith('monte'):
                np.testing.assert_array_equal(a.state,before)
            else:
                self.assertFalse(np.array_equal(a.state,before))
        r=self.invoke('monte_carlo_one',x=np.empty((0,2)))
        np.testing.assert_array_equal(r.outputs['count'],0)
        r=self.invoke('power_one',n_observations=np.array([],dtype=np.intc))
        self.assertEqual(r.outputs['distribution'].shape,(11,0))

    def test_late_exception_and_invalid_codec_preserve_all_buffers(self):
        for operation in ('monte_carlo_one','monte_carlo_two','power_one','power_two'):
            function=(lambda x,y:np.mean(x)-np.mean(y)) if operation.endswith('two') else np.mean
            baseline=self.invoke(operation,statistic=function)
            outputs={name:np.full_like(value,-99) for name,value in baseline.outputs.items()}
            a=self.stream();before=a.state;calls=[]
            class Failure(BaseException):pass
            error=Failure('late sample failure')
            def broken(state,values):
                self.generator(state,values);calls.append(1)
                if len(calls)==3:raise error
            with self.assertRaises(Failure) as raised:
                self.invoke(operation,a,broken,function,out=outputs)
            self.assertIs(raised.exception,error)
            self.assertEqual(len(calls),3)
            np.testing.assert_array_equal(a.state,before)
            for value in outputs.values():np.testing.assert_array_equal(value,-99)
            def invalid(state,values):state[:]=0
            r=self.invoke(operation,a,invalid,function,out=outputs)
            self.assertEqual(r.status,5)
            np.testing.assert_array_equal(a.state,before)
            for value in outputs.values():np.testing.assert_array_equal(value,-99)
            self.assertEqual(self.invoke(operation,a,statistic=function).status,0)

    def test_guards_reentry_and_independent_concurrency(self):
        from concurrent.futures import ThreadPoolExecutor
        a=self.stream();before=a.state
        r=self.invoke('monte_carlo_one',a,x=np.array([[np.nan]]),nan_policy=2)
        self.assertEqual(r.status,2);np.testing.assert_array_equal(a.state,before)
        with self.assertRaises(ValueError):
            self.invoke('power_two',a,n_observations=[1,2],n_observations_y=[3],statistic=lambda x,y:0.)
        def recursive_generator(serialized,values):
            self.assertEqual(self.invoke('power_one',statistic=lambda x:.2).status,0)
            self.generator(serialized,values)
        self.assertEqual(self.invoke('power_one',generator=recursive_generator).status,0)
        def overlapping(serialized,values):a.uniform(1)
        with self.assertRaises(RuntimeError):self.invoke('power_one',a,overlapping)
        np.testing.assert_array_equal(a.state,before)
        with ThreadPoolExecutor(max_workers=4) as pool:
            results=list(pool.map(lambda seed:self.invoke('power_one',self.stream(seed)),range(8)))
        self.assertTrue(all(r.status==0 for r in results))

    def test_direct_native_agreement_and_c_cpp_clients(self):
        build=json.loads((self.folder/'build.json').read_text())
        objects=[self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        exe=self.folder/'resampling_simulation_native.exe'
        base.run([self.compiler,*self.flags,*objects,base.ROOT/'test/test_resampling_simulation_c_api.f90',
                  '-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],cwd=self.folder))
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            obj=self.folder/(compiler+'_simulation.o')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                '-c',base.ROOT/'bindings/cabi_config/tests/fixtures/resampling_simulation_client.c',
                '-o',obj],cwd=self.folder)
            exe=self.folder/(compiler+'_simulation.exe')
            base.run([self.compiler,obj,*objects,'-o',exe],cwd=self.folder)
            base.run([exe],cwd=self.folder)


del _Fixture
