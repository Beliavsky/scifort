# SPDX-License-Identifier: MIT
"""Custom PPF plots/PPCC: generated transport, native replay and retained named methods."""
import hashlib
import json
from pathlib import Path
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import stats
from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
import test_probability_plot_c_api as original
from scifort import _generated
from scifort.plots import ProbabilityPlots

X=np.array([.5,1.,1.7,2.8,4.4,6.3,8.9,12.4])


def power_ppf(probability,params):
    if not params.size:return probability
    if params[0]<=0:return float('nan')
    value=probability**(1/params[0])
    if params.size>=3:value*=params[2]
    if params.size>=2:value+=params[1]
    return value


class PPFCallbackTests(unittest.TestCase):
    roots=(*_Fixture.roots,'src/c_api/generated/probability_plot_generated.f90',
           'src/c_api/generated/probability_plot_callbacks_generated.f90')
    setup_fixture=staticmethod(_Fixture.setUpClass.__func__)
    plots=staticmethod(original.ProbabilityPlotTests.plots)
    test_named_probplots=original.ProbabilityPlotTests.test_all_named_probplots_and_fits
    test_named_grids=original.ProbabilityPlotTests.test_ppcc_and_normality_grids
    test_named_searches=original.ProbabilityPlotTests.test_ppcc_search
    test_named_invalid_paths=original.ProbabilityPlotTests.test_invalid_native_paths_return_status
    test_named_buffers=original.ProbabilityPlotTests.test_layouts_output_buffers_and_raw_c_guards
    test_named_native_programs=original.ProbabilityPlotTests.test_native_agreement_and_clients

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.named=_generated.Plots(cls.library)
        cls.raw=_generated.Plot_callbacks(cls.library)
        cls.api=ProbabilityPlots(cls.named,cls.raw)
        cls.builds=[(cls.path,dict(compiler_path=cls.compiler,flags=cls.flags,
                    dll_directories=[str(Path(cls.compiler).parent)]),None)]

    def test_custom_probplots_scipy_fits_and_parameters(self):
        for sample in (X,X[::-1],X.astype('>f8')):
            for params in ([],[2.],[2.,.5,1.2]):
                for fit in (0,1):
                    result=self.api.probplot(sample,params,ppf=power_ppf,fit=fit)
                    wanted=stats.probplot(sample,dist='powerlaw' if params else 'uniform',
                                           sparams=tuple(params),fit=bool(fit))
                    arrays=wanted[0] if fit else wanted
                    np.testing.assert_allclose(result.outputs['quantiles'],arrays[0],rtol=4e-14,atol=3e-15)
                    np.testing.assert_array_equal(result.outputs['ordered'],arrays[1])
                    self.assertEqual(result.status,0)
                    if fit:
                        for key,value in zip(('slope','intercept','r'),wanted[1]):
                            np.testing.assert_allclose(result.outputs[key],value,rtol=5e-14,atol=3e-14)
                    else:
                        for key in ('slope','intercept','r'):self.assertTrue(np.isnan(result.outputs[key]))
        for fit in (0,1):
            calls=[]
            def callback(p,a):calls.append(1);return p
            result=self.api.probplot([],[],ppf=callback,fit=fit)
            self.assertEqual(calls,[]);self.assertEqual(result.outputs['r'],0.)
        for sample in ([1.],[2.,2.],[1.,np.nan],[1.,np.inf]):
            result=self.api.probplot(sample,[],ppf=power_ppf)
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['r']))
            if sample == [2.,2.]:self.assertEqual(result.outputs['slope'],0.)

    def test_ppcc_grid_and_search_objective_quality(self):
        for g in (0,1,9):
            result=self.api.ppcc_plot(X,.5,5.,g=g,ppf=power_ppf)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['n_used'],g)
            grid=np.linspace(.5,5.,g)
            np.testing.assert_allclose(result.outputs['grid'],grid,rtol=0,atol=1e-15)
            for shape,correlation in zip(grid,result.outputs['correlations']):
                reference=stats.probplot(X,dist='powerlaw',sparams=(shape,))[1][2]
                np.testing.assert_allclose(correlation,reference,rtol=4e-14,atol=4e-14)
        for sample in ([],[1.],[1.,1.],[1.,np.nan],[1.,np.inf]):
            r=self.api.ppcc_plot(sample,.5,5.,g=3,ppf=power_ppf)
            self.assertEqual(r.status,0)
            if not sample:np.testing.assert_array_equal(r.outputs['correlations'],0.)
            else:self.assertTrue(np.isnan(r.outputs['correlations']).all())
        # Compare objective quality, since native and SciPy optimizers differ.
        for bracket in ([],[.5,1.],[.5,2.,5.]):
            r=self.api.ppcc_max(X,bracket,ppf=power_ppf)
            self.assertEqual(r.status,0)
            self.assertTrue(np.isfinite(r.outputs['shape']))
        sample=np.sqrt(stats.probplot(np.arange(1.,9.),dist='uniform',fit=False)[0])
        native=self.api.ppcc_max(sample,[.5,1.],ppf=power_ppf).outputs['shape']
        wanted=stats.ppcc_max(sample,brack=(.5,1.),dist='powerlaw')
        score=lambda a:stats.probplot(sample,dist='powerlaw',sparams=(a,))[1][2]
        self.assertLess(abs(score(native)-score(wanted)),3e-10)
        self.assertLess(abs(native-2.),2e-5)

    def test_parameter_copy_contract_and_named_facade_replay(self):
        saved=[]
        def callback(p,params):
            self.assertIs(type(p),float);self.assertFalse(params.flags.writeable)
            saved.append(params);return power_ppf(p,params)
        params=np.array([2.,.5,1.2]);before=params.copy()
        self.api.probplot(X,params,ppf=callback)
        np.testing.assert_array_equal(params,before);np.testing.assert_array_equal(saved[0],params)
        self.api.ppcc_plot(X,.5,5.,g=3,ppf=callback)
        self.assertTrue(all(a.size==1 for a in saved[len(X):]))
        np.testing.assert_array_equal(saved[len(X)],[.5])
        np.testing.assert_array_equal(saved[-1],[5.])
        for name,args in (('probplot',(X,[])),('ppcc_max',(X,[])),
                          ('ppcc_plot',(X,-.5,.5)),('boxcox_normplot',(X,-1.,2.)),
                          ('yeojohnson_normplot',(X,-1.,2.))):
            a=getattr(self.api,name)(*args);b=getattr(self.named,name)(*args)
            for key,value in a.outputs.items():np.testing.assert_array_equal(value,b.outputs[key])
        # Native custom callbacks override named-distribution selection entirely.
        self.assertEqual(self.api.probplot(X,[2.],distribution=-99,ppf=power_ppf).status,0)

    def test_invalid_calls_do_not_enter_terminating_native_paths(self):
        calls=[]
        def callback(p,params):calls.append(p);return p
        for sample,bracket in (([],[]),([1.],[]),([1.,1.],[]),([1.,np.nan],[]),
                ([1.,np.inf],[]),(X,[1.]),(X,[1.,0.]),(X,[0.,1.,.5]),
                (X,[0.,np.inf]),(X,[0.,1.,2.,3.])):
            self.assertEqual(self.api.ppcc_max(sample,bracket,ppf=callback).status,2)
        for lower,upper in ((1.,1.),(1.,0.),(np.nan,1.),(0.,np.inf)):
            self.assertEqual(self.api.ppcc_plot(X,lower,upper,ppf=callback).status,2)
        self.assertEqual(self.api.probplot(X,[],fit=2,ppf=callback).status,2)
        self.assertEqual(calls,[])
        for g in (-1,True,1.5,2**31):
            with self.assertRaises((TypeError,ValueError)):self.api.ppcc_plot(X,0.,1.,g=g,ppf=callback)
        with self.assertRaises(TypeError):self.api.probplot(X,[],ppf=1)
        # Nonfinite callback values follow native numerical behavior, not a new status policy.
        for value in (np.nan,np.inf):
            r=self.api.probplot(X,[],ppf=lambda p,a:value)
            self.assertEqual(r.status,0);self.assertTrue(np.isnan(r.outputs['r']))
        r=self.api.ppcc_max(X,[.5,1.,2.],ppf=lambda p,a:np.nan)
        self.assertEqual(r.status,0);self.assertTrue(np.isfinite(r.outputs['shape']))

    def test_callback_failures_preserve_arrays_and_bad_results(self):
        class Failure(BaseException):pass
        error=Failure('PPF failure');calls=[]
        def broken(p,a):
            calls.append(p)
            if len(calls)==4:raise error
            return power_ppf(p,a)
        for name,args in (('probplot',(X,[2.])),('ppcc_plot',(X,.5,5.)),('ppcc_max',(X,[.5,2.,5.]))):
            reference=getattr(self.api,name)(*args,ppf=power_ppf)
            out={key:np.full_like(value,-99) for key,value in reference.outputs.items() if isinstance(value,np.ndarray)}
            calls.clear()
            with self.assertRaises(Failure) as caught:getattr(self.api,name)(*args,ppf=broken,out=out)
            self.assertIs(caught.exception,error);self.assertEqual(len(calls),4)
            for value in out.values():np.testing.assert_array_equal(value,-99)
        for invalid in (lambda p,a:[],lambda p,a:complex(1,1),lambda p,a:'bad'):
            out=dict(quantiles=np.full(8,-99.),ordered=np.full(8,-99.))
            with self.assertRaises(TypeError):self.api.probplot(X,[2.],ppf=invalid,out=out)
            for value in out.values():np.testing.assert_array_equal(value,-99)
        def modify(p,a):a[0]=1.;return p
        with self.assertRaises(ValueError):self.api.probplot(X,[2.],ppf=modify)
        params=np.array([2.]*8)
        with self.assertRaises(ValueError):
            self.api.probplot(X,params,ppf=power_ppf,out=dict(quantiles=params))
        self.assertEqual(self.api.probplot(X,[2.],ppf=power_ppf).status,0)

    def test_nested_calls_and_concurrent_independent_contexts(self):
        def nested(p,params):
            self.assertEqual(self.api.probplot([1.,2.],[],ppf=lambda v,a:v).status,0)
            return power_ppf(p,params)
        self.assertEqual(self.api.probplot(X,[2.],ppf=nested).status,0)
        self.assertEqual(self.api.ppcc_plot(X,.5,3.,g=2,ppf=nested).status,0)
        # Reenter the complete PPCC search chain with an independent callback.
        once=[]
        def search(p,a):
            if not once:
                once.append(1)
                self.assertEqual(self.api.ppcc_max(X,[.5,2.,3.],ppf=power_ppf).status,0)
            return power_ppf(p,a)
        self.assertEqual(self.api.ppcc_max(X,[.5,2.,3.],ppf=search).status,0)
        def worker(i):return self.api.probplot(X,[float(i+1)],ppf=power_ppf).outputs['quantiles']
        with ThreadPoolExecutor(max_workers=4) as pool:actual=list(pool.map(worker,range(12)))
        for i,value in enumerate(actual):np.testing.assert_array_equal(value,worker(i))

    def test_native_c_cpp_callback_agreement_and_headers(self):
        build=json.loads((self.folder/'build.json').read_text())
        objects=[self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        exe=self.folder/'probability_plot_callbacks_native.exe'
        base.run([self.compiler,*self.flags,*objects,base.ROOT/'test/test_probability_plot_callbacks_c_api.f90',
                  '-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],cwd=self.folder))
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            obj=self.folder/(compiler+'_ppf.o')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                '-c',base.ROOT/'bindings/cabi_config/tests/fixtures/probability_plot_callbacks_client.c','-o',obj],cwd=self.folder)
            exe=self.folder/(compiler+'_ppf.exe')
            base.run([self.compiler,obj,*objects,'-o',exe],cwd=self.folder);base.run([exe],cwd=self.folder)


del _Fixture
