# SPDX-License-Identifier: MIT
"""Generated scalar-CDF callbacks: native agreement, SciPy references and error contracts."""
import hashlib
import json
import math
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import stats
from test_hypothesis_extended_c_api import ExtendedTests as _Fixture
import test_hypothesis_c_api as base
from scifort import _generated
from scifort.hypothesis import Hypothesis


class CDFCallbackTests(unittest.TestCase):
    roots=(*_Fixture.roots,'src/c_api/generated/hypothesis_cdf_generated.f90')
    setup_fixture=staticmethod(_Fixture.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.callbacks=_generated.Hypothesis_cdf_callbacks(cls.library)
        cls.api=Hypothesis(_generated.Hypothesis_slices(cls.library),cls.callbacks)

    def compare(self,actual,reference):
        self.assertEqual(actual.status,0)
        for key,value in actual.outputs.items():
            np.testing.assert_allclose(value,getattr(reference,key),rtol=5e-11,atol=4e-13,
                                       equal_nan=True,err_msg=key)

    def test_scipy_references_all_ks_methods_tails_and_native_generic(self):
        x=np.array([-.6,-.2,.1,.4,.9,1.2,1.8])
        for distribution,args in ((stats.logistic,(.2,1.1)),(stats.cauchy,(-.1,.8)),
                                  (stats.beta,(2.,1.,-1.,3.))):
            for operation in ('ks_1samp','kstest'):
                for method in ('auto','exact','approx','asymp'):
                    for alternative in ('two-sided','less','greater'):
                        actual=getattr(self.api,operation)(x,distribution.cdf,args=args,
                            method=method,alternative=alternative)
                        expected=stats.ks_1samp(x,distribution.cdf,args=args,method=method,
                                               alternative=alternative)
                        self.compare(actual,expected)
            self.compare(self.api.cramervonmises(x,distribution.cdf,args=args),
                         stats.cramervonmises(x,distribution.cdf,args=args))

    def test_builtin_and_generic_dispatch_replay(self):
        x=np.array([.2,.4,.6,.9]);y=np.array([.1,.3,.5,.8,.9])
        for family in ('norm','expon','uniform'):
            a=self.api.kstest(x,family,args=(.1,1.2))
            b=self.api.ks_1samp(x,family,args=(.1,1.2))
            for key in a.outputs:np.testing.assert_array_equal(a.outputs[key],b.outputs[key])
        for alternative in ('two-sided','less','greater'):
            a=self.api.kstest(x,y,alternative=alternative,method='exact')
            b=self.api.ks_2samp(x,y,alternative=alternative,method='exact')
            for key in a.outputs:np.testing.assert_array_equal(a.outputs[key],b.outputs[key])
        with self.assertRaises(ValueError):self.api.kstest(x,y,args=(.1,))
        with self.assertRaises(TypeError):self.api.kstest('norm',stats.norm.cdf)
        legacy=Hypothesis(_generated.Hypothesis_slices(self.library))
        with self.assertRaises(RuntimeError):legacy.ks_1samp(x,lambda v:v)

    def test_axes_batches_sorted_callback_order_and_parameters(self):
        points=[]
        def reference(x,offset,scale,power):
            self.assertIs(type(x),float);points.append(x)
            return float(np.clip((x-offset)/scale,0,1)**power)
        for rank in range(1,16):
            shape=(4,) if rank==1 else (4,)+(1,)*(rank-2)+(2,)
            x=(np.arange(np.prod(shape),dtype=float).reshape(shape)+.2)/(np.prod(shape)+1)
            for operation in ('ks_1samp','kstest','cramervonmises'):
                actual=getattr(self.api,operation)(x,reference,args=(0.,1.,2.),axis=0,keepdims=True)
                self.assertEqual(actual.outputs['statistic'].shape,(1,)+shape[1:])
                for column in range(math.prod(shape[1:])):
                    sample=x.reshape((4,-1))[:,column]
                    fn=lambda v:np.clip(v,0,1)**2
                    expected=(stats.cramervonmises(sample,fn) if operation=='cramervonmises'
                              else stats.ks_1samp(sample,fn))
                    for key,value in actual.outputs.items():
                        np.testing.assert_allclose(value.reshape(-1)[column],getattr(expected,key),
                                                   rtol=5e-11,atol=4e-13)
        points.clear();x=np.array([[.7,.8],[.1,.4],[.3,.2]])
        self.api.ks_1samp(x,reference,args=(0.,1.,2.),axis=0)
        np.testing.assert_array_equal(points,[.1,.3,.7,.2,.4,.8])
        x=np.arange(24.,dtype=float).reshape(3,2,4)/25
        result=self.api.kstest(x,stats.uniform.cdf,axis=(0,2),keepdims=True)
        self.assertEqual(result.outputs['pvalue'].shape,(1,2,1))
        for column in range(2):
            expected=stats.ks_1samp(x[:,column,:].ravel(),stats.uniform.cdf)
            np.testing.assert_allclose(result.outputs['pvalue'][0,column,0],expected.pvalue,
                                       rtol=5e-11,atol=4e-13)

    def test_nan_empty_infinite_observations_and_cdf_range_behavior(self):
        for operation in ('ks_1samp','kstest','cramervonmises'):
            calls=[]
            def cdf(x):calls.append(x);return x*x
            x=np.array([[.1,.3],[np.nan,.4],[.7,.8]])
            actual=getattr(self.api,operation)(x,cdf,nan_policy='omit')
            for j in range(2):
                sample=x[:,j];sample=sample[~np.isnan(sample)]
                expected=getattr(self.api,operation)(sample,cdf)
                for key,value in actual.outputs.items():
                    np.testing.assert_allclose(value[j],expected.outputs[key],equal_nan=True)
            calls.clear()
            with self.assertRaises(ValueError):getattr(self.api,operation)(x,cdf,nan_policy='raise')
            self.assertEqual(calls,[])
            for sample in ([.1,np.nan,.7],[.1,np.inf,.7],[],[np.nan,np.nan]):
                calls.clear();r=getattr(self.api,operation)(sample,cdf)
                self.assertTrue(np.isnan(r.outputs['statistic']));self.assertEqual(calls,[])
            r=getattr(self.api,operation)(np.empty((3,0)),cdf)
            self.assertEqual(r.outputs['pvalue'].shape,(0,))
            for invalid in (np.nan,np.inf,-np.inf):
                r=getattr(self.api,operation)([.1,.3,.7],lambda x:invalid)
                self.assertTrue(np.isnan(r.outputs['pvalue']))
        # Preserve the documented native difference: KS clips finite CDF values; CVM does not.
        x=np.array([.1,.3,.7]);r=self.api.ks_1samp(x,lambda x:2.)
        self.assertEqual(r.outputs['statistic'],1.)
        self.assertEqual(r.outputs['statistic_sign'],-1)
        r=self.api.cramervonmises(x,lambda x:2.)
        expected=1/(12*len(x))+np.sum(((2*np.arange(1,4)-1)/(2*len(x))-2)**2)
        np.testing.assert_allclose(r.outputs['statistic'],expected,rtol=0,atol=2e-15)

    def test_exceptions_alias_checks_bad_results_and_output_rollback(self):
        class Failure(BaseException):pass
        error=Failure('later observation');calls=[]
        for operation in ('ks_1samp','kstest','cramervonmises'):
            x=np.array([[.1,.2],[.3,.4],[.7,.8]],order='F')
            baseline=getattr(self.api,operation)(x,lambda v:v*v)
            out={k:np.full_like(v,-99,order='F') for k,v in baseline.outputs.items()}
            calls.clear()
            def broken(v):
                calls.append(v)
                if len(calls)==5:raise error
                return v*v
            with self.assertRaises(Failure) as raised:getattr(self.api,operation)(x,broken,out=out)
            self.assertIs(raised.exception,error);self.assertEqual(len(calls),5)
            for value in out.values():np.testing.assert_array_equal(value,-99)
            for bad in (lambda v:[],lambda v:complex(v,1),lambda v:'bad'):
                with self.assertRaises(TypeError):getattr(self.api,operation)(x,bad,out=out)
                for value in out.values():np.testing.assert_array_equal(value,-99)
            actual=getattr(self.api,operation)(x,lambda v:v*v,out=out)
            for key,value in actual.outputs.items():
                self.assertIs(value,out[key]);np.testing.assert_array_equal(value,baseline.outputs[key])
            param=np.array(.2);scalar=getattr(self.api,operation)([.1,.3,.7],lambda x,a:x+a,args=(param,))
            buffers={k:np.empty_like(v,order='F') for k,v in scalar.outputs.items()}
            buffers['statistic']=param
            with self.assertRaises(ValueError):
                getattr(self.api,operation)([.1,.3,.7],lambda x,a:x+a,args=(param,),out=buffers)
        with self.assertRaises(ValueError):self.api.ks_1samp([.1,.3],lambda v:v,args=None)

    def test_reentry_independent_concurrency_and_recovery(self):
        for operation in ('ks_1samp','kstest','cramervonmises'):
            def nested(x):
                result=getattr(self.api,operation)([.1,.3],lambda v:v*v)
                self.assertEqual(result.status,0)
                return x*x
            r=getattr(self.api,operation)([.1,.3,.7],nested)
            ref=getattr(self.api,operation)([.1,.3,.7],lambda v:v*v)
            for key,value in r.outputs.items():np.testing.assert_array_equal(value,ref.outputs[key])
        def worker(i):
            return self.api.ks_1samp([.1,.3,.7],lambda v:np.clip(v+i/100,0,1)).outputs['statistic']
        with ThreadPoolExecutor(max_workers=4) as pool:actual=list(pool.map(worker,range(16)))
        np.testing.assert_array_equal(actual,[worker(i) for i in range(16)])

    def test_native_c_cpp_agreement_and_headers(self):
        build=json.loads((self.folder/'build.json').read_text())
        objects=[self.folder/(hashlib.sha256(s.encode()).hexdigest()[:16]+'.o') for s in build['sources']]
        exe=self.folder/'hypothesis_cdf_native.exe'
        base.run([self.compiler,*self.flags,*objects,base.ROOT/'test/test_hypothesis_cdf_c_api.f90',
                  '-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],cwd=self.folder))
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            obj=self.folder/(compiler+'_cdf.o')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                '-c',base.ROOT/'bindings/cabi_config/tests/fixtures/hypothesis_cdf_client.c',
                '-o',obj],cwd=self.folder)
            exe=self.folder/(compiler+'_cdf.exe')
            base.run([self.compiler,obj,*objects,'-o',exe],cwd=self.folder);base.run([exe],cwd=self.folder)


del _Fixture
