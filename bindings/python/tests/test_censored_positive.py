# SPDX-License-Identifier: MIT
"""Twenty-six positive-shape censored families, without new numerical algorithms."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import numpy as np
from scipy import stats
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import Scifort
import test_censored as helpers
from test_multivariate_t import run
ROOT=Path(__file__).resolve().parents[3]
FIXTURES={'erlang': ['a', 2.0], 'invgamma': ['a', 2.0], 'invgauss': ['mu_shape', 1.5], 'recipinvgauss': ['mu_shape', 1.5], 'dgamma': ['a', 2.0], 'dweibull': ['c', 1.7], 'loggamma': ['c', 2.0], 'gennorm': ['beta', 1.5], 'halfgennorm': ['beta', 1.5], 'laplace_asymmetric': ['kappa', 1.3], 'genlogistic': ['c', 1.4], 'gompertz': ['c', 1.2], 'invweibull': ['c', 1.8], 'weibull_max': ['c', 1.7], 'fatiguelife': ['c', 0.8], 'powerlaw': ['a', 1.7], 'fisk': ['c', 1.8], 'lomax': ['c', 1.2], 'pareto': ['b', 2.1], 'loglaplace': ['c', 1.4], 'kappa3': ['a', 1.5], 'exponpow': ['b', 1.6], 'powernorm': ['c', 1.4], 'genhalflogistic': ['c', 0.7], 'truncexpon': ['b', 1.3], 'bradford': ['c', 1.2]}


def sample(family,loc=0.,scale=1.,short=False):
    x=np.array([.2]) if short else np.array([.15,.3,.55])
    left=np.array([.1,.12]) if short else np.array([.1])
    right=np.array([.65,.7,.72]) if short else np.array([.65])
    bounds=np.array([[.3,.4]]) if short else np.array([[.2,.25],[.4,.5]])
    if family=='pareto':x,left,right,bounds=x+1,left+1,right+1,bounds+1
    if family=='weibull_max':x,left,right,bounds=-x,-right,-left,-bounds[:,::-1]
    return x*scale+loc,left*scale+loc,right*scale+loc,bounds*scale+loc


class CensoredPositiveShapeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):raise unittest.SkipTest('gfortran required')
        cls.builds=[]
        for checked in (True,False):
            path,meta=build(checked=checked)
            cls.builds.append((path,meta,Scifort(path,dll_directories=meta['dll_directories'])))

    def test_scipy_references_and_nnlf(self):
        for _,meta,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                for loc,scale,short in ((0.,1.,False),(-.3,1.4,True)):
                    value=(3. if family=='erlang' else 1.25*shape) if short else shape
                    x,left,right,bounds=sample(family,loc,scale,short)
                    ref=helpers.CensoredLikelihoodTests.reference(
                        getattr(stats,family)(value,loc=loc,scale=scale),x,left,right,bounds)
                    actual=getattr(api.censored,family+'_loglikelihood')(
                        x,left=left,right=right,interval=bounds,loc=loc,scale=scale,**{arg:value})
                    with self.subTest(family=family,short=short,checked='-fcheck=all' in meta['flags']):
                        np.testing.assert_allclose(actual,ref,rtol=3e-12,atol=3e-11)
                    nll=getattr(api.censored,family+'_nnlf')(
                        x,left=left,right=right,interval=bounds,loc=loc,scale=scale,**{arg:value})
                    self.assertEqual(nll,-actual)

    def test_empty_groups_equal_infinite_endpoints_and_aliases(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood');params={arg:shape}
                self.assertEqual(fn(**params),0.)
                self.assertEqual(fn([],interval=[],**params),0.)
                self.assertEqual(getattr(api.censored,family+'_nnlf')(**params),0.)
                x,left,right,bounds=sample(family)
                self.assertEqual(fn(x,**params),fn(interval=np.column_stack((x,x)),**params))
                intervals=np.concatenate((np.column_stack((np.full(left.size,-np.inf),left)),
                                          np.column_stack((right,np.full(right.size,np.inf)))))
                self.assertEqual(fn(left=left,right=right,**params),fn(interval=intervals,**params))
                store=np.repeat(x,2)[::2];store.flags.writeable=False
                matrix=np.repeat(bounds,2,axis=0)[::2];matrix.flags.writeable=False
                reference=helpers.CensoredLikelihoodTests.reference(
                    getattr(stats,family)(shape),store,store,store,matrix)
                actual=fn(store,left=store,right=store,interval=matrix,**params)
                np.testing.assert_allclose(actual,reference,rtol=3e-12,atol=3e-11)
                np.testing.assert_array_equal(store,x)

    def test_invalid_parameters_data_and_native_limits(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                params={arg:shape}
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method)
                    for key in (arg,'scale'):
                        for bad in (0.,-1.,np.nan,np.inf,-np.inf):
                            with self.assertRaises(ValueError):fn(**dict(params,**{key:bad}))
                    for bad in (np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(**params,loc=bad)
                    for group in ('uncensored','left','right'):
                        for bad in ([np.nan],[np.inf],[-np.inf],[[1.]],1.,[1j],['a']):
                            with self.assertRaises((ValueError,TypeError)):fn(**params,**{group:bad})
                    for bad in ([[2.,1.]],[[np.nan,2.]],[[1.,np.nan]],[[-np.inf,np.inf]],
                                [[np.inf,np.inf]],[[-np.inf,-np.inf]],[1.,2.],[[1.,2.,3.]],np.empty((0,1))):
                        with self.assertRaises((ValueError,TypeError)):fn(**params,interval=bad)
                low=getattr(api.censored_bridge,family+'_loglikelihood')
                with self.assertRaises(ValueError):low([],[],[],[.2],[.4,.5],**params)
                result=low([],[],[],[],[],**{arg:0.})
                self.assertEqual(result.status,2);self.assertTrue(np.isnan(result.outputs['value']))
            for family,arg,shape in (('genhalflogistic','c',.5),('truncexpon','b',2.),('bradford','c',1.),('powerlaw','a',1.)):
                fn=getattr(api.censored,family+'_loglikelihood')
                with self.assertRaises(ValueError):fn(**{arg:shape},loc=1.7e308,scale=1e308)
            for family,arg in (('genhalflogistic','c'),('truncexpon','b')):
                with self.assertRaises(ValueError):getattr(api.censored,family+'_loglikelihood')(**{arg:1.},loc=1e300,scale=1.)
            for family in ('gennorm','halfgennorm'):
                with self.assertRaises(ValueError):getattr(api.censored,family+'_loglikelihood')(beta=np.nextafter(0.,1.))
                # A finite reciprocal with an overflow flag is a valid native parameter set.
                self.assertEqual(getattr(api.censored,family+'_loglikelihood')(beta=1e-300),0.)
            self.assertEqual(api.censored.erlang_loglikelihood(a=.5),0.)

    def test_identities(self):
        for _,_,api in self.builds:
            x,left,right,bounds=sample('erlang');kw=dict(left=left,right=right,interval=bounds)
            pairs=((api.censored.erlang_loglikelihood(x,a=.5,**kw),api.censored.gamma_loglikelihood(x,a=.5,**kw)),
                   (api.censored.invgauss_loglikelihood(x,mu_shape=1.,**kw),api.censored.wald_loglikelihood(x,**kw)),
                   (api.censored.powerlaw_loglikelihood(x,a=1.,**kw),api.censored.uniform_loglikelihood(x,**kw)),
                   (api.censored.dgamma_loglikelihood(x,a=1.,**kw),api.censored.laplace_loglikelihood(x,**kw)),
                   (api.censored.dweibull_loglikelihood(x,c=1.,**kw),api.censored.laplace_loglikelihood(x,**kw)),
                   (api.censored.laplace_asymmetric_loglikelihood(x,kappa=1.,**kw),api.censored.laplace_loglikelihood(x,**kw)),
                   (api.censored.genlogistic_loglikelihood(x,c=1.,**kw),api.censored.logistic_loglikelihood(x,**kw)),
                   (api.censored.gennorm_loglikelihood(x,beta=1.,**kw),api.censored.laplace_loglikelihood(x,**kw)),
                   (api.censored.gennorm_loglikelihood(x,beta=2.,**kw),api.censored.normal_loglikelihood(x,scale=1/np.sqrt(2.),**kw)),
                   (api.censored.halfgennorm_loglikelihood(x,beta=2.,**kw),api.censored.halfnorm_loglikelihood(x,scale=1/np.sqrt(2.),**kw)),
                   (api.censored.invgamma_loglikelihood(x,a=1.,**kw),api.censored.invweibull_loglikelihood(x,c=1.,**kw)),
                   (api.censored.fisk_loglikelihood(x,c=1.,**kw),api.censored.lomax_loglikelihood(x,c=1.,**kw)))
            for a,b in pairs:self.assertAlmostEqual(a,b,delta=4e-12)
            a=api.censored.weibull_loglikelihood(x,c=1.7,**kw)
            b=api.censored.weibull_max_loglikelihood(-x,c=1.7,left=-right,right=-left,interval=-bounds[:,::-1])
            self.assertAlmostEqual(a,b,delta=4e-13)
            logs=np.log(x)
            actual=api.censored.loglaplace_loglikelihood(x,c=1.7,**kw)
            expected=api.censored.laplace_loglikelihood(logs,left=np.log(left),right=np.log(right),
                interval=np.log(bounds),scale=1/1.7)-float(np.sum(logs))
            self.assertAlmostEqual(actual,expected,delta=4e-13)

    def test_narrow_intervals_and_saved_tail_values(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                a=1.4 if family=='pareto' else (-.4 if family=='weibull_max' else .4)
                b=np.nextafter(a,np.inf)
                expected=float(getattr(stats,family).logpdf(a,shape)+np.log(b-a))
                actual=getattr(api.censored,family+'_loglikelihood')(interval=[[a,b]],**{arg:shape})
                with self.subTest(family=family):self.assertAlmostEqual(actual,expected,delta=4e-10)
            # Saved mpmath reference from test/test_censored_laplace_asymmetric.f90.
            actual=api.censored.laplace_asymmetric_loglikelihood([.5,1.2,2.5],kappa=1.7,
                left=[.3],right=[3.5],interval=[[1.1,1.4],[4.,4.4]],loc=.4,scale=1.3)
            self.assertAlmostEqual(actual,-23.31171335066417,delta=9e-14)
            # Heavy-tail probabilities close to one must retain their small logarithm.
            actual=api.censored.pareto_loglikelihood(interval=[[1.,1e100]],b=1.)
            np.testing.assert_allclose(actual,-1e-100,rtol=3e-14,atol=0.)

    def test_support_and_interval_monotonicity(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood');params={arg:shape}
                x,left,right,bounds=sample(family)
                first=bounds[0]
                a=fn(interval=[first],**params)
                b=fn(interval=[[first[0]-.01,first[1]+.01]],**params)
                self.assertLessEqual(a,b);self.assertLessEqual(b,0.)
                if family not in ('dgamma','dweibull','gennorm','laplace_asymmetric','loggamma','genlogistic','powernorm'):
                    outside=1. if family=='weibull_max' else (-1. if family!='pareto' else .5)
                    self.assertEqual(fn([outside],**params),-np.inf)
            self.assertEqual(api.censored.powerlaw_loglikelihood([0.],a=.5),np.inf)
            self.assertEqual(api.censored.powerlaw_loglikelihood([0.],a=2.),-np.inf)
            self.assertEqual(api.censored.dgamma_loglikelihood([0.],a=.5),np.inf)
            self.assertEqual(api.censored.weibull_max_loglikelihood([0.],c=.5),np.inf)

    def test_raw_c_contracts(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored_bridge._library,f'scifort_{family}_censored_{method}_f64')
                    fn.argtypes=[C.c_int]*4+[C.c_void_p]*5+[C.c_double]*3+[C.POINTER(C.c_double),C.POINTER(C.c_int)]
                    fn.restype=None
                    arrays=[np.array([v]) for v in (.3,.1,.65,.2,.4)]
                    pointers=[a.ctypes.data for a in arrays]
                    value=C.c_double(77.);status=C.c_int()
                    for index in range(4):
                        dims=[1]*4;dims[index]=-1
                        fn(*dims,*pointers,shape,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,1);self.assertEqual(value.value,77.)
                    for invalid in (0.,-1.,np.nan,np.inf):
                        fn(1,1,1,1,*pointers,invalid,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))
                    arrays[0][0]=np.nan
                    fn(1,1,1,1,*pointers,shape,0.,1.,C.byref(value),C.byref(status))
                    self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))

    def test_native_c_and_c_cpp_clients(self):
        for path,meta,api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder=Path(temporary);env=os.environ.copy()
                env['PATH']=str(path.parent)+os.pathsep+env.get('PATH','')
                flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe=folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_censored_positive_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                calls=[]
                for family,(arg,shape) in FIXTURES.items():
                    x=1.4 if family=='pareto' else (-.4 if family=='weibull_max' else .4)
                    expected=getattr(api.censored,family+'_loglikelihood')([x],**{arg:shape})
                    self.assertTrue(np.isfinite(expected),family)
                    calls.extend((f'x={x.hex()};',
                        f'scifort_{family}_censored_loglikelihood_f64(1,0,0,0,&x,&l,&r,&a,&b,{shape.hex()},0,1,&value,&status);',
                        f'if(status || fabs(value-({expected.hex()}))>2e-12) return 1;',
                        f'scifort_{family}_censored_nnlf_f64(1,0,0,0,&x,&l,&r,&a,&b,{shape.hex()},0,1,&nll,&status);',
                        'if(status || fabs(value+nll)>2e-12) return 2;'))
                client=folder/'client.c'
                client.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                                  'double x,l=.1,r=.65,a=.2,b=.4,value,nll; int status;\n'
                                  +'\n'.join(calls)+'\nreturn 0;\n}\n',encoding='ascii')
                for compiler,standard in (('gcc','c11'),('g++','c++17')):
                    if not shutil.which(compiler):continue
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',client,path,'-o',exe])
                    run([exe],env=env)


if __name__=='__main__':unittest.main()
