# SPDX-License-Identifier: MIT
"""Nineteen location-scale censored families through the existing flat ABI."""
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
FAMILIES=('halfnorm','halfcauchy','halflogistic','gumbel_r','gumbel_l','levy','levy_l',
          'landau','uniform','arcsine','cosine','anglit','semicircular','maxwell','moyal',
          'hypsecant','gibrat','wald','kstwobign')
COMPACT=('cosine','anglit','semicircular')


def sample(family,loc=0.,scale=1.,short=False):
    x=np.array([.2]) if short else np.array([.15,.3,.55])
    left=np.array([.1,.12]) if short else np.array([.1])
    right=np.array([.65,.7,.72]) if short else np.array([.65])
    interval=np.array([[.3,.4]]) if short else np.array([[.2,.25],[.4,.5]])
    if family=='levy_l':
        x,left,right,interval=-x,-right,-left,-interval[:,::-1]
    return x*scale+loc,left*scale+loc,right*scale+loc,interval*scale+loc


class CensoredBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):raise unittest.SkipTest('gfortran required')
        cls.builds=[]
        for checked in (True,False):
            path,meta=build(checked=checked)
            cls.builds.append((path,meta,Scifort(path,dll_directories=meta['dll_directories'])))

    def test_scipy_mixed_references_and_nnlf(self):
        for _,meta,api in self.builds:
            for family in FAMILIES:
                fn=getattr(api.censored,family+'_loglikelihood')
                for loc,scale,short in ((0.,1.,False),(-.4,1.7,True)):
                    x,left,right,interval=sample(family,loc,scale,short)
                    ref=helpers.CensoredLikelihoodTests.reference(
                        getattr(stats,family)(loc=loc,scale=scale),x,left,right,interval)
                    actual=fn(x,left=left,right=right,interval=interval,loc=loc,scale=scale)
                    with self.subTest(family=family,loc=loc,checked='-fcheck=all' in meta['flags']):
                        np.testing.assert_allclose(actual,ref,rtol=2e-12,atol=2e-11)
                    nll=getattr(api.censored,family+'_nnlf')(
                        x,left=left,right=right,interval=interval,loc=loc,scale=scale)
                    self.assertEqual(nll,-actual)

    def test_empty_groups_equal_and_infinite_endpoints(self):
        for _,_,api in self.builds:
            for family in FAMILIES:
                fn=getattr(api.censored,family+'_loglikelihood')
                self.assertEqual(fn(),0.)
                self.assertEqual(fn([],interval=[]),0.)
                self.assertEqual(getattr(api.censored,family+'_nnlf')(),0.)
                x,left,right,interval=sample(family)
                self.assertEqual(fn(x),fn(interval=np.column_stack((x,x))))
                a=fn(left=left,right=right)
                bounds=np.concatenate((np.column_stack((np.full(left.size,-np.inf),left)),
                                       np.column_stack((right,np.full(right.size,np.inf)))))
                self.assertEqual(a,fn(interval=bounds))
                self.assertEqual(fn(right=right),-getattr(api.censored,family+'_nnlf')(right=right))
                self.assertLessEqual(fn(interval=interval),0.)
                small=fn(interval=[interval[0]])
                bigger=fn(interval=[[interval[0,0]-.01,interval[0,1]+.01]])
                self.assertGreaterEqual(bigger,small)

    def test_readonly_strided_aliases(self):
        for _,_,api in self.builds:
            for family in FAMILIES:
                x,left,right,bounds=sample(family)
                storage=np.empty((x.size,2));storage[:,0]=x;storage[:,1]=99.
                x=storage[:,0];x.flags.writeable=False
                matrix=np.repeat(bounds,2,axis=0)[::2];matrix.flags.writeable=False
                saved=x.copy()
                ref=helpers.CensoredLikelihoodTests.reference(getattr(stats,family)(),x,x,x,matrix)
                actual=getattr(api.censored,family+'_loglikelihood')(x,left=x,right=x,interval=matrix)
                np.testing.assert_allclose(actual,ref,rtol=2e-12,atol=2e-11)
                np.testing.assert_array_equal(x,saved)

    def test_distribution_identities_and_support_endpoints(self):
        for _,_,api in self.builds:
            exact,left,right,interval=sample('halfnorm')
            kwargs=dict(left=left,right=right,interval=interval)
            self.assertEqual(api.censored.gibrat_loglikelihood(exact,**kwargs),
                             api.censored.lognormal_loglikelihood(exact,s=1.,**kwargs))
            self.assertAlmostEqual(api.censored.uniform_loglikelihood(exact,**kwargs),
                                   api.censored.beta_loglikelihood(exact,a=1.,b=1.,**kwargs),delta=3e-13)
            self.assertAlmostEqual(api.censored.arcsine_loglikelihood(exact,**kwargs),
                                  api.censored.beta_loglikelihood(exact,a=.5,b=.5,**kwargs),delta=3e-13)
            a=api.censored.gumbel_r_loglikelihood(exact,**kwargs)
            b=api.censored.gumbel_l_loglikelihood(-exact,left=-right,right=-left,interval=-interval[:,::-1])
            self.assertAlmostEqual(a,b,delta=2e-13)
            a=api.censored.levy_loglikelihood(exact,**kwargs)
            b=api.censored.levy_l_loglikelihood(-exact,left=-right,right=-left,interval=-interval[:,::-1])
            self.assertAlmostEqual(a,b,delta=2e-13)
            for family in ('hypsecant',*COMPACT):
                fn=getattr(api.censored,family+'_loglikelihood')
                a=fn(exact,**kwargs)
                b=fn(-exact,left=-right,right=-left,interval=-interval[:,::-1])
                self.assertAlmostEqual(a,b,delta=4e-13)
            for family in ('levy','levy_l','maxwell','gibrat','wald','kstwobign'):
                fn=getattr(api.censored,family+'_loglikelihood')
                self.assertEqual(fn([0.]),-np.inf)
                outside=1. if family=='levy_l' else -1.
                self.assertEqual(fn([outside]),-np.inf)
            for family,expected in (('halfnorm',.5*np.log(2./np.pi)),
                                    ('halfcauchy',np.log(2./np.pi)),('halflogistic',-np.log(2.))):
                self.assertAlmostEqual(getattr(api.censored,family+'_loglikelihood')([0.]),expected,delta=2e-15)
            self.assertEqual(api.censored.arcsine_loglikelihood([0.]),np.inf)
            self.assertEqual(api.censored.uniform_loglikelihood([0.,1.]),0.)
            for family,h in (('cosine',np.pi),('anglit',np.pi/4),('semicircular',1.)):
                self.assertEqual(getattr(api.censored,family+'_loglikelihood')([-h,h]),-np.inf)

    def test_parameter_and_data_status_guards(self):
        for _,_,api in self.builds:
            for family in FAMILIES:
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method)
                    for bad in (0.,-1.,np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(scale=bad)
                    for bad in (np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(loc=bad)
                    for group in ('uncensored','left','right'):
                        for bad in ([np.nan],[np.inf],[-np.inf],[[1.]],1.,[1j],['a']):
                            with self.assertRaises((ValueError,TypeError)):fn(**{group:bad})
                    for bad in ([[2.,1.]],[[np.nan,2.]],[[1.,np.nan]],[[-np.inf,np.inf]],
                                [[np.inf,np.inf]],[[-np.inf,-np.inf]],[1.,2.],[[1.,2.,3.]],np.empty((0,1))):
                        with self.assertRaises((ValueError,TypeError)):fn(interval=bad)
                low=getattr(api.censored_bridge,family+'_loglikelihood')
                with self.assertRaises(ValueError):low([],[],[],[.2],[.4,.5])
                result=low([],[],[],[],[],scale=0.)
                self.assertEqual(result.status,2);self.assertTrue(np.isnan(result.outputs['value']))
            for family in ('uniform','arcsine',*COMPACT):
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method)
                    with self.assertRaises(ValueError):fn(loc=1.7e308,scale=1e308)
            for family in COMPACT:
                for method in ('loglikelihood','nnlf'):
                    with self.assertRaises(ValueError):getattr(api.censored,family+'_'+method)(loc=1e300,scale=1.)
            # Native beta-based support rules permit a rounded collapsed edge; do not
            # accidentally apply the compact families' distinguishability restriction.
            for family in ('uniform','arcsine'):
                self.assertEqual(getattr(api.censored,family+'_loglikelihood')(loc=1e300,scale=1.),0.)

    def test_tail_and_adjacent_interval_regressions(self):
        for _,_,api in self.builds:
            for family in FAMILIES:
                # A local density approximation is accurate to O(width) here;
                # it avoids subtracting two rounded equal SciPy CDFs.
                a=-.4 if family=='levy_l' else .4
                b=np.nextafter(a,np.inf)
                expected=float(getattr(stats,family).logpdf(a)+np.log(b-a))
                actual=getattr(api.censored,family+'_loglikelihood')(interval=[[a,b]])
                self.assertAlmostEqual(actual,expected,delta=3e-10)
            # Saved high-precision native regressions in test_censored_specialist.f90.
            self.assertAlmostEqual(api.censored.landau_loglikelihood(left=[-2.7]),
                                   -18.614002679863336,delta=3e-13)
            self.assertAlmostEqual(api.censored.landau_loglikelihood([-2.7]),
                                   -15.344062538208975,delta=3e-13)
            self.assertAlmostEqual(api.censored.landau_loglikelihood(right=[1e300]),
                                   np.log(2./np.pi)-np.log(1e300),delta=3e-13)

    def test_raw_c_contracts(self):
        for _,_,api in self.builds:
            for family in FAMILIES:
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored_bridge._library,f'scifort_{family}_censored_{method}_f64')
                    fn.argtypes=[C.c_int]*4+[C.c_void_p]*5+[C.c_double]*2+[C.POINTER(C.c_double),C.POINTER(C.c_int)]
                    fn.restype=None
                    arrays=[np.array([v]) for v in (.3,.1,.65,.2,.4)]
                    pointers=[a.ctypes.data for a in arrays]
                    value=C.c_double(77.);status=C.c_int()
                    for index in range(4):
                        dims=[1]*4;dims[index]=-1
                        fn(*dims,*pointers,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,1);self.assertEqual(value.value,77.)
                    for loc,scale in ((np.inf,1.),(0.,0.),(0.,np.nan)):
                        fn(1,1,1,1,*pointers,loc,scale,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))
                    arrays[0][0]=np.nan
                    fn(1,1,1,1,*pointers,0.,1.,C.byref(value),C.byref(status))
                    self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))
                    if family in ('uniform','arcsine',*COMPACT):
                        fn(0,0,0,0,*pointers,1.7e308,1e308,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))

    def test_native_c_and_c_cpp_clients(self):
        for path,meta,api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder=Path(temporary);env=os.environ.copy()
                env['PATH']=str(path.parent)+os.pathsep+env.get('PATH','')
                flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe=folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_censored_batch_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                calls=[]
                for family in FAMILIES:
                    x=-.4 if family=='levy_l' else .4
                    expected=getattr(api.censored,family+'_loglikelihood')([x])
                    self.assertTrue(np.isfinite(expected),family)
                    calls.extend((f'x={x.hex()};',
                        f'scifort_{family}_censored_loglikelihood_f64(1,0,0,0,&x,&l,&r,&a,&b,0,1,&value,&status);',
                        f'if(status || fabs(value-({expected.hex()}))>2e-12) return 1;',
                        f'scifort_{family}_censored_nnlf_f64(1,0,0,0,&x,&l,&r,&a,&b,0,1,&nll,&status);',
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
