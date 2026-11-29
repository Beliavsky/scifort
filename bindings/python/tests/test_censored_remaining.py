# SPDX-License-Identifier: MIT
"""Twenty-nine remaining multi-shape censored families, without new numerical algorithms."""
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
FIXTURES = {
    'levy_stable': {'alpha': 1.5, 'beta': 0.2},
    'studentized_range': {'k': 3.0, 'df': 20.0},
    'nct': {'df': 5.0, 'nc': 0.7},
    'geninvgauss': {'p': 0.5, 'b': 1.5},
    'norminvgauss': {'a': 2.0, 'b': 0.4},
    'genhyperbolic': {'p': 0.5, 'a': 2.0, 'b': 0.4},
    'ncx2': {'df': 3.0, 'nc': 1.0},
    'ncf': {'dfn': 4.0, 'dfd': 7.0, 'nc': 1.0},
    'dpareto_lognorm': {'u': 0.1, 's': 0.8, 'a': 2.0, 'b': 3.0},
    'gausshyper': {'a': 2.0, 'b': 3.0, 'c': 0.5, 'z': 0.4},
    'kappa4': {'h': 0.5, 'k': 0.2},
    'crystalball': {'beta': 1.5, 'm': 3.0},
    'gengamma': {'a': 2.0, 'c': -1.2},
    'truncnorm': {'a': -1.0, 'b': 2.0},
    'truncweibull_min': {'c': 1.5, 'a': 0.05, 'b': 2.0},
    'f': {'dfn': 4.0, 'dfd': 7.0},
    'jf_skew_t': {'a': 2.0, 'b': 3.0},
    'loguniform': {'a': 0.05, 'b': 2.0},
    'truncpareto': {'b': 1.5, 'c': 3.0},
    'johnsonsb': {'a': -0.3, 'b': 1.2},
    'johnsonsu': {'a': -0.3, 'b': 1.2},
    'genexpon': {'a': 1.2, 'b': 0.7, 'c': 1.3},
    'exponweib': {'a': 1.2, 'c': 1.5},
    'mielke': {'k': 2.0, 's': 1.5},
    'powerlognorm': {'c': 1.2, 's': 0.8},
    'betaprime': {'a': 2.0, 'b': 3.0},
    'trapezoid': {'c': 0.2, 'd': 0.7},
    'burr': {'c': 1.5, 'd': 2.0},
    'burr12': {'c': 1.5, 'd': 2.0},
}


def sample(family, loc=0., scale=1., short=False):
    x=np.array([.2]) if short else np.array([.15,.3,.55])
    left=np.array([.1,.12]) if short else np.array([.1])
    right=np.array([.65,.7,.72]) if short else np.array([.65])
    bounds=np.array([[.3,.4]]) if short else np.array([[.2,.25],[.4,.5]])
    shift=1. if family=='truncpareto' else 0.
    return [(a+shift)*scale+loc for a in (x,left,right,bounds)]


def distribution(family, params, loc=0., scale=1.):
    return getattr(stats,family)(*params.values(),loc=loc,scale=scale)


def tolerance(family):
    # The existing studentized-range contract uses quadrature-scaled tolerances.
    return 3e-8 if family=='studentized_range' else 3e-10


class CensoredRemainingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):raise unittest.SkipTest('gfortran required')
        cls.builds=[]
        for checked in (True,False):
            path,meta=build(checked=checked)
            cls.builds.append((path,meta,Scifort(path,dll_directories=meta['dll_directories'])))

    def test_scipy_references_and_nnlf(self):
        self.assertEqual(stats.levy_stable.parameterization,'S1')
        for _,meta,api in self.builds:
            for family,params in FIXTURES.items():
                for loc,scale,short in ((0.,1.,False),(-.3,1.4,True)):
                    x,left,right,bounds=sample(family,loc,scale,short)
                    expected=helpers.CensoredLikelihoodTests.reference(
                        distribution(family,params,loc,scale),x,left,right,bounds)
                    kw=dict(left=left,right=right,interval=bounds,loc=loc,scale=scale,**params)
                    actual=getattr(api.censored,family+'_loglikelihood')(x,**kw)
                    with self.subTest(family=family,short=short,flags=meta['flags']):
                        self.assertTrue(np.isfinite(actual))
                        np.testing.assert_allclose(actual,expected,rtol=tolerance(family),atol=tolerance(family))
                    self.assertEqual(getattr(api.censored,family+'_nnlf')(x,**kw),-actual)

    def test_empty_equal_infinite_intervals_and_aliases(self):
        for _,_,api in self.builds:
            for family,params in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood')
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
                expected=helpers.CensoredLikelihoodTests.reference(
                    distribution(family,params),store,store,store,matrix)
                actual=fn(store,left=store,right=store,interval=matrix,**params)
                np.testing.assert_allclose(actual,expected,rtol=tolerance(family),atol=tolerance(family))
                np.testing.assert_array_equal(store,x)

    def test_invalid_data_and_common_parameters(self):
        for _,_,api in self.builds:
            for family,params in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method)
                    for key in params:
                        for bad in (np.nan,-np.inf):
                            with self.assertRaises(ValueError):fn(**dict(params,**{key:bad}))
                    for bad in (0.,-1.,np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(scale=bad,**params)
                    for bad in (np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(loc=bad,**params)
                    for group in ('uncensored','left','right'):
                        for bad in ([np.nan],[np.inf],[-np.inf],[[1.]],1.,[1j],['a']):
                            with self.assertRaises((ValueError,TypeError)):fn(**params,**{group:bad})
                    for bad in ([[2.,1.]],[[np.nan,2.]],[[-np.inf,np.inf]],
                                [[np.inf,np.inf]],[1.,2.],[[1.,2.,3.]]):
                        with self.assertRaises((ValueError,TypeError)):fn(**params,interval=bad)
                low=getattr(api.censored_bridge,family+'_loglikelihood')
                with self.assertRaises(ValueError):low([],[],[],[.2],[.4,.5],**params)

    def test_shape_limits_and_parameter_relationships(self):
        invalid={
            'levy_stable':[dict(alpha=1.),dict(alpha=1.2),dict(beta=.91)],
            'studentized_range':[dict(k=1.9),dict(k=101.),dict(df=.9),dict(df=101.)],
            'nct':[dict(df=.49),dict(df=101.),dict(nc=10.1)],
            'geninvgauss':[dict(p=5.1),dict(b=.49),dict(b=10.1)],
            'norminvgauss':[dict(a=.49),dict(b=1.61)],
            'genhyperbolic':[dict(p=5.1),dict(a=10.1),dict(b=1.61)],
            'ncx2':[dict(df=.09),dict(df=2001.),dict(nc=-.1),dict(nc=101.)],
            'ncf':[dict(dfn=.09),dict(dfd=2001.),dict(nc=-.1)],
            'dpareto_lognorm':[dict(u=101.),dict(s=.009),dict(a=.009),dict(b=101.)],
            'gausshyper':[dict(a=.09),dict(b=21.),dict(c=10.1),dict(z=-.51)],
            'kappa4':[dict(h=1e-7),dict(k=-1e-7),dict(h=11.),dict(h=10.,k=2.)],
            'crystalball':[dict(beta=1e-7),dict(beta=101.),dict(m=1.),dict(m=1e6+1)],
            'gengamma':[dict(a=0.),dict(a=1e6+1),dict(c=0.),dict(c=1e-7)],
            'truncnorm':[dict(a=2.,b=1.),dict(a=-101.),dict(b=101.)],
            'truncweibull_min':[dict(c=1e-7),dict(a=-.1),dict(b=0.)],
            'f':[dict(dfn=0.),dict(dfn=1.5e6,dfd=1.5e6)],
            'jf_skew_t':[dict(a=0.),dict(a=6e5,b=6e5)],
            'loguniform':[dict(a=0.),dict(a=3.,b=2.)],
            'truncpareto':[dict(b=0.),dict(c=1.)],
            'johnsonsb':[dict(b=0.)], 'johnsonsu':[dict(b=-1.)],
            'genexpon':[dict(a=0.),dict(b=0.),dict(c=0.)],
            'exponweib':[dict(a=0.),dict(c=0.)], 'mielke':[dict(k=0.),dict(s=0.)],
            'powerlognorm':[dict(c=0.),dict(s=0.)], 'betaprime':[dict(a=0.),dict(b=0.)],
            'trapezoid':[dict(c=-.1),dict(d=1.1),dict(c=.8,d=.2)],
            'burr':[dict(c=0.),dict(d=0.)], 'burr12':[dict(c=0.),dict(d=0.)]}
        for _,_,api in self.builds:
            for family,params in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method)
                    for update in invalid[family]:
                        with self.subTest(family=family,update=update):
                            with self.assertRaises(ValueError):fn(**dict(params,**update))
                    for key in params:
                        if family=='studentized_range' and key=='df':continue
                        with self.assertRaises(ValueError):fn(**dict(params,**{key:np.inf}))
            self.assertEqual(api.censored.studentized_range_loglikelihood(k=3.,df=np.inf),0.)
            self.assertEqual(api.censored.studentized_range_loglikelihood(k=2.5,df=20.),0.)

    def test_representability_guards(self):
        cases=[('levy_stable',dict(scale=np.nextafter(0.,1.))),
            ('studentized_range',dict(loc=1e300)),('ncf',dict(scale=1.7e308)),
            ('gausshyper',dict(loc=1e300)),('loguniform',dict(loc=1e300)),
            ('truncpareto',dict(loc=1e300)),('johnsonsb',dict(loc=1e300)),
            ('truncnorm',dict(loc=1e300)),('truncweibull_min',dict(loc=1e300)),
            ('betaprime',dict(a=1.7e308,b=1.7e308))]
        for _,_,api in self.builds:
            for family,update in cases:
                params=dict(FIXTURES[family],**update)
                for method in ('loglikelihood','nnlf'):
                    with self.subTest(family=family,update=update):
                        with self.assertRaises(ValueError):getattr(api.censored,family+'_'+method)(**params)

    def test_narrow_intervals_and_monotonicity(self):
        for _,_,api in self.builds:
            for family,params in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood')
                a=1.4 if family=='truncpareto' else .4;b=np.nextafter(a,np.inf)
                expected=float(distribution(family,params).logpdf(a)+np.log(b-a))
                with self.subTest(family=family):
                    self.assertAlmostEqual(fn(interval=[[a,b]],**params),expected,
                        delta=3e-7 if family=='studentized_range' else 3e-9)
                small=fn(interval=[[a,a+.1]],**params)
                big=fn(interval=[[a-.01,a+.11]],**params)
                self.assertLessEqual(small,big);self.assertLessEqual(big,0.)

    def test_related_distribution_identities(self):
        for _,_,api in self.builds:
            x=[.2,.4];kw=dict(left=[.1],right=[.7],interval=[[.3,.5]])
            pairs=[(api.censored.levy_stable_loglikelihood(x,alpha=2.,beta=.4,**kw),api.censored.normal_loglikelihood(x,scale=np.sqrt(2.),**kw)),
                (api.censored.levy_stable_loglikelihood(x,alpha=1.,beta=0.,**kw),api.censored.cauchy_loglikelihood(x,**kw)),
                (api.censored.nct_loglikelihood(x,df=5.,nc=0.,**kw),api.censored.t_loglikelihood(x,df=5.,**kw)),
                (api.censored.ncx2_loglikelihood(x,df=3.,nc=0.,**kw),api.censored.chi2_loglikelihood(x,df=3.,**kw)),
                (api.censored.ncf_loglikelihood(x,dfn=4.,dfd=7.,nc=0.,**kw),api.censored.f_loglikelihood(x,dfn=4.,dfd=7.,**kw)),
                (api.censored.norminvgauss_loglikelihood(x,a=2.,b=.4,**kw),api.censored.genhyperbolic_loglikelihood(x,p=-.5,a=2.,b=.4,**kw)),
                (api.censored.gengamma_loglikelihood(x,a=2.,c=1.,**kw),api.censored.gamma_loglikelihood(x,a=2.,**kw)),
                (api.censored.exponweib_loglikelihood(x,a=1.,c=1.5,**kw),api.censored.weibull_loglikelihood(x,c=1.5,**kw)),
                (api.censored.burr12_loglikelihood(x,c=1.5,d=1.,**kw),api.censored.fisk_loglikelihood(x,c=1.5,**kw)),
                (api.censored.trapezoid_loglikelihood(x,c=.4,d=.4,**kw),api.censored.triang_loglikelihood(x,c=.4,**kw)),
                (api.censored.kappa4_loglikelihood(x,h=0.,k=0.,**kw),api.censored.gumbel_r_loglikelihood(x,**kw))]
            for a,b in pairs:self.assertAlmostEqual(a,b,delta=3e-9)
            self.assertEqual(api.censored.studentized_range_loglikelihood([.4],k=3.,df=np.inf),
                             api.censored.studentized_range_loglikelihood([.4],k=3.,df=1e5))

    def test_raw_c_contracts(self):
        for _,_,api in self.builds:
            for family,params in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored_bridge._library,f'scifort_{family}_censored_{method}_f64')
                    fn.argtypes=[C.c_int]*4+[C.c_void_p]*5+[C.c_double]*(len(params)+2)+[C.POINTER(C.c_double),C.POINTER(C.c_int)]
                    fn.restype=None
                    arrays=[np.array([v]) for v in (.3,.1,.65,.2,.4)]
                    pointers=[a.ctypes.data for a in arrays];shapes=list(params.values())
                    for index in range(4):
                        value=C.c_double(77.);status=C.c_int();dims=[1]*4;dims[index]=-1
                        fn(*dims,*pointers,*shapes,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,1);self.assertEqual(value.value,77.)
                    for index in range(len(shapes)):
                        invalid=shapes.copy();invalid[index]=np.nan
                        value=C.c_double(77.);status=C.c_int()
                        fn(1,1,1,1,*pointers,*invalid,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))
                    arrays[0][0]=np.nan
                    fn(1,1,1,1,*pointers,*shapes,0.,1.,C.byref(value),C.byref(status))
                    self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))

    def test_native_c_and_c_cpp_clients(self):
        for path,meta,api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder=Path(temporary);env=os.environ.copy()
                env['PATH']=str(path.parent)+os.pathsep+env.get('PATH','')
                flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe=folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_censored_remaining_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                calls=[]
                for family,params in FIXTURES.items():
                    x=1.4 if family=='truncpareto' else .4
                    expected=getattr(api.censored,family+'_loglikelihood')([x],**params)
                    self.assertTrue(np.isfinite(expected),family)
                    args=','.join(v.hex() for v in params.values())
                    calls.extend((f'x={x.hex()};',
                        f'scifort_{family}_censored_loglikelihood_f64(1,0,0,0,&x,&l,&r,&a,&b,{args},0,1,&value,&status);',
                        f'if(status || fabs(value-({expected.hex()}))>2e-12) return 1;',
                        f'scifort_{family}_censored_nnlf_f64(1,0,0,0,&x,&l,&r,&a,&b,{args},0,1,&nll,&status);',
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

    def test_negative_power_extension_endpoints_and_tails(self):
        for _,_,api in self.builds:
            # SciFort extension: b=-k gives density k*x**(k-1)/(c**k-1)
            # on [1,c], the existing finite-interval power-law specification.
            k=1.5;c=3.;den=c**k-1.
            exact=np.array([1.2,1.6]);left=1.1;right=2.2;lo=1.3;hi=1.5
            expected=float(np.sum(np.log(k)+(k-1)*np.log(exact)-np.log(den)))
            expected+=np.log((left**k-1)/den)+np.log((c**k-right**k)/den)
            expected+=np.log((hi**k-lo**k)/den)
            value=api.censored.truncpareto_loglikelihood(exact,b=-k,c=c,
                left=[left],right=[right],interval=[[lo,hi]])
            self.assertAlmostEqual(value,expected,delta=3e-13)
            self.assertEqual(api.censored.truncpareto_nnlf(exact,b=-k,c=c,
                left=[left],right=[right],interval=[[lo,hi]]),-value)
            self.assertEqual(api.censored.truncpareto_loglikelihood(left=[1.],b=-k,c=c),-np.inf)
            self.assertEqual(api.censored.truncpareto_loglikelihood(right=[c],b=-k,c=c),-np.inf)
            self.assertEqual(api.censored.truncpareto_loglikelihood(interval=[[1.,c]],b=-k,c=c),0.)
            bounded={'loguniform':(.05,2.),'truncpareto':(1.,3.),
                'johnsonsb':(0.,1.),'trapezoid':(0.,1.),
                'truncnorm':(-1.,2.),'truncweibull_min':(.05,2.)}
            for family,(lo,hi) in bounded.items():
                fn=getattr(api.censored,family+'_loglikelihood');params=FIXTURES[family]
                with self.subTest(family=family):
                    self.assertEqual(fn(left=[lo],**params),-np.inf)
                    self.assertEqual(fn(right=[lo],**params),0.)
                    self.assertEqual(fn(left=[hi],**params),0.)
                    self.assertEqual(fn(right=[hi],**params),-np.inf)
                    self.assertEqual(fn([lo-1.,hi+1.],**params),-np.inf)
            for family,params,a,b in [('burr12',dict(c=1.5,d=2.),1e90,2e90),
                    ('powerlognorm',dict(c=1.2,s=.8),1000.,1001.)]:
                rv=distribution(family,params)
                first=rv.logsf(a);second=rv.logsf(b)
                expected=first+np.log(-np.expm1(second-first))
                actual=getattr(api.censored,family+'_loglikelihood')(interval=[[a,b]],**params)
                self.assertTrue(np.isfinite(actual))
                np.testing.assert_allclose(actual,expected,rtol=3e-11,atol=3e-11)


if __name__=='__main__':unittest.main()
