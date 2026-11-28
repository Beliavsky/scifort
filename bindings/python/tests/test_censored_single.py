# SPDX-License-Identifier: MIT
"""Twenty-five remaining one-shape censored families, without new numerical algorithms."""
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
    't': ('df', 5.0),
    'chi2': ('df', 3.0),
    'chi': ('df', 3.0),
    'nakagami': ('nu', 1.5),
    'rdist': ('c', 3.0),
    'skewnorm': ('a', -1.2),
    'pearson3': ('skew', -0.8),
    'genextreme': ('c', -0.2),
    'genpareto': ('c', -0.2),
    'skewcauchy': ('a', -0.3),
    'foldnorm': ('c', 0.7),
    'foldcauchy': ('c', 0.7),
    'tukeylambda': ('lam', -0.5),
    'kstwo': ('n', 8.0),
    'ksone': ('n', 4.0),
    'irwinhall': ('n', 2.0),
    'triang': ('c', 0.4),
    'vonmises': ('kappa', 1.2),
    'vonmises_line': ('kappa', 1.2),
    'wrapcauchy': ('c', 0.5),
    'rice': ('b', 1.2),
    'exponnorm': ('k', 1.2),
    'rel_breitwigner': ('rho', 1.5),
    'argus': ('chi', 1.5),
    'alpha': ('a', 1.5),
}


def reference(family, shape, x, left, right, bounds, loc=0., scale=1.):
    # Censored vonmises is a SciFort fixed-branch extension, matching vonmises_line.
    distribution = getattr(stats, 'vonmises_line' if family == 'vonmises' else family)
    return helpers.CensoredLikelihoodTests.reference(
        distribution(shape, loc=loc, scale=scale), x, left, right, bounds)


class CensoredSingleShapeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'): raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, meta = build(checked=checked)
            cls.builds.append((path, meta, Scifort(path, dll_directories=meta['dll_directories'])))

    def test_scipy_references_and_nnlf(self):
        for _, meta, api in self.builds:
            for family, (arg, shape) in FIXTURES.items():
                for loc, scale, short in ((0., 1., False), (-.3, 1.4, True)):
                    x = np.array([.2]) if short else np.array([.15, .3, .55])
                    left = np.array([.1, .12]) if short else np.array([.1])
                    right = np.array([.65, .7, .72]) if short else np.array([.65])
                    bounds = np.array([[.3, .4]]) if short else np.array([[.2, .25], [.4, .5]])
                    x, left, right, bounds = [a*scale+loc for a in (x,left,right,bounds)]
                    kw = dict(left=left,right=right,interval=bounds,loc=loc,scale=scale,**{arg:shape})
                    expected = reference(family,shape,x,left,right,bounds,loc,scale)
                    actual = getattr(api.censored,family+'_loglikelihood')(x,**kw)
                    with self.subTest(family=family,short=short,flags=meta['flags']):
                        np.testing.assert_allclose(actual,expected,rtol=3e-10,atol=3e-10)
                    self.assertEqual(getattr(api.censored,family+'_nnlf')(x,**kw),-actual)

    def test_empty_equal_infinite_intervals_aliases(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood');kw={arg:shape}
                self.assertEqual(fn(**kw),0.)
                self.assertEqual(fn([],interval=[],**kw),0.)
                self.assertEqual(getattr(api.censored,family+'_nnlf')(**kw),0.)
                x=np.array([.2,.4]);x.flags.writeable=False
                self.assertEqual(fn(x,**kw),fn(interval=np.column_stack((x,x)),**kw))
                self.assertEqual(fn(left=[.1],right=[.7],**kw),
                    fn(interval=[[-np.inf,.1],[.7,np.inf]],**kw))
                bounds=np.array([[.2,.3],[.4,.5]])
                expected=reference(family,shape,x,x,x,bounds)
                actual=fn(x,left=x,right=x,interval=bounds,**kw)
                np.testing.assert_allclose(actual,expected,rtol=3e-10,atol=3e-10)
                np.testing.assert_array_equal(x,[.2,.4])

    def test_invalid_data_and_common_parameters(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored,family+'_'+method);kw={arg:shape}
                    for bad in (0.,-1.,np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(scale=bad,**kw)
                    for bad in (np.nan,np.inf,-np.inf):
                        with self.assertRaises(ValueError):fn(loc=bad,**kw)
                    for bad in (np.nan,-np.inf):
                        with self.assertRaises(ValueError):fn(**{arg:bad})
                    for group in ('uncensored','left','right'):
                        for bad in ([np.nan],[np.inf],[-np.inf],[[1.]],1.,[1j],['a']):
                            with self.assertRaises((ValueError,TypeError)):fn(**kw,**{group:bad})
                    for bad in ([[2.,1.]],[[np.nan,2.]],[[-np.inf,np.inf]],
                                [[np.inf,np.inf]],[-1.,2.],[[1.,2.,3.]]):
                        with self.assertRaises((ValueError,TypeError)):fn(**kw,interval=bad)
                with self.assertRaises(ValueError):
                    getattr(api.censored_bridge,family+'_loglikelihood')([],[],[],[.2],[.4,.5],**{('nu_shape' if k=='nu' else k):v for k,v in kw.items()})

    def test_shape_boundaries_and_native_limits(self):
        invalid = {'t':[0.,-1.,1e6+1], 'chi2':[0.,2e6+1], 'chi':[0.,2e6+1],
            'nakagami':[0.,1e6+1], 'rdist':[0.,1e6+1], 'skewnorm':[-10.1,10.1],
            'pearson3':[.0001,-.0001,2001.], 'genextreme':[1e-7,-1e-7,101.],
            'skewcauchy':[-1.,1.], 'foldnorm':[-.1], 'foldcauchy':[-.1],
            'tukeylambda':[-5.1,5.1,1e-7,-1e-7], 'kstwo':[0.,1.5,33.],
            'ksone':[0.,1.5,101.], 'irwinhall':[0.,1.5,33.], 'triang':[-.1,1.1],
            'vonmises':[-.1,101.], 'vonmises_line':[-.1,101.],
            'wrapcauchy':[0.,.991], 'rice':[-.1,10.1], 'exponnorm':[.009,101.],
            'rel_breitwigner':[.09,101.], 'argus':[0.,1e-7,101.], 'alpha':[0.,1e-7,101.]}
        zero = 'skewnorm pearson3 genextreme genpareto skewcauchy foldnorm foldcauchy tukeylambda triang vonmises vonmises_line rice'.split()
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood')
                for bad in invalid.get(family,[])+([] if family=='t' else [np.inf]):
                    with self.subTest(family=family,bad=bad):
                        with self.assertRaises(ValueError):fn(**{arg:bad})
                if family in zero:self.assertEqual(fn(**{arg:0.}),0.)
                if family in ('genextreme','genpareto','skewcauchy','tukeylambda','pearson3','skewnorm'):
                    self.assertEqual(fn(**{arg:-abs(shape)}),0.)
            for family,shape in [('genpareto',-.5),('rdist',3.),('tukeylambda',.5)]:
                arg=FIXTURES[family][0]
                with self.assertRaises(ValueError):getattr(api.censored,family+'_loglikelihood')(**{arg:shape},loc=1e300)
            for family in ('kstwo','ksone','irwinhall','vonmises','vonmises_line','wrapcauchy'):
                arg,shape=FIXTURES[family]
                with self.assertRaises(ValueError):getattr(api.censored,family+'_loglikelihood')(**{arg:shape},scale=np.nextafter(0.,1.))
            self.assertEqual(api.censored.triang_loglikelihood(c=1.),0.)

    def test_identities_and_fixed_branch(self):
        for _,_,api in self.builds:
            x=[.2,.4];kw=dict(left=[.1],right=[.7],interval=[[.3,.5]])
            pairs=[(api.censored.t_loglikelihood(x,df=np.inf,**kw),api.censored.normal_loglikelihood(x,**kw)),
                (api.censored.pearson3_loglikelihood(x,skew=0.,**kw),api.censored.normal_loglikelihood(x,**kw)),
                (api.censored.skewnorm_loglikelihood(x,a=0.,**kw),api.censored.normal_loglikelihood(x,**kw)),
                (api.censored.genextreme_loglikelihood(x,c=0.,**kw),api.censored.gumbel_r_loglikelihood(x,**kw)),
                (api.censored.genpareto_loglikelihood(x,c=0.,**kw),api.censored.exponential_loglikelihood(x,**kw)),
                (api.censored.foldnorm_loglikelihood(x,c=0.,**kw),api.censored.halfnorm_loglikelihood(x,**kw)),
                (api.censored.foldcauchy_loglikelihood(x,c=0.,**kw),api.censored.halfcauchy_loglikelihood(x,**kw)),
                (api.censored.rice_loglikelihood(x,b=0.,**kw),api.censored.rayleigh_loglikelihood(x,**kw)),
                (api.censored.tukeylambda_loglikelihood(x,lam=0.,**kw),api.censored.logistic_loglikelihood(x,**kw)),
                (api.censored.chi2_loglikelihood(x,df=4.,**kw),api.censored.gamma_loglikelihood(x,a=2.,scale=2.,**kw))]
            for a,b in pairs:self.assertAlmostEqual(a,b,delta=5e-11)
            for method in ('loglikelihood','nnlf'):
                fn=getattr(api.censored,'vonmises_'+method)
                line=getattr(api.censored,'vonmises_line_'+method)
                self.assertEqual(fn(x,kappa=1.2,**kw),line(x,kappa=1.2,**kw))
                self.assertEqual(fn([4.],kappa=1.2),-np.inf if method=='loglikelihood' else np.inf)

    def test_narrow_intervals_and_monotonicity(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                fn=getattr(api.censored,family+'_loglikelihood');kw={arg:shape}
                a=.4;b=np.nextafter(a,np.inf)
                distribution=getattr(stats,'vonmises_line' if family=='vonmises' else family)
                expected=float(distribution.logpdf(a,shape)+np.log(b-a))
                with self.subTest(family=family):
                    self.assertAlmostEqual(fn(interval=[[a,b]],**kw),expected,delta=3e-9)
                first=fn(interval=[[.3,.4]],**kw)
                second=fn(interval=[[.29,.41]],**kw)
                self.assertLessEqual(first,second);self.assertLessEqual(second,0.)

    def test_raw_c_contracts(self):
        for _,_,api in self.builds:
            for family,(arg,shape) in FIXTURES.items():
                for method in ('loglikelihood','nnlf'):
                    fn=getattr(api.censored_bridge._library,f'scifort_{family}_censored_{method}_f64')
                    fn.argtypes=[C.c_int]*4+[C.c_void_p]*5+[C.c_double]*3+[C.POINTER(C.c_double),C.POINTER(C.c_int)]
                    fn.restype=None
                    arrays=[np.array([v]) for v in (.3,.1,.65,.2,.4)]
                    pointers=[a.ctypes.data for a in arrays]
                    for index in range(4):
                        value=C.c_double(77.);status=C.c_int();dims=[1]*4;dims[index]=-1
                        fn(*dims,*pointers,shape,0.,1.,C.byref(value),C.byref(status))
                        self.assertEqual(status.value,1);self.assertEqual(value.value,77.)
                    value=C.c_double(77.);status=C.c_int()
                    fn(1,1,1,1,*pointers,np.nan,0.,1.,C.byref(value),C.byref(status))
                    self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))
                    arrays[0][0]=np.nan
                    fn(1,1,1,1,*pointers,shape,0.,1.,C.byref(value),C.byref(status))
                    self.assertEqual(status.value,2);self.assertTrue(np.isnan(value.value))

    def test_signed_zero_and_integer_reference_variants(self):
        variants = {'t':[1.,30.,100.], 'chi2':[1.,4.], 'chi':[1.,4.],
            'nakagami':[.5,2.], 'rdist':[1.,4.], 'skewnorm':[0.,1.2],
            'pearson3':[0.,.8], 'genextreme':[0.,.2], 'genpareto':[0.,.2],
            'skewcauchy':[0.,.3], 'foldnorm':[0.,1.], 'foldcauchy':[0.,1.],
            'tukeylambda':[0.,.5], 'kstwo':[8.,12.], 'ksone':[1.,12.],
            'irwinhall':[1.,3.], 'triang':[0.,1.], 'vonmises':[0.,2.],
            'vonmises_line':[0.,2.], 'wrapcauchy':[.2,.8], 'rice':[0.,2.],
            'exponnorm':[.5,2.], 'rel_breitwigner':[.5,2.], 'argus':[.5,2.],
            'alpha':[.5,2.]}
        for _,_,api in self.builds:
            for family, shapes in variants.items():
                arg=FIXTURES[family][0]
                for shape in shapes:
                    expected=reference(family,shape,[.2,.4],[.15],[.7],[[.3,.5]])
                    actual=getattr(api.censored,family+'_loglikelihood')(
                        [.2,.4],left=[.15],right=[.7],interval=[[.3,.5]],**{arg:shape})
                    with self.subTest(family=family,shape=shape):
                        np.testing.assert_allclose(actual,expected,rtol=3e-10,atol=3e-10)

    def test_support_endpoints_and_extreme_intervals(self):
        support = {'chi2':(0.,np.inf), 'chi':(0.,np.inf), 'nakagami':(0.,np.inf),
            'rdist':(-1.,1.), 'genpareto':(0.,5.), 'foldnorm':(0.,np.inf),
            'foldcauchy':(0.,np.inf), 'kstwo':(1/16,1.), 'ksone':(0.,1.),
            'irwinhall':(0.,2.), 'triang':(0.,1.), 'vonmises':(-np.pi,np.pi),
            'vonmises_line':(-np.pi,np.pi), 'wrapcauchy':(0.,2*np.pi),
            'rice':(0.,np.inf), 'rel_breitwigner':(0.,np.inf), 'argus':(0.,1.),
            'alpha':(0.,np.inf)}
        for _,_,api in self.builds:
            for family,(lo,hi) in support.items():
                arg,shape=FIXTURES[family]
                fn=getattr(api.censored,family+'_loglikelihood');kw={arg:shape}
                with self.subTest(family=family):
                    self.assertEqual(fn([lo-1.],**kw),-np.inf)
                    self.assertEqual(fn(left=[lo],**kw),-np.inf)
                    self.assertEqual(fn(right=[lo],**kw),0.)
                    if np.isfinite(hi):
                        self.assertEqual(fn([hi+1.],**kw),-np.inf)
                        self.assertEqual(fn(right=[hi],**kw),-np.inf)
                        self.assertEqual(fn(left=[hi],**kw),0.)
            # Compare very small interval masses using logarithmic survival probabilities.
            for family,shape,a,b in [('t',5.,1e60,2e60),('exponnorm',1.2,600.,601.)]:
                arg=FIXTURES[family][0]
                distribution=getattr(stats,family)
                first=distribution.logsf(a,shape);second=distribution.logsf(b,shape)
                expected=first+np.log(-np.expm1(second-first))
                actual=getattr(api.censored,family+'_loglikelihood')(
                    interval=[[a,b]],**{arg:shape})
                self.assertTrue(np.isfinite(actual))
                np.testing.assert_allclose(actual,expected,rtol=3e-12,atol=3e-11)

    def test_native_c_and_c_cpp_clients(self):
        for path,meta,api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder=Path(temporary);env=os.environ.copy()
                env['PATH']=str(path.parent)+os.pathsep+env.get('PATH','')
                flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe=folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_censored_single_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                calls=[]
                for family,(arg,shape) in FIXTURES.items():
                    x=.4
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
