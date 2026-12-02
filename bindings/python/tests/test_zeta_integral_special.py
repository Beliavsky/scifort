# SPDX-License-Identifier: MIT
"""Zeta and integral interfaces: independent references and foreign-call contracts."""
import ctypes as C
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy import special

import test_core_probability_special as core
import test_bessel_probability_special as bessel
from scifort import _generated

CASES = {
    'zeta': (2.5,1.3), 'riemann_zeta': (2.5,), 'zetac': (2.5,),
    'hurwitz_zeta': (2.5,1.3), 'hurwitz_zeta_derivative': (2.5,1.3),
    'exp1': (.7,), 'expi': (.7,), 'expn': (2.,.7),
}
# mpmath 1.3.0, 70 decimal digits; independent generalized E_n reference.
EXPN_100_50 = 1.2915478777847485e-24
# mpmath 1.3.0, 70 decimal digits; exact binary64 inputs, exponent derivative.
DERIVATIVE_REFERENCES = {(2.5, 1.3): -0.47957898956572315, (2.51, 1.3): -0.47369614476723393, (2.5, 1.31): -0.4795412352282499}


def reference(name,args):
    if name == 'hurwitz_zeta_derivative':
        return DERIVATIVE_REFERENCES[tuple(args)]
    if name == 'hurwitz_zeta':
        return special.zeta(*args)
    if name == 'riemann_zeta':
        return special.zeta(args[0])
    if name == 'expn':
        n,x=args
        if not np.isfinite(n) or n<0 or n!=np.trunc(n) or n>2147483647:
            return np.nan
        return special.expn(int(n),x)
    return getattr(special,name)(*args)


class ZetaIntegralSpecialTests(core.CoreProbabilitySpecialTests):
    cases=CASES
    case_count=8
    native_test='test/test_zeta_integral_special_c_api.f90'
    reference=staticmethod(reference)

    def test_existing_distribution_helper_compatibility(self):
        previous=bessel.BesselProbabilitySpecialTests()
        previous.builds=self.builds
        previous.test_existing_distribution_helper_compatibility()
        for method in ('test_reference_values_and_broadcasting',
                       'test_buffers_layouts_and_call_errors',
                       'test_endpoints_invalid_parameters_and_nan',
                       'test_tails_round_trips_and_identities',
                       'test_integer_conversion_guards',
                       'test_native_c_and_c_cpp_clients'):
            getattr(previous,method)()

    def test_integer_conversion_guards(self):
        for _,_,api in self.builds:
            f=api.special.expn
            for n in (-1.,1.5,np.nan,np.inf,-np.inf,2147483648.,1e100):
                self.assertTrue(np.isnan(f(n,.7)))
                np.testing.assert_equal(f([2.,n],.7),[f(2.,.7),np.nan])
                self.assertTrue(np.all(np.isnan(f(n,[.7,.8]))))
            self.assertEqual(f(2147483647.,0.),1./2147483646.)
            self.assertEqual(f(2147483647.,np.inf),0.)

    def test_endpoints_invalid_parameters_and_nan(self):
        checks=[('riemann_zeta',(0.,),-.5),('riemann_zeta',(-2.,),0.),
                ('riemann_zeta',(1.,),np.inf),('riemann_zeta',(np.inf,),1.),
                ('riemann_zeta',(-np.inf,),np.nan),('zetac',(np.inf,),0.),
                ('zetac',(-np.inf,),np.nan),('zeta',(1.,1.3),np.inf),
                ('zeta',(.5,1.3),np.nan),('zeta',(2.,0.),np.inf),
                ('zeta',(2.,np.inf),0.),('hurwitz_zeta',(1.,1.),np.nan),
                ('hurwitz_zeta',(2.,0.),np.nan),('hurwitz_zeta',(np.inf,1.),np.nan),
                ('hurwitz_zeta',(2.,np.inf),np.nan),
                ('hurwitz_zeta_derivative',(1.,1.),np.nan),
                ('hurwitz_zeta_derivative',(2.,0.),np.nan),
                ('hurwitz_zeta_derivative',(2.,np.inf),np.nan),
                ('exp1',(0.,),np.inf),('exp1',(-1.,),np.nan),
                ('exp1',(np.inf,),0.),('exp1',(-np.inf,),np.nan),
                ('expi',(0.,),-np.inf),('expi',(np.inf,),np.inf),
                ('expi',(-np.inf,),-0.),('expn',(0.,0.),np.inf),
                ('expn',(1.,0.),np.inf),('expn',(2.,0.),1.),
                ('expn',(3.,0.),.5),('expn',(2.,-1.),np.nan)]
        for _,_,api in self.builds:
            for name,args,wanted in checks:
                with self.subTest(name=name,args=args):
                    np.testing.assert_equal(getattr(api.special,name)(*args),wanted)
            self.assertTrue(np.signbit(api.special.expi(-np.inf)))
            for name,args in CASES.items():
                fn=getattr(api.special,name)
                for j in range(len(args)):
                    v=list(args);v[j]=np.nan
                    self.assertTrue(np.isnan(fn(*v)),(name,j))
                    v[j]=[args[j],np.nan]
                    np.testing.assert_equal(fn(*v),[fn(*args),np.nan])

    def test_tails_round_trips_and_identities(self):
        for _,_,api in self.builds:
            h=api.special
            s=np.array([-9.,-4.,-1.,-.5,0.,.5,.99,1.01,2.,10.,40.])
            np.testing.assert_allclose(h.riemann_zeta(s),special.zeta(s),rtol=5e-12,atol=3e-14)
            np.testing.assert_allclose(h.zetac([20.,40.,100.]),special.zetac([20.,40.,100.]),rtol=2e-13,atol=0.)
            # At s=1000 the remainder after 2**(-s) is below 1e-175 relative.
            # SciPy 1.15.3 zetac returns zero here, despite a normal binary64 result.
            np.testing.assert_allclose(h.zetac(1000.),np.ldexp(1.,-1000),rtol=2e-13,atol=0.)
            for exponent in (2.,3.,5.):
                q=np.array([-.3,-1.3,-5.3,.1,1.,10.,100.])
                np.testing.assert_allclose(h.zeta(exponent,q),special.zeta(exponent,q),rtol=3e-12,atol=1e-14)
                q=np.array([.2,1.,10.])
                np.testing.assert_allclose(h.hurwitz_zeta(exponent,q)-h.hurwitz_zeta(exponent,q+1),q**(-exponent),rtol=3e-12)
            q=np.array([.2,1.3,10.])
            np.testing.assert_allclose(
                h.hurwitz_zeta_derivative(2.5,q)-h.hurwitz_zeta_derivative(2.5,q+1),
                -np.log(q)*q**(-2.5),rtol=5e-12,atol=1e-15)
            x=np.array([1e-8,.1,1.,5.,50.,100.,700.])
            np.testing.assert_allclose(h.exp1(x),special.exp1(x),rtol=3e-12,atol=0.)
            np.testing.assert_allclose(h.expi(x),special.expi(x),rtol=3e-12,atol=0.)
            np.testing.assert_allclose(h.expi(-x),-h.exp1(x),rtol=0.,atol=0.)
            for n in (0.,1.,2.,10.,50.,100.):
                expected=special.expn(int(n),x)
                if n==100.:
                    # Independent 70-digit mpmath reference; SciPy differs by 1.3e-7.
                    expected[x==50.]=EXPN_100_50
                np.testing.assert_allclose(h.expn(n,x),expected,rtol=3e-12,atol=0.)
            for n in (1.,2.,5.):
                np.testing.assert_allclose(n*h.expn(n+1,x[:5]),np.exp(-x[:5])-x[:5]*h.expn(n,x[:5]),rtol=3e-12,atol=1e-16)
            self.assertEqual(h.riemann_zeta(100.),1.)
            self.assertGreater(h.zetac(100.),0.)

    def pairs(self,path):
        return _generated.Integrals(C.CDLL(str(path)))

    def test_paired_references_scalar_array_and_endpoints(self):
        x=np.array([-np.inf,-100.,-16.,-1.,-0.,0.,.1,1.,16.,100.,np.inf,np.nan])
        for path,_,_ in self.builds:
            f=self.pairs(path)
            for name,keys in [('sici',('si','ci')),('shichi',('shi','chi'))]:
                result=getattr(f,name+'_array')(x)
                self.assertEqual(result.status,0)
                wanted=getattr(special,name)(x)
                for key,expected in zip(keys,wanted):
                    np.testing.assert_allclose(result.outputs[key],expected,rtol=5e-12,atol=3e-14)
                    singles=[getattr(f,name)(float(v)) for v in x]
                    self.assertTrue(all(r.status==0 for r in singles))
                    np.testing.assert_equal(result.outputs[key],[r.outputs[key] for r in singles])
                zero=getattr(f,name)(-0.)
                self.assertTrue(np.signbit(zero.outputs[keys[0]]))
                empty=getattr(f,name+'_array')([])
                self.assertEqual(empty.status,0)
                self.assertTrue(all(a.shape==(0,) for a in empty.outputs.values()))

    def test_paired_buffers_layouts_and_c_errors(self):
        for path,_,_ in self.builds:
            f=self.pairs(path)
            for name,keys in [('sici',('si','ci')),('shichi',('shi','chi'))]:
                fn=getattr(f,name+'_array')
                for bad in ([1.,2.],1+2j,'x'):
                    with self.assertRaises((TypeError,ValueError)):getattr(f,name)(bad)
                x=np.arange(1.,7.)[::2];x.flags.writeable=False
                expected=fn(x).outputs
                for values in (x,x.astype('>f8')):
                    out={k:np.empty(3) for k in keys}
                    actual=fn(values,out=out)
                    for k in keys:
                        self.assertIs(actual.outputs[k],out[k])
                        np.testing.assert_equal(actual.outputs[k],expected[k])
                same=np.empty(3)
                for out in ({keys[0]:same,keys[1]:same},
                            {keys[0]:np.empty(2)},
                            {keys[0]:np.empty(3,dtype=np.float32)},
                            {keys[0]:np.empty(6)[::2]}):
                    with self.assertRaises((TypeError,ValueError)):fn(x,out=out)
                values=np.arange(1.,4.)
                with self.assertRaises(ValueError):fn(values,out={keys[0]:values})
                for bad in (np.ones((2,2)),[1+2j],['x']):
                    with self.assertRaises((TypeError,ValueError)):fn(bad)
                raw=f._functions[name+'_array'];status=C.c_int(-1)
                a=np.full(3,77.);b=np.full(3,88.)
                ptr=lambda a:a.ctypes.data_as(C.c_void_p)
                raw(-1,ptr(values),ptr(a),ptr(b),C.byref(status))
                self.assertEqual(status.value,1)
                np.testing.assert_equal(a,77.);np.testing.assert_equal(b,88.)
                raw(0,None,None,None,C.byref(status))
                self.assertEqual(status.value,0)

    def test_paired_c_and_cpp_clients(self):
        source_text='''#include "scifort.h"
int main(void) {
 double x[2]={1.,2.}, a[2],b[2],c,d; int st;
 scifort_sici_f64(x[0],&c,&d,&st); if(st) return 1;
 scifort_sici_array_f64(2,x,a,b,&st); if(st || a[0]!=c || b[0]!=d) return 2;
 scifort_shichi_f64(x[0],&c,&d,&st); if(st) return 3;
 scifort_shichi_array_f64(2,x,a,b,&st); if(st || a[0]!=c || b[0]!=d) return 4;
 return 0;
}
'''
        for path,meta,_ in self.builds:
            env=os.environ.copy();env['PATH']=os.pathsep.join([str(path.parent),*meta['dll_directories'],env.get('PATH','')])
            with tempfile.TemporaryDirectory(dir=core.ROOT/'build') as folder:
                p=Path(folder);source=p/'client.c';source.write_text(source_text,encoding='ascii')
                for compiler,std in [('gcc','c11'),('g++','c++17')]:
                    exe=p/(compiler+'.exe')
                    core.run([compiler,'-std='+std,'-Wall','-Wextra','-Werror','-I',core.ROOT/'include',source,path,'-o',exe])
                    core.run([exe],env=env)


if __name__=='__main__':
    unittest.main()
