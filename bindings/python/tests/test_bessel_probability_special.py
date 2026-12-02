# SPDX-License-Identifier: MIT
"""Error/Bessel probability normalizers: numerical and foreign-call contracts."""
import unittest

import numpy as np
from scipy import special

import test_core_probability_special as core
import test_gamma_probability_special as gamma

CASES = {
    'dawsn': (.3,), 'erfi': (.3,), 'erfcx': (.3,),
    'i0': (2.3,), 'i1': (2.3,), 'j0': (.7,), 'j1': (.7,),
    'k0': (2.3,), 'k0e': (2.3,), 'k1': (2.3,), 'k1e': (2.3,),
    'y0': (.7,), 'y1': (.7,), 'iv': (1.3,2.4), 'ive': (1.3,2.4),
    'kn': (2.,2.4), 'kv': (1.3,2.4), 'kve': (1.3,2.4), 'yn': (2.,2.4),
    'besseli_ratio': (1.3,2.4), 'log_besseli_scaled': (1.3,2.4),
    'log_besselk': (1.3,2.4), 'log_besselk_scaled': (1.3,2.4),
    'log_besselk_order_derivative': (1.3,2.4), 'besselk_log_derivative_x': (1.3,2.4),
}
# Independent mpmath 1.3.0 order derivatives at 70 decimal digits.
ORDER_DERIVATIVE_REFERENCES = {
    (1.3, 2.4): 0.45008248539602796,
    (1.31, 2.4): 0.4533880443421849,
    (1.3, 2.4099999999999997): 0.4485205009996756,
}


def reference(name, args):
    values = list(args)
    if name in ('kn','yn'):
        n = values[0]
        if not np.isfinite(n) or n != np.trunc(n) or abs(n)>2147483647:
            return np.nan
        values[0] = int(n)
    nu,x = values if len(values)==2 else (None,values[0])
    if name == 'besseli_ratio':
        return special.ive(nu+1,x)/special.ive(nu,x)
    if name == 'log_besseli_scaled':
        return np.log(special.ive(nu,x))
    if name == 'log_besselk':
        return np.log(special.kv(nu,x))
    if name == 'log_besselk_scaled':
        return np.log(special.kve(nu,x))
    if name == 'besselk_log_derivative_x':
        return special.kvp(nu,x)/special.kv(nu,x)
    if name == 'log_besselk_order_derivative':
        return ORDER_DERIVATIVE_REFERENCES[tuple(values)]
    return getattr(special,name)(*values)


class BesselProbabilitySpecialTests(core.CoreProbabilitySpecialTests):
    cases = CASES
    case_count = 25
    native_test = 'test/test_bessel_probability_special_c_api.f90'
    reference = staticmethod(reference)

    def test_existing_distribution_helper_compatibility(self):
        previous = gamma.GammaProbabilitySpecialTests()
        previous.builds = self.builds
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
            for name in ('kn','yn'):
                fn = getattr(api.special,name)
                for bad in (1.5,np.nan,np.inf,-np.inf,2147483648.,-2147483648.,1e100):
                    self.assertTrue(np.isnan(fn(bad,2.4)),(name,bad))
                    np.testing.assert_equal(fn([2.,bad],2.4),[fn(2.,2.4),np.nan])
                    self.assertTrue(np.all(np.isnan(fn(bad,[2.4,2.5]))))
            self.assertEqual(api.special.kn(2147483647.,0.),np.inf)
            self.assertEqual(api.special.kn(-2147483647.,0.),np.inf)
            self.assertEqual(api.special.yn(2147483647.,0.),-np.inf)
            self.assertEqual(api.special.yn(-2147483647.,0.),np.inf)

    def test_endpoints_invalid_parameters_and_nan(self):
        checks = [
            ('dawsn',(np.inf,),0.), ('dawsn',(-np.inf,),-0.),
            ('erfi',(np.inf,),np.inf), ('erfi',(-np.inf,),-np.inf),
            ('erfcx',(np.inf,),0.), ('erfcx',(-np.inf,),np.inf),
            ('i0',(0.,),1.), ('i1',(0.,),0.), ('j0',(0.,),1.), ('j1',(0.,),0.),
            ('i0',(np.inf,),np.nan), ('i1',(np.inf,),np.nan),
            ('j0',(np.inf,),np.nan), ('j1',(np.inf,),np.nan),
            ('y0',(0.,),-np.inf), ('y1',(0.,),-np.inf),
            ('y0',(-1.,),np.nan), ('y1',(-1.,),np.nan),
            ('y0',(np.inf,),np.nan), ('y1',(np.inf,),np.nan),
            ('k0',(0.,),np.inf), ('k1',(0.,),np.inf),
            ('k0e',(0.,),np.inf), ('k1e',(0.,),np.inf),
            ('k0',(-1.,),np.nan), ('k1',(-1.,),np.nan),
            ('k0',(np.inf,),0.), ('k1',(np.inf,),0.),
            ('k0e',(np.inf,),0.), ('k1e',(np.inf,),0.),
            ('iv',(0.,0.),1.), ('iv',(1.,0.),0.), ('ive',(0.,0.),1.),
            ('iv',(.5,-1.),np.nan), ('ive',(.5,-1.),np.nan),
            ('iv',(1.,np.inf),np.nan), ('ive',(1.,np.inf),np.nan),
            ('kv',(1.3,0.),np.inf), ('kn',(2.,0.),np.inf),
            ('kv',(1.3,np.inf),0.), ('kve',(1.3,np.inf),np.nan),
            ('yn',(-1.,0.),np.inf), ('yn',(2.,0.),-np.inf),
            ('yn',(2.,np.inf),np.nan),
            ('besseli_ratio',(0.,0.),0.), ('log_besseli_scaled',(0.,0.),0.),
            ('log_besseli_scaled',(1.,0.),-np.inf),
            ('log_besseli_scaled',(-1.,2.),np.nan), ('besseli_ratio',(-1.,2.),np.nan),
            ('log_besseli_scaled',(0.,np.inf),np.nan),
            ('log_besselk',(1.3,0.),np.inf), ('log_besselk',(1.3,np.inf),-np.inf),
            ('log_besselk_scaled',(1.3,np.inf),-np.inf),
            ('log_besselk_order_derivative',(0.,2.4),0.),
            ('log_besselk_order_derivative',(1.3,0.),np.nan),
            ('log_besselk_order_derivative',(1.3,np.inf),np.nan),
            ('besselk_log_derivative_x',(1.3,0.),np.nan),
            ('besselk_log_derivative_x',(1.3,np.inf),np.nan),
        ]
        for _,_,api in self.builds:
            for name,args,wanted in checks:
                with self.subTest(name=name,args=args):
                    np.testing.assert_equal(getattr(api.special,name)(*args),wanted)
            for name,args in CASES.items():
                fn = getattr(api.special,name)
                for j in range(len(args)):
                    values = list(args); values[j] = np.nan
                    self.assertTrue(np.isnan(fn(*values)),(name,j))
                    values[j] = [args[j],np.nan]
                    np.testing.assert_equal(fn(*values),[fn(*args),np.nan])

    def test_tails_round_trips_and_identities(self):
        for _,_,api in self.builds:
            h = api.special
            grid = np.array([-10.,-6.,-1.,-.1,0.,.1,1.,6.,10.])
            for name in ('dawsn','erfi','erfcx'):
                np.testing.assert_allclose(getattr(h,name)(grid),getattr(special,name)(grid),rtol=2e-12,atol=1e-15)
            x = np.array([.1,1.,10.,100.,1000.])
            for name in ('k0e','k1e'):
                np.testing.assert_allclose(getattr(h,name)(x),getattr(special,name)(x),rtol=3e-12,atol=0.)
            for name in ('iv','ive','kv','kve'):
                for nu in (.5,1.3,5.,-.5,-1.3):
                    np.testing.assert_allclose(getattr(h,name)(nu,x[:3]),getattr(special,name)(nu,x[:3]),rtol=3e-11,atol=3e-14)
            moderate = np.array([.1,1.,5.,10.])
            np.testing.assert_allclose(h.log_besselk(1.3,moderate),np.log(special.kv(1.3,moderate)),rtol=5e-12,atol=3e-13)
            np.testing.assert_allclose(h.log_besselk_scaled(1.3,[1000.,10000.]),np.log(special.kve(1.3,[1000.,10000.])),rtol=3e-14,atol=3e-14)
            np.testing.assert_allclose(h.log_besseli_scaled(1.3,[1000.,10000.]),np.log(special.ive(1.3,[1000.,10000.])),rtol=3e-14,atol=3e-14)
            np.testing.assert_allclose(h.besseli_ratio(1.3,moderate),special.ive(2.3,moderate)/special.ive(1.3,moderate),rtol=3e-12)
            np.testing.assert_allclose(h.iv(1.3,moderate)*np.exp(-moderate),h.ive(1.3,moderate),rtol=4e-15)
            np.testing.assert_allclose(h.kv(1.3,moderate)*np.exp(moderate),h.kve(1.3,moderate),rtol=3e-14)
            np.testing.assert_array_equal(h.kv(-1.3,moderate),h.kv(1.3,moderate))
            np.testing.assert_allclose(h.yn(-3.,moderate),-h.yn(3.,moderate),rtol=0.,atol=0.)
            np.testing.assert_allclose(h.iv(3.,-moderate),-h.iv(3.,moderate),rtol=0.,atol=0.)
            np.testing.assert_allclose(h.log_besselk_order_derivative(-1.3,moderate),-h.log_besselk_order_derivative(1.3,moderate),rtol=0.,atol=0.)
            np.testing.assert_allclose(h.besselk_log_derivative_x(1.3,moderate),special.kvp(1.3,moderate)/special.kv(1.3,moderate),rtol=5e-12)
            np.testing.assert_allclose(h.erfcx([50.,1000.]),special.erfcx([50.,1000.]),rtol=5e-14)
            self.assertTrue(np.all((h.besseli_ratio(1.3,x)>0.) & (h.besseli_ratio(1.3,x)<1.)))


if __name__ == '__main__':
    unittest.main()
