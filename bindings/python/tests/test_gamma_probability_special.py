# SPDX-License-Identifier: MIT
"""Real gamma/combinatorial/hypergeometric probability ABI contracts."""
import math
import unittest

import numpy as np
from scipy import special

import test_core_probability_special as core
import test_stability_special as stability

CASES = {
    'gamma': (2.5,), 'gammasgn': (-.4,), 'loggamma': (2.5,),
    'multigammaln': (3.5, 3.), 'rgamma': (2.5,), 'beta': (2.5,3.5),
    'binom': (5.5,2.1), 'poch': (2.5,1.2), 'polygamma': (2.,1.3),
    'comb': (6.,2.), 'factorial': (5.5,), 'factorial2': (8.,),
    'factorialk': (8.,3.), 'perm': (6.,2.),
    'hyp0f1': (2.5,.4), 'hyp1f1': (1.2,2.3,.4),
    'hyp2f1': (1.2,.7,2.3,.2), 'hyperu': (2.3,1.7,4.2), 'owens_t': (.7,.3),
}
# Independent 70-digit mpmath 1.3.0 hyperu references for exact binary64 inputs.
HYPERU_REFERENCES = {
    (2.3, 1.7, 4.2): 0.020134246423386407,
    (2.3099999999999996, 1.7, 4.2): 0.019733430778730864,
    (2.3, 1.71, 4.2): 0.020204057569254686,
    (2.3, 1.7, 4.21): 0.020045744036908078,
    (-3.0, 2.5, 0.7): -12.572000000000001,
    (3.5, -2.0, 100.0): 8.057064598760112e-08,
}

INTEGERS = {'multigammaln': (1,), 'polygamma': (0,), 'factorial2': (0,), 'factorialk': (0,1)}


def reference(name, args):
    values = list(args)
    for j in INTEGERS.get(name, ()):
        v = values[j]
        maximum = 2147483646 if name in ('polygamma','multigammaln') else 2147483647
        if not np.isfinite(v) or v != np.trunc(v) or v < -2147483647 or v > maximum:
            return np.nan
        values[j] = int(v)
    if name == 'hyperu':
        # SciPy 1.15.3 has larger errors for some reviewed ordinary fixtures.
        # Keep independent fixed references rather than relaxing native budgets.
        return HYPERU_REFERENCES[tuple(values)]
    return getattr(special,name)(*values)


class GammaProbabilitySpecialTests(core.CoreProbabilitySpecialTests):
    cases = CASES
    case_count = 19
    native_test = 'test/test_gamma_probability_special_c_api.f90'
    reference = staticmethod(reference)

    def test_existing_distribution_helper_compatibility(self):
        super().test_existing_distribution_helper_compatibility()
        for cls in (core.CoreProbabilitySpecialTests, stability.StabilitySpecialTests):
            previous = cls()
            previous.builds = self.builds
            for method in ('test_reference_values_and_broadcasting',
                           'test_buffers_layouts_and_call_errors',
                           'test_endpoints_invalid_parameters_and_nan',
                           'test_tails_round_trips_and_identities',
                           'test_native_c_and_c_cpp_clients'):
                getattr(previous,method)()

    def test_integer_conversion_guards(self):
        for _,_,api in self.builds:
            for name,indices in INTEGERS.items():
                fn = getattr(api.special,name)
                for j in indices:
                    for bad in (1.5,np.nan,np.inf,-np.inf,2147483648.,-2147483648.,1e100):
                        args = list(CASES[name]); args[j] = bad
                        self.assertTrue(np.isnan(fn(*args)),(name,j,bad))
                        args[j] = [CASES[name][j],bad]
                        np.testing.assert_equal(fn(*args),[fn(*CASES[name]),np.nan])
                        if j > 0:
                            args = list(CASES[name]); args[0] = [args[0],args[0]]; args[j] = bad
                            self.assertTrue(np.all(np.isnan(fn(*args))), (name,j,bad))
            self.assertTrue(np.isnan(api.special.polygamma(2147483647.,1.)))
            self.assertTrue(np.isnan(api.special.multigammaln(1.,2147483647.)))
            # Boundary guards must reject without allocating huge polygamma work arrays.
            self.assertTrue(np.isnan(api.special.polygamma(2147483647.,-20.5)))
            np.testing.assert_equal(api.special.polygamma(2147483646.,1.),-np.inf)
            np.testing.assert_equal(api.special.polygamma(2147483646.,np.inf),-0.)
            self.assertEqual(api.special.multigammaln(np.inf,2147483646.),np.inf)
            self.assertEqual(api.special.factorial2(-2147483647.),0.)
            self.assertEqual(api.special.factorialk(-2147483647.,1.),0.)
            self.assertTrue(np.isnan(api.special.polygamma(-2147483647.,1.)))
            self.assertTrue(np.isnan(api.special.multigammaln(1.,2147483646.)))
            self.assertEqual(api.special.factorialk(2147483647.,2147483647.),2147483647.)

    def test_endpoints_invalid_parameters_and_nan(self):
        checks = [
            ('gamma',(0.,),np.inf), ('gamma',(-0.,),-np.inf),
            ('gamma',(-2.,),np.nan), ('gamma',(np.inf,),np.inf),
            ('gamma',(-np.inf,),np.nan), ('gammasgn',(0.,),1.),
            ('gammasgn',(-0.,),-1.), ('gammasgn',(-2.,),np.nan),
            ('loggamma',(0.,),np.inf), ('loggamma',(-.4,),np.nan),
            ('rgamma',(0.,),0.), ('rgamma',(-0.,),-0.),
            ('rgamma',(-2.,),0.), ('rgamma',(np.inf,),0.),
            ('rgamma',(-np.inf,),0.),
            ('multigammaln',(1.,3.),np.nan), ('multigammaln',(2.,0.),np.nan),
            ('multigammaln',(np.inf,3.),np.inf),
            ('beta',(0.,2.),np.inf), ('binom',(-2.,1.),np.nan),
            ('binom',(2.,3.),0.), ('poch',(np.nan,0.),1.),
            ('polygamma',(1.,-2.),np.inf), ('polygamma',(2.,-2.),-np.inf),
            ('polygamma',(2.,np.inf),-0.), ('polygamma',(-1.,2.),np.nan),
            ('comb',(np.nan,2.),0.), ('comb',(2.,np.nan),0.),
            ('perm',(np.nan,2.),0.), ('perm',(2.,np.nan),0.),
            ('factorial',(-.5,),0.), ('factorial',(0.,),1.),
            ('factorial',(171.,),np.inf), ('factorial2',(-1.,),0.),
            ('factorial2',(0.,),1.), ('factorialk',(0.,3.),1.),
            ('factorialk',(8.,0.),np.nan),
            ('hyp0f1',(np.nan,0.),1.), ('hyp0f1',(0.,.2),np.nan),
            ('hyp1f1',(0.,2.,.3),1.), ('hyp1f1',(1.,0.,.3),np.inf),
            ('hyp2f1',(np.nan,2.,3.,0.),1.), ('hyp2f1',(0.,2.,np.nan,.3),1.),
            ('hyperu',(1.,1.,-1.),np.nan), ('hyperu',(0.,3.,0.),1.),
            ('hyperu',(2.,1.,np.inf),0.), ('owens_t',(.7,0.),0.),
            ('owens_t',(np.inf,.5),0.),
        ]
        for _,_,api in self.builds:
            for name,args,wanted in checks:
                with self.subTest(name=name,args=args):
                    np.testing.assert_equal(getattr(api.special,name)(*args),wanted)
            for name,args in CASES.items():
                fn = getattr(api.special,name)
                for j in range(len(args)):
                    values = list(args); values[j] = np.nan
                    wanted = 0. if name in ('comb','perm') else np.nan
                    np.testing.assert_equal(fn(*values),wanted)
                    values[j] = [args[j],np.nan]
                    np.testing.assert_equal(fn(*values),[fn(*args),wanted])

    def test_tails_round_trips_and_identities(self):
        for _,_,api in self.builds:
            h = api.special
            x = np.array([.1,.5,1.2,2.5,10.])
            np.testing.assert_allclose(h.gamma(x+1),x*h.gamma(x),rtol=2e-14)
            np.testing.assert_allclose(h.gamma(x)*h.rgamma(x),1.,rtol=3e-15)
            np.testing.assert_allclose(h.loggamma(x),h.gammaln(x),rtol=0.,atol=0.)
            np.testing.assert_allclose(h.beta(x,2.5),h.beta(2.5,x),rtol=3e-15)
            np.testing.assert_allclose(h.poch(x,1.),x,rtol=3e-15)
            for n in (1,2,5,10):
                expected = (-1.)**(n+1)*math.factorial(n)*special.zeta(n+1,x)
                np.testing.assert_allclose(h.polygamma(n,x),expected,rtol=5e-13,atol=0.)
            np.testing.assert_array_equal(h.comb([5.,8.],2.),[10.,28.])
            np.testing.assert_allclose(h.perm([5.,8.],2.),[20.,56.],rtol=2e-15)
            np.testing.assert_allclose(h.factorial([100.,170.5]),special.factorial([100.,170.5]),rtol=8e-14)
            np.testing.assert_allclose(h.factorial2(300.),float(2**150*math.factorial(150)),rtol=5e-15)
            for name,args in (
                ('hyp0f1',(2.5,-10.)), ('hyp1f1',(1.2,2.3,-10.)),
                ('hyp1f1',(-3.,2.5,1.)), ('hyp2f1',(-3.,.7,2.3,1.5)),
                ('hyp2f1',(1.2,.7,2.3,-2.)), ('hyperu',(-3.,2.5,.7)),
                ('hyperu',(3.5,-2.,100.))):
                np.testing.assert_allclose(getattr(h,name)(*args),reference(name,args),rtol=5e-11,atol=3e-14)
            grid = np.array([-10.,-2.,-.1,0.,.1,2.,10.])
            np.testing.assert_allclose(h.hyp1f1(2.,2.,grid),np.exp(grid),rtol=4e-15)
            np.testing.assert_allclose(h.hyp2f1(2.,.5,2.,[.1,.5,.9]),(1.-np.array([.1,.5,.9]))**(-.5),rtol=4e-15)
            np.testing.assert_allclose(h.hyperu(0.,2.,[.1,1.,10.]),1.,rtol=0.,atol=0.)
            thresholds = np.array([0.,.1,1.,5.,10.])
            np.testing.assert_allclose(h.owens_t(thresholds,.5),special.owens_t(thresholds,.5),rtol=5e-13,atol=0.)
            np.testing.assert_array_equal(h.owens_t(-thresholds,.5),h.owens_t(thresholds,.5))
            np.testing.assert_array_equal(h.owens_t(thresholds,-.5),-h.owens_t(thresholds,.5))
            np.testing.assert_allclose(h.owens_t(0.,[.1,1.,10.]),np.arctan([.1,1.,10.])/(2*np.pi),rtol=5e-15)


if __name__ == '__main__':
    unittest.main()
