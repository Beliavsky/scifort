# SPDX-License-Identifier: MIT
"""Stable elementary probability helpers: numerical and ABI contracts."""
import unittest

import numpy as np
from scipy import special

import test_core_probability_special as core

CASES = {
    'erf': (.3,), 'erfc': (.3,), 'erfinv': (.3,), 'erfcinv': (.3,),
    'i0e': (3.,), 'i1e': (3.,), 'expm1': (.3,), 'log1p': (.3,),
    'exprel': (.3,), 'powm1': (1.2, .3), 'softplus': (.3,),
    'xlogy': (.3, .7), 'xlog1py': (.3, .7),
    'boxcox': (1.2, .3), 'boxcox1p': (.2, .3),
    'inv_boxcox': (.2, .3), 'inv_boxcox1p': (.2, .3),
}


def reference(name, args):
    if name == 'softplus':
        return np.logaddexp(0., args[0])
    return getattr(special, name)(*args)


class StabilitySpecialTests(core.CoreProbabilitySpecialTests):
    cases = CASES
    case_count = 17
    native_test = 'test/test_stability_special_c_api.f90'
    reference = staticmethod(reference)

    def test_existing_distribution_helper_compatibility(self):
        super().test_existing_distribution_helper_compatibility()
        previous = core.CoreProbabilitySpecialTests()
        previous.builds = self.builds
        previous.test_reference_values_and_broadcasting()
        previous.test_endpoints_invalid_parameters_and_nan()
        previous.test_tails_round_trips_and_identities()

    def test_endpoints_invalid_parameters_and_nan(self):
        checks = [
            ('erf', (-np.inf,), -1.), ('erf', (np.inf,), 1.),
            ('erfc', (-np.inf,), 2.), ('erfc', (np.inf,), 0.),
            ('erfinv', (-1.,), -np.inf), ('erfinv', (1.,), np.inf),
            ('erfcinv', (0.,), np.inf), ('erfcinv', (2.,), -np.inf),
            ('i0e', (0.,), 1.), ('i0e', (np.inf,), 0.),
            ('i0e', (-np.inf,), 0.), ('i1e', (0.,), 0.),
            ('i1e', (np.inf,), 0.), ('i1e', (-np.inf,), -0.),
            ('expm1', (0.,), 0.), ('expm1', (-np.inf,), -1.),
            ('expm1', (np.inf,), np.inf), ('log1p', (-1.,), -np.inf),
            ('log1p', (np.inf,), np.inf), ('exprel', (0.,), 1.),
            ('exprel', (-np.inf,), 0.), ('exprel', (np.inf,), np.inf),
            ('exprel', (710.,), np.inf), # Preserved native early-overflow limit.
            ('softplus', (-np.inf,), 0.), ('softplus', (np.inf,), np.inf),
            ('powm1', (np.nan,0.), 0.), ('powm1', (1.,np.nan), 0.),
            ('powm1', (0.,2.), -1.), ('powm1', (0.,-2.), np.inf),
            ('powm1', (-2.,2.), 3.), ('powm1', (-2.,3.), -9.),
            ('xlogy', (0.,0.), 0.), ('xlogy', (0.,-1.), 0.),
            ('xlogy', (1.,0.), -np.inf), ('xlogy', (-1.,0.), np.inf),
            ('xlogy', (0.,np.nan), np.nan), ('xlog1py', (0.,np.nan), np.nan),
            ('xlog1py', (0.,-2.), 0.), ('xlog1py', (1.,-1.), -np.inf),
            ('xlog1py', (-1.,-1.), np.inf),
            ('boxcox', (0.,2.), -.5), ('boxcox', (0.,0.), -np.inf),
            ('boxcox', (0.,-2.), -np.inf), ('boxcox1p', (-1.,2.), -.5),
            ('boxcox1p', (-1.,0.), -np.inf), ('boxcox1p', (-1.,-2.), -np.inf),
            ('inv_boxcox', (-.5,2.), 0.), ('inv_boxcox', (.5,-2.), np.inf),
            ('inv_boxcox1p', (-.5,2.), -1.), ('inv_boxcox1p', (.5,-2.), np.inf),
        ]
        invalid = [('erfinv',(1.1,)), ('erfcinv',(-.1,)), ('erfcinv',(2.1,)),
                   ('log1p',(-1.1,)), ('powm1',(-2.,.5)), ('xlogy',(1.,-1.)),
                   ('xlog1py',(1.,-1.1)), ('boxcox',(-1.,.3)),
                   ('boxcox1p',(-1.1,.3)), ('inv_boxcox',(-1.,2.)),
                   ('inv_boxcox1p',(-1.,2.))]
        for _,_,api in self.builds:
            for name,args,wanted in checks:
                with self.subTest(name=name,args=args):
                    np.testing.assert_equal(getattr(api.special,name)(*args),wanted)
            for name,args in invalid:
                self.assertTrue(np.isnan(getattr(api.special,name)(*args)),name)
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
            for name in ('erf','erfc'):
                grid = np.array([-25.,-8.,-.1,0.,.1,8.,25.])
                np.testing.assert_allclose(getattr(h,name)(grid),getattr(special,name)(grid),rtol=5e-14,atol=0.)
            for name in ('i0e','i1e'):
                grid = np.array([-1000.,-101.,-100.,-3.,0.,3.,100.,101.,1000.,1e6])
                np.testing.assert_allclose(getattr(h,name)(grid),getattr(special,name)(grid),rtol=8e-14,atol=0.)
            values = np.array([-.99,-.5,0.,.5,.99])
            np.testing.assert_allclose(h.erf(h.erfinv(values)),values,rtol=2e-14,atol=1e-15)
            probabilities = np.array([1e-250,1e-100,1e-20,.5,1.,1.5])
            np.testing.assert_allclose(h.erfc(h.erfcinv(probabilities)),probabilities,rtol=3e-12,atol=0.)
            tiny = np.array([-1e-100,-1e-20,0.,1e-20,1e-100])
            for name in ('expm1','log1p','exprel'):
                np.testing.assert_allclose(getattr(h,name)(tiny),getattr(special,name)(tiny),rtol=5e-15,atol=0.)
            logs = np.array([-1000.,-100.,0.,100.,1000.])
            np.testing.assert_allclose(h.softplus(logs),np.logaddexp(0.,logs),rtol=3e-15,atol=0.)
            bases = np.array([1.-1e-12,1.,1.+1e-12,1.+1e-8])
            np.testing.assert_allclose(h.powm1(bases,.3),special.powm1(bases,.3),rtol=3e-14,atol=0.)
            x = np.array([1e-20,.1,1.,10.])
            for lmbda in (-2.,-1e-10,0.,1e-10,2.):
                np.testing.assert_allclose(h.boxcox(x,lmbda),special.boxcox(x,lmbda),rtol=3e-13,atol=2e-15)
                # Round trips use representable transformed values away from saturation.
                moderate = np.array([.5,1.,2.])
                np.testing.assert_allclose(h.inv_boxcox(h.boxcox(moderate,lmbda),lmbda),moderate,rtol=3e-13)
                shifted = np.array([-.5,0.,1e-20,.5])
                np.testing.assert_allclose(h.boxcox1p(shifted,lmbda),special.boxcox1p(shifted,lmbda),rtol=3e-13,atol=0.)
                np.testing.assert_allclose(h.inv_boxcox1p(h.boxcox1p(shifted,lmbda),lmbda),shifted,rtol=3e-13,atol=0.)
            np.testing.assert_array_equal(h.boxcox([1.,2.],lmbda=.3),h.boxcox([1.,2.],.3))
            np.testing.assert_allclose(h.xlogy(x,.7),special.xlogy(x,.7),rtol=3e-15)
            np.testing.assert_allclose(h.xlog1py(x,1e-20),special.xlog1py(x,1e-20),rtol=3e-15)
            self.assertTrue(np.all(np.diff(h.softplus(logs))>=0.))


if __name__ == '__main__':
    unittest.main()
