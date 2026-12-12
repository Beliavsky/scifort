# SPDX-License-Identifier: MIT
"""Python filter-design conventions over the generated production interfaces."""
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import signal
from scifort.signal import Signal
from signal_design_reference import nearest_root_comparison
import test_signal_design_c_api as design_fixture
from test_signal_design_c_api import GROUPS


class FilterDesignFacadeTests(unittest.TestCase):
    build_label='signal-design-production'
    roots=design_fixture.SignalDesignTests.roots
    setup_fixture=staticmethod(design_fixture.SignalDesignTests.setup_fixture)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        from scifort import _generated
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.signal=Signal(cls.groups)

    def assert_ba(self,actual,expected,analog=False):
        w=np.linspace(.03,2.8,51)
        response=signal.freqs if analog else signal.freqz
        np.testing.assert_allclose(response(*actual,worN=w)[1],response(*expected,worN=w)[1],
            rtol=2e-8,atol=2e-10)

    def assert_zpk(self,actual,expected):
        nearest_root_comparison(actual[0],expected[0]);nearest_root_comparison(actual[1],expected[1])
        np.testing.assert_allclose(actual[2],expected[2],rtol=2e-10,atol=2e-12)

    def test_fir_and_kaiser_parameters(self):
        api=self.signal
        for cutoff,mode in ((.25,True),(.3,False),([.2,.4],False),([.1,.3,.6],True)):
            for window in ('hamming',('kaiser',4.)):
                actual=api.firwin(11,cutoff,pass_zero=mode,window=window)
                np.testing.assert_allclose(actual,signal.firwin(11,cutoff,pass_zero=mode,window=window),
                    rtol=3e-12,atol=2e-14)
        np.testing.assert_allclose(api.firwin(13,.3,width=.08),signal.firwin(13,.3,width=.08),
            rtol=3e-12,atol=2e-14)
        for attenuation in (0.,25.,60.):
            self.assertAlmostEqual(api.kaiser_beta(attenuation),signal.kaiser_beta(attenuation))
        self.assertEqual(api.kaiserord(60.,.1),signal.kaiserord(60.,.1))
        self.assertAlmostEqual(api.kaiser_atten(31,.1),signal.kaiser_atten(31,.1))

    def test_responses_grids_and_group_delay_extensions(self):
        api=self.signal;b=[.2,.1];a=[1.,-.4]
        for grid in (0,1,17,np.array([]),np.linspace(.1,2.6,21)[::-1]):
            for whole in (False,True):
                actual=api.freqz(b,a,worN=grid,whole=whole)
                expected=signal.freqz(b,a,worN=grid,whole=whole)
                for x,y in zip(actual,expected):np.testing.assert_allclose(x,y,rtol=2e-12,atol=2e-13)
        w,h=api.freqz(b,a,worN=17,include_nyquist=True)
        np.testing.assert_allclose(w,signal.freqz(b,a,worN=17,include_nyquist=True)[0])
        self.assertEqual(api.freqz(b,worN=[])[1].size,0)
        z,p,k=signal.tf2zpk(b,a);sos=signal.tf2sos(b,a)
        for actual in (api.freqz_zpk(z,p,k,worN=29),api.sosfreqz(sos,worN=29)):
            np.testing.assert_allclose(actual[1],signal.freqz(b,a,worN=29)[1],rtol=2e-12,atol=2e-13)
        expected=signal.group_delay((b,a),w=29)[1]
        for actual in (api.group_delay((b,a),w=29),api.group_delay_zpk(z,p,k,w=29),
                       api.group_delay_sos(sos,w=29)):
            np.testing.assert_allclose(actual[1],expected,rtol=2e-11,atol=2e-12)
        w=np.linspace(.1,4.,13)
        analog=api.zpk2sos_analog([],[-1.],1.)
        np.testing.assert_allclose(api.sosfreqs(analog,w)[1],signal.freqs([1.],[1.,1.],worN=w)[1])

    def test_iir_families_modes_and_outputs(self):
        api=self.signal
        for family,args in (('butter',()),('cheby1',(1.,)),('cheby2',(35.,)),
                            ('ellip',(1.,35.)),('bessel',())):
            for analog in (False,True):
                for cutoff,btype in ((.3,'lowpass'),(.3,'highpass'),
                                     ([.2,.5],'bandpass'),([.2,.5],'bandstop')):
                    options=dict(btype=btype,analog=analog)
                    expected=getattr(signal,family)(3,*args,cutoff,**options)
                    self.assert_ba(getattr(api,family)(3,*args,cutoff,**options),expected,analog)
                    self.assert_zpk(getattr(api,family)(3,*args,cutoff,output='zpk',**options),
                        getattr(signal,family)(3,*args,cutoff,output='zpk',**options))
                    sos=getattr(api,family)(3,*args,cutoff,output='sos',**options)
                    w=np.linspace(.05,2.7,41)
                    if analog:
                        actual=api.sosfreqs(sos,w)[1];reference=signal.freqs(*expected,worN=w)[1]
                    else:
                        actual=signal.sosfreqz(sos,worN=w)[1];reference=signal.freqz(*expected,worN=w)[1]
                    np.testing.assert_allclose(actual,reference,rtol=2e-8,atol=2e-10)
        self.assert_zpk(api.butter(3,.3,output='zpk'),signal.butter(3,.3,output='zpk'))
        self.assert_ba(api.iirfilter(3,[.2,.5],rp=1.,rs=35.,ftype='ellip'),
            signal.iirfilter(3,[.2,.5],rp=1.,rs=35.,ftype='ellip'))
        self.assert_zpk(api.iirfilter(3,.3,btype='lowpass',ftype='bessel',output='zpk'),
            signal.iirfilter(3,.3,btype='lowpass',ftype='bessel',output='zpk'))
        for fs in (4.,1000.):
            self.assert_zpk(api.ellip(3,1.,35.,.15*fs,fs=fs,output='zpk'),
                signal.ellip(3,1.,35.,.15*fs,fs=fs,output='zpk'))

    def test_prototypes_orders_and_iirdesign_default(self):
        api=self.signal
        for name,args in (('buttap',()),('cheb1ap',(1.,)),('cheb2ap',(35.,)),('besselap',())):
            for n in (0,1,4):self.assert_zpk(getattr(api,name)(n,*args),getattr(signal,name)(n,*args))
        for norm in ('phase','delay','mag'):
            self.assert_zpk(api.besselap(3,norm=norm),signal.besselap(3,norm=norm))
            self.assert_zpk(api.bessel(3,.3,norm=norm,output='zpk'),
                            signal.bessel(3,.3,norm=norm,output='zpk'))
        for name in ('buttord','cheb1ord','cheb2ord','ellipord'):
            for wp,ws in ((.2,.35),([.2,.5],[.1,.6])):
                actual=getattr(api,name)(wp,ws,1.,35.);expected=getattr(signal,name)(wp,ws,1.,35.)
                self.assertEqual(actual[0],expected[0]);np.testing.assert_allclose(actual[1],expected[1],rtol=2e-11)
        self.assert_ba(api.iirdesign(.2,.35,1.,35.),signal.iirdesign(.2,.35,1.,35.))
        self.assert_ba(api.iirdesign(.2,.35,1.,35.,ftype='butter'),
                       signal.iirdesign(.2,.35,1.,35.,ftype='butter'))
        self.assert_zpk(api.iirdesign(.2,.35,1.,35.,output='zpk'),
                        signal.iirdesign(.2,.35,1.,35.,output='zpk'))

    def test_native_extensions_and_mathematical_endpoints(self):
        api=self.signal
        self.assert_ba(api.analog_iir(3,2.,family='butter'),signal.butter(3,2.,analog=True),True)
        self.assert_zpk(api.analog_iir(3,2.,family='butter',roots_only=True),
            signal.butter(3,2.,analog=True,output='zpk'))
        self.assert_zpk(api.elliptic_analog_zpk(3,1.,35.,2.),
            signal.ellip(3,1.,35.,2.,analog=True,output='zpk'))
        from scipy import special
        for m in (0.,.2,.9):
            np.testing.assert_allclose(api.elliptic_k(m),special.ellipk(m),rtol=3e-13)
            if m>0:np.testing.assert_allclose(api.elliptic_k_complement(m),special.ellipkm1(m),rtol=3e-13)
        for n in (3,12,20):
            z,p,k=api.butter(n,.3,output='zpk')
            np.testing.assert_array_equal(z,-np.ones(n))
            self.assertTrue(np.all(np.abs(p)<1.))
            np.testing.assert_allclose(signal.freqz_zpk(z,p,k,worN=[0.])[1],1.,rtol=2e-12)

    def test_transforms_and_conversions(self):
        api=self.signal;b=[.2,.1];a=[1.,.7,.3]
        for name in ('lp2lp','lp2hp','lp2bp','lp2bs'):
            options=dict(wo=1.3)
            if name in ('lp2bp','lp2bs'):options['bw']=.8
            self.assert_ba(getattr(api,name)(b,a,**options),getattr(signal,name)(b,a,**options),True)
            z,p,k=signal.tf2zpk(b,a)
            self.assert_zpk(getattr(api,name+'_zpk')(z,p,k,**options),
                getattr(signal,name+'_zpk')(z,p,k,**options))
        for coefficients in ((b,a),([.2+1e-20j,.1],[1.,.7,.3])):
            actual=api.tf2zpk(*coefficients);self.assert_zpk(actual,signal.tf2zpk(*coefficients))
            self.assert_ba(api.zpk2tf(*actual),signal.zpk2tf(*actual))
        z,p,k=signal.tf2zpk(b,a)
        for pairing in ('nearest','keep_odd','minimal'):
            actual=api.zpk2sos(z,p,k,pairing=pairing)
            expected=signal.zpk2sos(z,p,k,pairing=pairing)
            self.assert_ba(signal.sos2tf(actual),signal.sos2tf(expected))
        sos=api.tf2sos(b,a);self.assert_zpk(api.sos2zpk(sos),signal.sos2zpk(sos))
        self.assert_ba(api.sos2tf(sos),signal.sos2tf(sos))
        self.assert_ba(api.sos2tf(np.empty((0,6))),([1.],[1.]))
        self.assert_ba(api.zpk2tf([],[],2.),([2.],[1.]))
        actual=api.lp2lp([1.+1e-20j],[1.,1.])
        self.assertNotEqual(actual[0][0].imag,0.)

    def test_resonators_comb_and_gammatone(self):
        api=self.signal
        for name in ('iirnotch','iirpeak'):
            self.assert_ba(getattr(api,name)(.25,10.),getattr(signal,name)(.25,10.))
        for ftype in ('notch','peak'):
            for pass_zero in (False,True):
                self.assert_ba(api.iircomb(.25,10.,ftype=ftype,pass_zero=pass_zero),
                    signal.iircomb(.25,10.,ftype=ftype,pass_zero=pass_zero))
        for ftype in ('fir','iir'):
            self.assert_ba(api.gammatone(100.,ftype,fs=1000.),signal.gammatone(100.,ftype,fs=1000.))

    def test_validation_and_one_native_evaluation(self):
        api=self.signal
        for call in (lambda:api.butter(True,.2),lambda:api.butter(21,.2),
            lambda:api.butter(2,[.2,.3,.4]),lambda:api.butter(2,.2,output='bad'),
            lambda:api.freqz([1.],worN=True),lambda:api.freqz([1.],worN=-1),
            lambda:api.freqz([1.],worN=2**80),lambda:api.sosfreqz(np.ones((1,5))),
            lambda:api.firwin(11,[.2+1j]),lambda:api.iircomb(0.,10.),
            lambda:api.gammatone(100.,'fir',numtaps=2**80,fs=1000.)):
            with self.assertRaises((ValueError,TypeError)):call()
        class Counted:
            def __init__(self,group):self.group=group;self.calls=0
            def __getattr__(self,name):
                target=getattr(self.group,name)
                if name.startswith('_'):return target
                def call(*args,**kwargs):self.calls+=1;return target(*args,**kwargs)
                return call
        counted={g:Counted(v) for g,v in self.groups.items()};wrapped=Signal(counted)
        wrapped.butter(3,.3);wrapped.freqz([1.]);wrapped.buttap(3);wrapped.lp2bp([1.],[1.,1.])
        self.assertEqual(sum(g.calls for g in counted.values()),4)

    def test_concurrent_facades_with_shared_readonly_inputs(self):
        b=np.array([.2,.1]);b.flags.writeable=False
        expected=self.signal.freqz(b,worN=31)
        def work(_):
            for i in range(8):
                actual=self.signal.freqz(b,worN=31)
                np.testing.assert_array_equal(actual[1],expected[1])
                self.assert_ba(self.signal.butter(3,.3),signal.butter(3,.3))
                self.assert_zpk(self.signal.bessel(3,.3,norm='delay',output='zpk'),
                    signal.bessel(3,.3,norm='delay',output='zpk'))
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))


if __name__=='__main__':unittest.main()
