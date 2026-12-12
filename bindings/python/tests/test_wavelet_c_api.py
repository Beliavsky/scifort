# SPDX-License-Identifier: MIT
"""Wavelet callbacks, variable peak results and native/C/Python agreement."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import signal
from build_library import ROOT
from scifort import _generated
from scifort.signal import Signal
import test_quadrature_c_api as fixture


def ricker(points,width):
    x=(np.arange(int(np.ceil(points)))-(points-1)/2)/width
    return 2/(np.sqrt(3*width)*np.pi**.25)*(1-x*x)*np.exp(-x*x/2)


def morlet(points,width,omega=5.):
    x=(np.arange(int(np.ceil(points)))-(points-1)/2)/width
    return np.pi**(-.25)/np.sqrt(width)*np.exp(-x*x/2+1j*omega*x)


def cwt(x,widths,kernel):
    return np.array([np.convolve(x,kernel(min(10*w,len(x)),w)[::-1].conj(),mode='same') for w in widths])


class WaveletTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/signal_cwt_peaks_generated.f90')
    build_label='wavelet-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw=_generated.Signal_cwt_peaks(cls.library)
        cls.api=Signal({'signal_cwt_peaks':cls.raw})

    def assert_values(self,actual,expected):
        np.testing.assert_allclose(actual,expected,rtol=3e-12,atol=3e-13)

    def test_samples_transforms_layouts_and_fractional_points(self):
        for points in (.5,1.,2.5,9.):
            self.assert_values(self.api.ricker_wavelet(points,.7),ricker(points,.7))
            self.assert_values(self.api.morlet2_wavelet(points,.7),morlet(points,.7))
        x=np.sin(np.arange(31.)/3);widths=np.array([.25,.35,1.,2.])
        for xx in (x,x[::-1],x.astype('>f8'),x*(1+.3j)):
            self.assert_values(self.api.cwt_morlet2(xx,widths,omega0=3.5),
                cwt(xx,widths,lambda p,w:morlet(p,w,3.5)))
            self.assert_values(self.api.cwt_complex_wavelet(xx,widths,morlet),cwt(xx,widths,morlet))
            if not np.iscomplexobj(xx):
                self.assert_values(self.api.cwt_ricker(xx,widths),cwt(xx,widths,ricker))
                self.assert_values(self.api.cwt_wavelet(xx,widths,ricker),cwt(xx,widths,ricker))

    def test_peak_references_and_capacity_metadata(self):
        # Off-grid centers avoid symmetric, nearly tied neighboring ridge maxima.
        t=np.arange(127.);x=np.exp(-.5*((t-30.2)/3)**2)+2*np.exp(-.5*((t-88.4)/5)**2)
        widths=np.arange(1.,10.)
        for opts in ({},dict(max_distances=widths/3,gap_thresh=2.,min_length=3,
                            min_snr=.5,noise_perc=20.,window_size=15)):
            expected=signal.find_peaks_cwt(x,widths,wavelet=ricker,**opts)
            np.testing.assert_array_equal(self.api.find_peaks_cwt(x,widths,**opts),expected)
            np.testing.assert_array_equal(self.api.find_peaks_cwt(x,widths,wavelet=ricker,**opts),expected)
        for xx in (x,x*(1+.3j)):
            for custom in (None,morlet):
                options=dict(wavelet=custom,min_snr=.5,min_length=2)
                coeff=self.api.cwt_morlet2(xx,widths) if custom is None else self.api.cwt_complex_wavelet(xx,widths,custom)
                expected=self.api.find_peaks_cwt_magnitude(coeff,widths,min_snr=.5,min_length=2)
                np.testing.assert_array_equal(self.api.find_peaks_cwt_complex(xx,widths,**options),expected)
        full=self.raw.find_peaks_cwt(x,widths,n_value1=len(x))
        self.assertEqual(full.status,0);used=full.outputs['value_used1'];self.assertGreater(used,0)
        short=self.raw.find_peaks_cwt(x,widths,n_value1=0)
        self.assertEqual(short.status,9);self.assertEqual(short.outputs['value_used1'],used)
        exact=self.raw.find_peaks_cwt(x,widths,n_value1=used)
        self.assertEqual(exact.status,0)
        np.testing.assert_array_equal(exact.outputs['value'],full.outputs['value'][:used])
        # Native capacity inequalities permit extra max-distance entries.
        np.testing.assert_array_equal(self.api.find_peaks_cwt(x,widths,max_distances=np.r_[widths/4,99.]),
                                      self.api.find_peaks_cwt(x,widths))

    def test_every_generated_numerical_entry(self):
        entries=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_cwt_peaks.json').read_text())['entries']
        x=np.cos(np.arange(31.)/4);widths=np.array([.25,1.,2.])
        for entry in entries:
            name=entry['name'];options={}
            if name in ('ricker_wavelet','morlet2_wavelet'):options=dict(points=3.5,width=.7,n_value1=4)
            elif name=='find_peaks_cwt_magnitude':
                options=dict(coefficients=cwt(x,widths,morlet),widths=widths,n_value1=x.size)
            else:
                xx=x*(1+.2j) if name.endswith('_complex') else x
                options=dict(x=xx,widths=widths,n_value1=widths.size,n_value2=x.size)
                if name.startswith('find_peaks'):options=dict(x=xx,widths=widths,n_value1=x.size)
                if 'wavelet' in entry.get('callback_adapters',{}):
                    kernel=morlet if 'complex' in name else ricker
                    options['wavelet']=lambda v,kernel=kernel:kernel(*v)
            r=getattr(self.raw,name)(**options);self.assertEqual(r.status,0,(name,r.status))
        self.assertEqual(len(entries),12)

    def test_errors_callback_identity_and_protected_outputs(self):
        for action in (lambda:self.api.cwt_ricker([], [1.]),lambda:self.api.cwt_ricker([1.],[]),
                       lambda:self.api.cwt_ricker([np.nan],[1.]),
                       lambda:self.api.cwt_morlet2([1.],[0.]),
                       lambda:self.api.ricker_wavelet(np.inf,1.),
                       lambda:self.api.ricker_wavelet(2.,0.),
                       lambda:self.api.cwt_wavelet([1.],[1.],None),
                       lambda:self.api.find_peaks_cwt([1.,2.],[1.],noise_perc=101.)):
            with self.assertRaises((ValueError,TypeError)):action()
        x=np.arange(7.);widths=[.25,1.];marker=RuntimeError('identity');calls=[]
        def fail(points,width):calls.append(points);raise marker
        with self.assertRaises(RuntimeError) as caught:self.api.cwt_wavelet(x,widths,fail)
        self.assertIs(caught.exception,marker);self.assertEqual(len(calls),1)
        with self.assertRaises(ValueError):self.api.cwt_complex_wavelet(x,widths,lambda p,w:np.ones(2))
        out=np.full((2,7),-17+3j,order='F')
        def fail_raw(v):raise marker
        with self.assertRaises(RuntimeError):
            self.raw.cwt_complex_wavelet_real(x,widths,wavelet=fail_raw,
                n_value1=2,n_value2=7,out={'value':out})
        np.testing.assert_array_equal(out,-17+3j)
        self.assertEqual(self.raw.cwt_ricker(x,widths,n_value1=1,n_value2=7).status,9)

    def test_reentry_and_concurrent_callbacks(self):
        x=np.arange(13.)/10;widths=[.25,1.]
        def nested(points,width):
            self.assert_values(self.api.ricker_wavelet(2.5,.5),ricker(2.5,.5))
            return ricker(points,width)
        self.assert_values(self.api.cwt_wavelet(x,widths,nested),cwt(x,widths,ricker))
        def work(k):return self.api.cwt_complex_wavelet((k+1)*x,widths,morlet)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for k,value in enumerate(pool.map(work,range(12))):
                self.assert_values(value,cwt((k+1)*x,widths,morlet))

    def test_native_regression_programs(self):
        names=('test_signal_cwt_peaks','test_signal_cwt_custom','test_signal_cwt_complex',
               'test_signal_cwt_complex_peaks','test_signal_cwt_complex_public')
        for name in names:
            text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii')
            lines=[];skip=False
            for line in text.splitlines():
                if skip:skip=line.rstrip().endswith('&');continue
                if re.match(r'\s*use scifort_signal\s*,',line,re.I):
                    skip=line.rstrip().endswith('&');lines+=['    use scifort_signal_cwt_peaks']
                    if 'use scifort_kinds' not in text:lines+=['    use scifort_kinds, only: dp']
                else:lines.append(line)
            source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n',encoding='ascii')
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_callback_clients(self):
        header=(ROOT/'include/scifort_generated_signal_cwt_peaks.h').read_text()
        params=re.findall(r'\barg_(\w+)\b',re.search(
            r'void scifort_signal_cwt_peaks_cwt_wavelet\(([^;]+)\);',header)[1])
        values=dict(n_x1='5',n_widths1='1',n_value1='1',n_value2='5',x='x',widths='widths',
                    wavelet='kernel',wavelet_context='&calls',status='&status',value='y')
        call='scifort_signal_cwt_peaks_cwt_wavelet('+','.join(values[n] for n in params)+');'
        text='''#include "scifort_generated_signal_cwt_peaks.h"
static int kernel(int n,const double*x,int m,double*y,void*p){
 int i;(*(int*)p)++; if(n!=2 || x[0]!=3 || m!=3) return 1;
 for(i=0;i<m;i++) y[i]=1;
 return 0;
}
int main(void){int calls=0,status=0;double x[5]={1,2,3,4,5},widths[1]={.3},y[5]={0};
'''+call+'''
if(status || calls!=1 || y[0]!=3 || y[2]!=9 || y[4]!=9) return 1;
return 0;}
'''
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_wavelet.c');source.write_text(text,encoding='ascii')
            exe=self.folder/(compiler+'_wavelet.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
