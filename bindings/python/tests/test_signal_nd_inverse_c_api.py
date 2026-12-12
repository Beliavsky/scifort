# SPDX-License-Identifier: MIT
"""Generated multidimensional spectral/inverse interfaces and Python layouts."""
import inspect
import json
import re
import shutil
import unittest
import warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal as reference
from scifort import _generated
from scifort.signal import Signal
from scifort._spectral import SPECTRAL_GROUPS,MULTIDIM_SPECTRAL_GROUPS
from scifort._inverse_stft import INVERSE_STFT_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

NEW_GROUPS=MULTIDIM_SPECTRAL_GROUPS+INVERSE_STFT_GROUPS


class SignalArrayTests(unittest.TestCase):
    build_label='signal-nd-inverse-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in SPECTRAL_GROUPS+NEW_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={n:getattr(_generated,n.capitalize())(cls.library) for n in SPECTRAL_GROUPS+NEW_GROUPS}
        cls.api=Signal(cls.groups)
        t=np.arange(96).reshape(2,3,16)
        cls.x=np.sin(t*.31)+t*.005;cls.y=np.cos(t*.13)

    def assert_arrays(self,actual,wanted):
        self.assertEqual(len(actual),len(wanted))
        for a,b in zip(actual,wanted):np.testing.assert_allclose(a,b,rtol=4e-11,atol=3e-12)

    def inverse_reference(self,zxx,**options):
        # Match the established native inverse-axis contract, as in
        # test/compare_signal_istft_axes_scipy.py. SciPy places reconstructed
        # samples at the removed time-axis position, while SciFort replaces
        # frequency with samples. SciPy 1.15.3 also uses x.shape[0] for times.
        _,values=reference.istft(zxx,**options)
        fa=options.get('freq_axis',-2)%zxx.ndim;ta=options.get('time_axis',-1)%zxx.ndim
        output_axis=fa-(ta<fa);scipy_axis=ta-(fa<ta)
        if values.ndim>1:values=np.moveaxis(values,scipy_axis,output_axis)
        times=np.arange(values.shape[output_axis],dtype=float)/options.get('fs',1.)
        return times,values

    def test_spectral_axes_layouts_dtypes_and_modes(self):
        for axis in (0,1,2,-1,-2):
            data=np.moveaxis(self.x,-1,axis);other=np.moveaxis(self.y,-1,axis)
            for complex_input in (False,True):
                x=data+1j*other if complex_input else data
                for name in ('periodogram','welch','csd','coherence','stft','spectrogram'):
                    with self.subTest(axis=axis,complex=complex_input,method=name):
                        paired=name in ('csd','coherence')
                        args=(x,other) if paired else (x,)
                        opts=dict(axis=axis,window='hann',detrend='constant')
                        if name!='periodogram':opts.update(nperseg=8,noverlap=3)
                        scipy_args=tuple(a.astype(complex) for a in args) if name=='coherence' and complex_input else args
                        self.assert_arrays(getattr(self.api,name)(*args,**opts),
                            getattr(reference,name)(*scipy_args,**opts))
        for mode in ('psd','complex','magnitude','angle','phase'):
            for x in (self.x,self.x+1j*self.y):
                self.assert_arrays(self.api.spectrogram(x,nperseg=8,mode=mode),
                    reference.spectrogram(x,nperseg=8,mode=mode))
        for x in (self.x.astype('>f8'),self.x[...,::-1],np.asfortranarray(self.x)):
            self.assert_arrays(self.api.welch(x,nperseg=8),reference.welch(x,nperseg=8))

    def test_all_eighteen_raw_methods(self):
        x=np.sin(np.arange(16).reshape(2,8)*.3);y=np.cos(x)
        count=0
        for group in MULTIDIM_SPECTRAL_GROUPS:
            raw=self.groups[group]
            for name in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(group=group,method=name):
                    base=name.split('_')[0];category=name.split('_')[-1]
                    xx=x+1j*y if category in ('complex','cc','cr') else x
                    yy=y+1j*x if category in ('complex','cc','rc') else y
                    paired=base in ('csd','coherence')
                    complex_input=np.iscomplexobj(xx) or paired and np.iscomplexobj(yy)
                    nf=(8 if complex_input else 5) if base=='periodogram' else (4 if complex_input else 3)
                    nt=5 if base=='stft' else 3 if base=='spectrogram' else 0
                    shape=[2,nf]+([nt] if nt else [])
                    opts=dict(x_shape=[2,8],y_shape=[2,8],result_shape=shape,
                        x=xx.reshape(-1,order='F'),y=yy.reshape(-1,order='F'),axis=2,
                        window='hann',detrend='constant',nperseg=4,noverlap=2,
                        n_result=int(np.prod(shape)),n_frequencies=nf,n_times=nt)
                    if base=='spectrogram' and category in ('rc','cc'):opts['mode']='complex'
                    method=getattr(raw,name);parameters=inspect.signature(method).parameters
                    result=method(**{k:v for k,v in opts.items() if k in parameters})
                    self.assertEqual(result.status,0)
                    options=dict(axis=1,window='hann',detrend='constant')
                    if base!='periodogram':options.update(nperseg=4,noverlap=2)
                    if 'mode' in opts:options['mode']=opts['mode']
                    args=(xx,yy) if paired else (xx,)
                    if base=='coherence' and complex_input:args=tuple(a.astype(complex) for a in args)
                    wanted=getattr(reference,base)(*args,**options)
                    actual=(result.outputs['frequencies'],)+( (result.outputs['times'],) if nt else ())
                    actual+=(result.outputs['result'].reshape(shape,order='F'),)
                    self.assert_arrays(actual,wanted);count+=1
        self.assertEqual(count,18)

    def test_inverse_axes_real_complex_odd_and_windows(self):
        for nperseg in (7,8):
            for complex_input in (False,True):
                data=self.x+1j*self.y if complex_input else self.x
                for axis in (0,1,2):
                    values=np.moveaxis(data,-1,axis)
                    f,t,z=self.api.stft(values,nperseg=nperseg,noverlap=3,axis=axis)
                    options=dict(nperseg=nperseg,noverlap=3,input_onesided=not complex_input,freq_axis=axis)
                    self.assert_arrays(self.api.istft(z,**options),self.inverse_reference(z,**options))
                    # Input time/frequency axes need not be adjacent or ordered.
                    permuted=np.moveaxis(z,-1,0)
                    opts=dict(options,time_axis=0,freq_axis=axis+1)
                    self.assert_arrays(self.api.istft(permuted,**opts),self.inverse_reference(permuted,**opts))
        for window in (np.hanning(8),('tukey',.3),('general_cosine',[.5,.5])):
            _,_,z=self.api.stft(self.x,nperseg=8,noverlap=4,window=window)
            self.assert_arrays(self.api.istft(z,nperseg=8,noverlap=4,window=window),
                               self.inverse_reference(z,nperseg=8,noverlap=4,window=window))

    def test_overlap_and_warning_completion(self):
        for name in ('cola','nola'):
            for window in ('hann',np.hanning(8),('tukey',.25),('general_cosine',[.5,.5])):
                for overlap in (0,2,4,7):
                    self.assertEqual(getattr(self.api,'check_'+name)(window,8,overlap),
                                     getattr(reference,'check_'+name.upper())(window,8,overlap))
        self.assertTrue(self.api.check_COLA('hann',8,4))
        self.assertTrue(self.api.check_NOLA('hann',8,4))
        raw=self.groups['signal_inverse_stft']
        result=raw.istft_real(np.ones((5,2),complex),window_values=np.zeros(8),boundary=False,
                             n_samples=12,n_times=12)
        self.assertEqual((result.status,result.outputs['native_status']),(0,2))
        with self.assertWarns(RuntimeWarning):
            times,values=self.api.istft(np.ones((5,2),complex),window=np.zeros(8),boundary=False)
        np.testing.assert_array_equal(values,0);self.assertEqual(len(times),12)

    def test_rank_limits_callbacks_reentry_and_threads(self):
        for rank in (2,7,14,15):
            x=np.arange(8.).reshape((1,)*(rank-1)+(8,))
            f,p=self.api.welch(x,nperseg=4)
            self.assertEqual(p.shape,(1,)*(rank-1)+(3,))
        x=np.arange(8.).reshape((1,)*13+(8,))
        _,_,z=self.api.stft(x,nperseg=4)
        self.assertEqual(z.ndim,15)
        self.assertEqual(self.api.istft(z,nperseg=4)[1].shape,x.shape)
        def callback(segment):segment-=segment.mean()
        wanted=self.api.welch(self.x,nperseg=8,detrend='constant')
        self.assert_arrays(self.api.welch(self.x,nperseg=8,detrend=callback),wanted)
        def nested(segment):
            self.api.periodogram(self.y)
            return segment-segment.mean()
        self.assert_arrays(self.api.welch(self.x,nperseg=8,detrend=nested),wanted)
        error=RuntimeError('nested callback identity')
        def fail(segment):raise error
        with self.assertRaises(RuntimeError) as caught:self.api.welch(self.x,detrend=fail)
        self.assertIs(caught.exception,error)
        def work(i):
            self.assert_arrays(self.api.welch(self.x,nperseg=8,detrend=callback),wanted)
            _,_,z=self.api.stft(self.x,nperseg=8)
            self.assert_arrays(self.api.istft(z,nperseg=8),self.inverse_reference(z,nperseg=8))
            return True
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(pool.map(work,range(16))))

    def test_invalid_shapes_parameters_and_capacities(self):
        for call in (lambda:self.api.welch(self.x,axis=True),lambda:self.api.welch(self.x,axis=3),
            lambda:self.api.welch(np.zeros((2,0))),lambda:self.api.csd(self.x,np.zeros((2,4,16))),
            lambda:self.api.stft(np.ones((1,)*15)),lambda:self.api.istft(np.ones((2,3)),time_axis=0,freq_axis=0),
            lambda:self.api.istft(np.ones((2,3)),input_onesided=False,complex_output=False),
            lambda:self.api.check_cola('hann',8,8),lambda:self.api.check_nola('unknown',8,4)):
            with self.assertRaises((ValueError,TypeError)):call()
        raw=self.groups['signal_spectral_nd_real']
        result=raw.welch_real([2,8],[2,5],np.arange(16.),n_result=10,n_frequencies=4)
        self.assertEqual(result.status,11)
        result=raw.welch_real([2,8],[2,4],np.arange(16.),n_result=10,n_frequencies=5)
        self.assertEqual(result.status,9)
        with self.assertRaises(ValueError):
            raw.welch_real([2,8],[2],np.arange(16.),n_result=2,n_frequencies=5)

    def test_strict_c_cpp_all_twenty_six_symbols(self):
        lines=['#include "scifort_generated.h"','#include <stdio.h>',
            'int main(void) {',
            'double x[128],y[128],zxx[128],result[1024],samples[128],frequencies[128],times[128];',
            'double coefficients[1]={0},window_values[1]={0},window[8];',
            'int x_shape[2]={2,8},y_shape[2]={2,8},zxx_shape[3]={2,5,3},result_shape[3];',
            'int status,native_status,valid;',
            'for(int i=0;i<128;i++){x[i]=1+.01*i;y[i]=2+.01*i;zxx[i]=1;}',
            'for(int i=0;i<8;i++){window[i]=1;}']
        count=0
        for group in NEW_GROUPS:
            config=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            for symbol,parameters in re.findall(r'void (\w+)\(([^;]+)\);',header):
                name=symbol.removeprefix('scifort_'+group+'_');policy=config['subroutines'][name]
                inverse=group in ('signal_inverse_stft','signal_inverse_stft_nd')
                complex_input=group=='signal_spectral_nd_complex' or group=='signal_timefreq_nd' and name.endswith(('_complex','_cr','_cc'))
                nf=8 if complex_input else 5
                nt=(3 if name.startswith('stft') else 1) if group=='signal_timefreq_nd' else 0
                output_count=16 if inverse else 2*nf*(nt or 1)
                lines.append('result_shape[0]=2;result_shape[1]='+str(8 if inverse else nf)+';result_shape[2]='+str(nt)+';')
                names=re.findall(r'\barg_(\w+)\b',parameters)
                values=dict(r_input='3' if inverse else '2',r_output='2',r_result='3',
                    n_x='16',n_y='16',n_zxx='30',n_result=str(output_count),n_frequencies=str(nf),
                    n_times='8' if inverse else str(nt),n_frequency='5',n_frame='3',n_samples='8',
                    n_window='8',n_window_values='0',n_window_coefficients='0',
                    x_shape='x_shape',y_shape='y_shape',zxx_shape='zxx_shape',result_shape='result_shape',
                    x='x',y='y',zxx='zxx',result='result',samples='samples',frequencies='frequencies',times='times',
                    window_coefficients='coefficients',window_values='window_values',window='window',
                    detrend_callback='NULL',callback_context='NULL',status='&status',native_status='&native_status',valid='&valid',
                    nperseg='8',noverlap='4',nfft='8',input_onesided='1',boundary='1')
                for flag in ('nperseg','noverlap','nfft','input_onesided'):
                    values['has_'+flag]='1'
                if inverse:values['has_boundary']='1'
                if 'window' in policy.get('character_inputs',{}):
                    values['window']=str(policy['character_inputs']['window']['hann'])
                arguments=[values.get(n,'0') for n in names]
                count+=1;lines+=[symbol+'('+','.join(arguments)+');',
                    'if(status){fprintf(stderr,"'+symbol+' status %d\\n",status);return '+str(count)+';}']
        self.assertEqual(count,26);lines.append('return 0; }')
        source=self.folder/'signal-array-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler),compiler+' required for consuming ABI validation')
            executable=self.folder/(compiler+'-signal-arrays.exe')
            fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)

    def test_all_twenty_six_direct_native_agreement(self):
        executable=self.folder/'native-signal-array-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'bindings/cabi_config/tests/fixtures/signal_nd_inverse_reference.f90',
            *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
        records={line.split()[0]:np.array([float(v) for v in line.split()[1:]])
                 for line in fixture.run([executable],env=self.environment).splitlines()}
        x=np.arange(1.,17.).reshape((2,8),order='F')/10;y=x/2;z=x+1j*y;w=y-1j*x
        count=0
        for group in NEW_GROUPS:
            raw=self.groups[group]
            for name in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(group=group,method=name):
                    method=getattr(raw,name);parameters=inspect.signature(method).parameters
                    if group in MULTIDIM_SPECTRAL_GROUPS:
                        base=name.split('_')[0];category=name.split('_')[-1]
                        cx=category in ('complex','cc','cr');cy=category in ('complex','cc','rc')
                        paired=base in ('csd','coherence');nf=4 if cx or paired and cy else 3
                        tf=group=='signal_timefreq_nd';nt=5 if base=='stft' else 3
                        shape=[2,nf]+([nt] if tf else [])
                        options=dict(x_shape=[2,8],y_shape=[2,8],result_shape=shape,
                            x=(z if cx else x).reshape(-1,order='F'),y=(w if cy else y).reshape(-1,order='F'),
                            n_result=int(np.prod(shape)),n_frequencies=nf,n_times=nt,
                            nfft=4,nperseg=4,noverlap=2,window='hann',detrend='constant',axis=2)
                        if base=='spectrogram' and category in ('rc','cc'):options['mode']='complex'
                    elif group=='signal_overlap_checks':
                        options=dict(window='hann' if name.endswith('_named') else np.ones(8),
                                     nperseg=8,noverlap=4)
                    else:
                        cx=name.endswith('_complex');nf=4 if cx else 3;nd=group.endswith('_nd')
                        shape=[2,nf,3] if nd else [nf,3]
                        values=np.ones(shape,complex)
                        options=dict(zxx=values.reshape(-1,order='F') if nd else values,
                            zxx_shape=shape,result_shape=[2,4],n_result=8,n_times=4,n_samples=4)
                    result=method(**{k:v for k,v in options.items() if k in parameters})
                    self.assertEqual(result.status,0)
                    label=group+'.'+name
                    for field,value in result.outputs.items():
                        values=np.asarray(value).reshape(-1,order='F')
                        if np.iscomplexobj(values):
                            np.testing.assert_array_equal(values.real,records[label+'.'+field+'.real'])
                            np.testing.assert_array_equal(values.imag,records[label+'.'+field+'.imag'])
                        else:np.testing.assert_array_equal(values,records[label+'.'+field])
                    count+=1
        self.assertEqual(count,26)


if __name__=='__main__':unittest.main()
