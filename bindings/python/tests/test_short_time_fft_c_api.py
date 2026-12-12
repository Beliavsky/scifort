# SPDX-License-Identifier: MIT
"""Generated one-dimensional ShortTimeFFT ownership, callbacks and Python facade."""
import json
import copy
import pickle
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from scifort import _generated
from scifort.signal import Signal
from scifort._short_time_fft import SHORT_TIME_FFT_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

class ShortTimeFFTTests(unittest.TestCase):
    build_label='signal-short-time-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/signal_short_time_fft_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw=_generated.Signal_short_time_fft(cls.library)
        cls.api=Signal({'signal_short_time_fft':cls.raw})

    def test_all_thirty_eight_raw_methods(self):
        api=self.raw;count=set()
        recipe=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_short_time_fft.json').read_text())
        def call(method,**kwargs):
            name=method
            entry=next((e for e in recipe['entries'] if e['name']==name),None)
            fields=entry.get('output_record',{}).get('fields',{}) if entry else {}
            fields.update({f:dict(argument=f,**p) for f,p in entry.get('output_capacity',{}).items()} if entry else {})
            dims={d:0 for f,p in fields.items() if p['sizes'] for d in entry['shapes'][p['argument']]}
            result=getattr(api,name)(**kwargs,**dims);count.add(name)
            if result.status==9 and fields:
                sizes={d:int(result.outputs[s]) for p in fields.values() if p['sizes'] for d,s in zip(entry['shapes'][p['argument']],p['sizes'])}
                assert any(sizes.values()),(name,result.status,result.outputs)
                result=getattr(api,name)(**kwargs,**sizes)
            assert result.status==0,(name,result.status)
            out=dict(result.outputs)
            for p in fields.values():
                if p['sizes']:out[p['argument']]=out[p['argument']][tuple(slice(int(out[s])) for s in p['sizes'])].copy()
            return out
        win=signal.get_window('hann',8)
        # Exercise every constructor and both public generic selections.
        for name in ('initialize_real','initialize_complex','initialize_from_dual_real','initialize_from_dual_complex','equal_dual_real','equal_dual_complex','initialize_window'):
            h=call('create')['handle']
            try:
                kwargs=dict(plan=h,hop=4,fs=2.,mfft=8,fft_mode='twosided')
                if name=='initialize_window':kwargs.update(name='hann',nperseg=8)
                else:kwargs['desired_window' if name.startswith('equal') else 'dual_window' if 'from_dual' in name else 'window']=win.astype(complex) if name.endswith('complex') else win
                call(name,**kwargs)
                assert call('frequency_count',plan=h)['value']==8
                failed=api.initialize_real(h,[],4,2.)
                assert failed.status==1 and call('frequency_count',plan=h)['value']==8
            finally:h.close();count.add('destroy')
        for complex_input in (False,True):
            h=call('create')['handle'];mode='twosided' if complex_input else 'onesided'
            try:
                call('initialize_real',plan=h,window=win,hop=4,fs=2.,fft_mode=mode)
                ref=signal.ShortTimeFFT(win,4,2.,fft_mode=mode)
                x=np.sin(np.arange(25)*.3);y=np.cos(np.arange(25)*.2)
                if complex_input:x=x+1j*y
                for name,arg,wanted in (
                    ('p_max',dict(n=25),ref.p_max(25)),('p_num',dict(n=25),ref.p_num(25)),
                    ('k_min',{},ref.k_min),('k_max',dict(n=25),ref.k_max(25)),
                    ('lower_border_end',{},ref.lower_border_end),('upper_border_begin',dict(n=25),ref.upper_border_begin(25)),
                    ('nearest_k_p',dict(k=7,left=False),ref.nearest_k_p(7,left=False)),
                    ('frequency_count',{},ref.f_pts),('delta_t',{},ref.delta_t),('delta_f',{},ref.delta_f),('invertible',{},ref.invertible)):
                    np.testing.assert_allclose(call(name,plan=h,**arg)['value'],wanted,rtol=4e-12,atol=3e-13)
                ranges=call('p_range',plan=h,n=25);assert (ranges['first'],ranges['last'])==ref.p_range(25)
                np.testing.assert_allclose(call('time_points',plan=h,n=25,value_capacity1=len(ref.t(25)))['value'],ref.t(25),atol=3e-13)
                np.testing.assert_allclose(call('frequency_points',plan=h,value_capacity1=ref.f_pts)['value'],ref.f,atol=3e-13)
                if not complex_input:np.testing.assert_allclose(call('extent',plan=h,n=25)['bounds'],ref.extent(25),atol=3e-13)
                suffix='complex' if complex_input else 'real'
                z=call('stft_'+suffix,plan=h,x=x)
                np.testing.assert_allclose(z['values'],ref.stft(x),rtol=4e-11,atol=3e-12)
                np.testing.assert_allclose(z['frequencies'],ref.f,atol=3e-13)
                np.testing.assert_allclose(z['times'],ref.t(25),atol=3e-13)
                assert z['first_slice']==ref.p_min
                for name,detrend in [('stft_detrend_'+suffix,'constant'),('stft_detrend_callable_'+suffix,lambda v:v-np.mean(v))]:
                    out=call(name,plan=h,x=x,detrend=detrend)
                    np.testing.assert_allclose(out['values'],ref.stft_detrend(x,detrend),rtol=4e-11,atol=3e-12)
                out=call('spectrogram_'+suffix,plan=h,x=x)
                np.testing.assert_allclose(out['power'],ref.spectrogram(x),rtol=4e-11,atol=3e-12)
                out=call('istft_'+suffix,plan=h,s=z['values'],k0=0,k1=25)
                np.testing.assert_allclose(out['x'],x,rtol=4e-11,atol=3e-12)
                if complex_input:
                    for name,a,b in [('cross_spectrogram_real',x.real,y),('cross_spectrogram_complex',x,x*.5),('cross_spectrogram_real_complex',x.real,x),('cross_spectrogram_complex_real',x,x.real)]:
                        out=call(name,plan=h,x=a.copy(),y=b.copy())
                        np.testing.assert_allclose(out['values'],ref.spectrogram(a,b),rtol=4e-11,atol=3e-12)
            finally:h.close();count.add('destroy')
        assert len(count)==38,(len(count),count)

    def test_facade_modes_round_trips_and_coordinates(self):
        win=signal.get_window('hann',8)
        x=np.sin(np.arange(25)*.3)
        for mode,scale in (('onesided',None),('onesided2X','magnitude'),('twosided',None),('centered','psd')):
            for dtype in ('>f8','f8','c16'):
                data=x.astype(dtype)
                if dtype=='c16' and mode in ('onesided','onesided2X'):continue
                if dtype=='c16':data=data+1j*np.cos(np.arange(25)*.2)
                with self.api.short_time_fft(win,4,2.,fft_mode=mode,scale_to=scale) as plan:
                    ref=signal.ShortTimeFFT(win,4,2.,fft_mode=mode,scale_to=scale)
                    np.testing.assert_allclose(plan.stft(data),ref.stft(data),rtol=4e-11,atol=3e-12)
                    np.testing.assert_allclose(plan.istft(plan.stft(data),k1=25),data,rtol=4e-11,atol=3e-12)
                    np.testing.assert_allclose(plan.spectrogram(data),ref.spectrogram(data),rtol=4e-11,atol=3e-12)
                    np.testing.assert_allclose(plan.spectrogram(data,data),ref.spectrogram(data,data),rtol=4e-11,atol=3e-12)
                    np.testing.assert_allclose(plan.stft_detrend(data,'linear'),ref.stft_detrend(data,'linear'),rtol=4e-11,atol=3e-12)
                    np.testing.assert_allclose(plan.f,ref.f,atol=3e-13)
                    np.testing.assert_allclose(plan.t(25,k_offset=3),ref.t(25,k_offset=3),atol=3e-13)
                    self.assertEqual(plan.p_range(25),ref.p_range(25))
                    self.assertEqual(plan.p_min,ref.p_min)
                    self.assertEqual(plan.f_pts,ref.f_pts)
                    self.assertEqual(plan.lower_border_end,ref.lower_border_end)
                    self.assertEqual(plan.upper_border_begin(25),ref.upper_border_begin(25))
                    self.assertEqual(plan.nearest_k_p(-7,left=False),ref.nearest_k_p(-7,left=False))
                    self.assertEqual((plan.k_min,plan.k_max(25)),(ref.k_min,ref.k_max(25)))
                    self.assertEqual((plan.p_max(25),plan.p_num(25)),(ref.p_max(25),ref.p_num(25)))
                    np.testing.assert_allclose([plan.delta_t,plan.delta_f],[ref.delta_t,ref.delta_f])
                    self.assertEqual(plan.invertible,ref.invertible)
                    if mode!='twosided':np.testing.assert_allclose(plan.extent(25),ref.extent(25),atol=3e-13)
                self.assertTrue(plan.closed);plan.close()
                with self.assertRaises(ValueError):plan.stft(data)

    def test_facade_constructors_and_rejected_inputs(self):
        w=signal.get_window('hann',8)
        plans=[self.api.short_time_fft_from_window('hann',8,4,2.),
               self.api.short_time_fft_from_dual(w,4,2.),
               self.api.short_time_fft_from_dual(w.astype(complex),4,2.),
               self.api.short_time_fft_equal_dual(w,4,2.),
               self.api.short_time_fft_equal_dual(w.astype(complex),4,2.),
               self.api.short_time_fft(w.astype(complex),4,2.)]
        dual=signal.ShortTimeFFT(w,4,2.).dual_win
        plans.extend((self.api.short_time_fft(w,4,2.,dual_window=dual.astype(complex)),
                      self.api.short_time_fft(w.astype(complex),4,2.,dual_window=dual)))
        x=np.sin(np.arange(25)*.3)
        for plan in plans:
            with plan:np.testing.assert_allclose(plan.istft(plan.stft(x),k1=25),x,rtol=4e-11,atol=3e-12)
        for window,hop in (([],4),(w,0),(w,9)):
            with self.assertRaises(ValueError):self.api.short_time_fft(window,hop,2.)
        with self.assertRaises(TypeError):self.api.short_time_fft(w,True,2.)
        with self.assertRaises(TypeError):self.api.short_time_fft(w,4,2.,fft_mode=2)
        with self.api.short_time_fft(w,4,2.) as plan:
            for operation in (copy.copy,copy.deepcopy,pickle.dumps):
                with self.assertRaises(TypeError):operation(plan)
            for data in ([],[1.],np.full(25,np.nan),np.ones((1,)*15)):
                with self.assertRaises(ValueError):plan.stft(data)
            with self.assertRaises(ValueError):plan.spectrogram(x,x[:-1])
            with self.assertRaises(ValueError):plan.istft(np.ones(5))
            with self.assertRaises(ValueError):plan.istft(np.ones((4,5)))
            with self.assertRaises(ValueError):plan.t(1)

    def test_callbacks_once_reentry_close_and_exceptions(self):
        win=signal.get_window('hann',8);x=np.sin(np.arange(25)*.3)
        with self.api.short_time_fft(win,4,2.) as plan:
            ref=signal.ShortTimeFFT(win,4,2.);count=[]
            def detrend(values):
                self.assertFalse(values.flags.writeable)
                count.append(1)
                # Reenter the same native method chain while using the outer snapshot.
                self.assertEqual(plan.stft(x).shape,ref.stft(x).shape)
                return values-np.mean(values)
            np.testing.assert_allclose(plan.stft_detrend(x,detrend),ref.stft_detrend(x,'constant'),
                                       rtol=4e-11,atol=3e-12)
            self.assertEqual(len(count),plan.p_num(len(x)))
            error=RuntimeError('original ShortTimeFFT callback error')
            def fail(values):raise error
            with self.assertRaises(RuntimeError) as caught:plan.stft_detrend(x,fail)
            self.assertIs(caught.exception,error)
            np.testing.assert_allclose(plan.stft(x),ref.stft(x),rtol=4e-11,atol=3e-12)
            def close(values):
                plan.close()
                return values
            np.testing.assert_allclose(plan.stft_detrend(x,close),ref.stft(x),rtol=4e-11,atol=3e-12)
            self.assertTrue(plan.closed)

    def test_independent_concurrent_plans(self):
        def calculate(offset):
            x=np.sin(np.arange(25)*.3+offset)
            with self.api.short_time_fft_from_window('hann',8,4,2.) as plan:
                np.testing.assert_allclose(plan.istft(plan.stft(x),k1=25),x,rtol=4e-11,atol=3e-12)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(calculate,range(8)))

    def test_existing_native_regressions(self):
        for name in ('test_signal_short_time_fft','test_signal_short_time_fft_helpers'):
            executable=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                ROOT/'test'/(name+'.f90'),*self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
            fixture.run([executable],env=self.environment)

    def test_strict_c_cpp_headers_and_native_owner_calls(self):
        header=(ROOT/'include/scifort_generated_signal_short_time_fft.h').read_text()
        config=json.loads((ROOT/'bindings/cabi_config/signal_short_time_fft.json').read_text())
        parameters={symbol:re.findall(r'\barg_(\w+)\b',args)
                    for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)}
        self.assertEqual(len(parameters),182)
        lines=['#include "scifort_generated_signal_short_time_fft.h"',
               'int main(void){','void *handle=0; int status=0,value=0;']
        for symbol in parameters:lines.append('(void)&'+symbol+';')
        for name in ('create','initialize_window','frequency_count','get_hop','get_mfft','get_fft_mode','destroy'):
            policy=config['subroutines'][name];symbol=policy['symbol']
            values=dict(handle='&handle',self='handle',status='&status',value='&value',nperseg='8',
                        hop='4',fs='2.0',name=str(policy.get('character_inputs',{}).get('name',{}).get('hann',0)))
            lines += [symbol+'('+','.join(values.get(n,'0') for n in parameters[symbol])+');',
                      'if(status)return 1;']
            if name=='create':lines.append('if(!handle)return 2;')
            if name=='frequency_count':lines.append('if(value!=5)return 3;')
            if name=='get_hop':lines.append('if(value!=4)return 5;')
            if name=='get_mfft':lines.append('if(value!=8)return 6;')
            if name=='get_fft_mode':lines.append('if(value!=0)return 7;')
            if name=='destroy':lines.append('if(handle)return 4;')
        lines+=['return 0;','}']
        source=self.folder/'shorttime-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler))
            executable=self.folder/(compiler+'-shorttime-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)
