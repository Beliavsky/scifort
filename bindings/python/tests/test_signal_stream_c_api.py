# SPDX-License-Identifier: MIT
"""Streaming C/Python ownership, buffer retries and native numerical behavior."""
import json
import re
import shutil
import unittest
import warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from scifort import _generated
from scifort.signal import Signal
from scifort._streaming import STREAM_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

def operation(count,group,raw,name,**kwargs):
    policy=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
    entry=next(e for e in policy['entries'] if e['name']==name)
    capacity=entry.get('output_capacity',{})
    dims={d:0 for field in capacity for d in entry['shapes'][field]}
    result=getattr(raw,name)(**kwargs,**dims)
    count.add((group,name))
    if result.status==9:
        required={d:int(result.outputs[s]) for field,p in capacity.items() for d,s in zip(entry['shapes'][field],p['sizes'])}
        assert any(required.values()),(group,name,result)
        result=getattr(raw,name)(**kwargs,**required)
    assert result.status==0,(group,name,result.status)
    out={field:result.outputs[field][tuple(slice(int(result.outputs[s])) for s in p['sizes'])].copy() for field,p in capacity.items()}
    return out

class StreamTests(unittest.TestCase):
    build_label='signal-stream-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in STREAM_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={n:getattr(_generated,n.capitalize())(cls.library) for n in STREAM_GROUPS}
        cls.api=Signal(cls.groups)

    def test_all_thirty_six_raw_methods(self):
        count=set()
        for multi in (False,True):
            for complex_input in (False,True):
                for power in (False,True):
                    group='signal_forward_stream'+('_multi' if multi else '');raw=self.groups[group]
                    handle=raw.create().outputs['handle'];count.add((group,'create'))
                    t=np.arange(25.);x=np.sin(t*.3)+.02*t
                    if complex_input:x=x+1j*np.cos(t*.2)
                    if multi:x=np.column_stack((x,2*x))
                    kwargs=dict(state=handle,nperseg=8,noverlap=4,fs=2.,window='hann',input_complex=complex_input,detrend='constant')
                    if multi:kwargs['nchannels']=2
                    init='initialize_spectrogram' if power else 'initialize'
                    operation(count,group,raw,init,**kwargs)
                    frequencies=operation(count,group,raw,'frequency_grid',state=handle)['frequencies']
                    pieces=[];times=[];offset=0
                    method=('spectrogram_' if power else '')+('push_complex' if complex_input else 'push_real')
                    field='power' if power else 'values'
                    for size in (1,7,0,5,12):
                        out=operation(count,group,raw,method,state=handle,x=x[offset:offset+size]);offset+=size
                        pieces.append(out[field]);times.append(out['times'])
                    out=operation(count,group,raw,'spectrogram_finish' if power else 'finish',state=handle)
                    pieces.append(out[field]);times.append(out['times'])
                    values=np.concatenate(pieces,axis=-1);time=np.concatenate(times)
                    options=dict(fs=2.,window='hann',nperseg=8,noverlap=4,detrend='constant',axis=0)
                    f,wanted_t,wanted=getattr(signal,'spectrogram' if power else 'stft')(x,**options)
                    np.testing.assert_allclose(frequencies,f,atol=3e-13)
                    np.testing.assert_allclose(time,wanted_t,atol=3e-13)
                    np.testing.assert_allclose(values,wanted,rtol=3e-11,atol=3e-12)
                    handle.close();count.add((group,'destroy'))
            for complex_output in (False,True):
                group='signal_inverse_stream'+('_multi' if multi else '');raw=self.groups[group]
                handle=raw.create().outputs['handle'];count.add((group,'create'))
                t=np.arange(24.);x=np.sin(t*.3)
                if complex_output:x=x+1j*np.cos(t*.2)
                if multi:x=np.column_stack((x,2*x))
                f,t,z=signal.stft(x,fs=2.,nperseg=8,noverlap=4,axis=0)
                kwargs=dict(state=handle,nfreq=len(f),nperseg=8,noverlap=4,fs=2.,input_onesided=not complex_output)
                if multi:kwargs['nchannels']=2
                operation(count,group,raw,'initialize',**kwargs)
                pieces=[];times=[]
                for k in range(z.shape[-1]):
                    out=operation(count,group,raw,'push_complex' if complex_output else 'push_real',state=handle,frame=z[...,k])
                    pieces.append(out['samples']);times.append(out['times'])
                out=operation(count,group,raw,'finish_complex' if complex_output else 'finish_real',state=handle)
                pieces.append(out['samples']);times.append(out['times'])
                np.testing.assert_allclose(np.concatenate(pieces,axis=0),x,rtol=3e-11,atol=3e-12)
                np.testing.assert_allclose(np.concatenate(times),np.arange(24.)/2,atol=3e-13)
                handle.close();count.add((group,'destroy'))
        assert len(count)==36,(len(count),count)

    def test_python_chunk_layouts_round_trips_and_lifetime(self):
        for multi in (False,True):
            for axis in ((0,1,-1) if multi else (0,-1)):
                for complex_input in (False,True):
                    x=np.sin(np.arange(24)*.3)
                    if complex_input:x=x+1j*np.cos(np.arange(24)*.2)
                    if multi:x=np.moveaxis(np.column_stack((x,2*x)),0,axis)
                    for power in (False,True):
                        factory=self.api.spectrogram_stream if power else self.api.stft_stream
                        options=dict(nperseg=8,noverlap=4,fs=2.,window='hann',detrend='constant')
                        with factory(**options,nchannels=2 if multi else None,axis=axis,
                                     input_complex=complex_input) as stream:
                            times=[];pieces=[];offset=0
                            for size in (1,7,0,5,11):
                                selection=[slice(None)]*x.ndim
                                selection[axis]=slice(offset,offset+size);offset+=size
                                t,v=stream.push(x[tuple(selection)])
                                times.append(t);pieces.append(v)
                            t,v=stream.finish();times.append(t);pieces.append(v)
                            got=np.concatenate(pieces,axis=-1)
                            f,wanted_t,wanted=getattr(signal,'spectrogram' if power else 'stft')(
                                x,axis=axis,**options)
                            np.testing.assert_allclose(stream.frequencies,f,atol=3e-13)
                            np.testing.assert_allclose(np.concatenate(times),wanted_t,atol=3e-13)
                            np.testing.assert_allclose(got,wanted,rtol=4e-11,atol=3e-12)
                            with self.assertRaises(ValueError):stream.finish()
                        self.assertTrue(stream.closed)
                        stream.close()
                        with self.assertRaises(ValueError):stream.push(x)
                        if power:continue
                        with self.api.istft_stream(len(f),nchannels=2 if multi else None,
                                axis=axis,nperseg=8,noverlap=4,fs=2.,
                                input_onesided=not complex_input) as inverse:
                            times=[];pieces=[]
                            for k in range(got.shape[-1]):
                                t,v=inverse.push(got[...,k]);times.append(t);pieces.append(v)
                            t,v=inverse.finish();times.append(t);pieces.append(v)
                            # Detrending affects the signal; compare the batch inverse.
                            fa=axis % x.ndim
                            _,expected=signal.istft(wanted,fs=2.,nperseg=8,noverlap=4,
                                input_onesided=not complex_input,freq_axis=fa,time_axis=-1)
                            scipy_axis=wanted.ndim-2
                            if multi:expected=np.moveaxis(expected,scipy_axis,fa)
                            np.testing.assert_allclose(np.concatenate(pieces,axis=axis),expected,
                                                       rtol=4e-11,atol=3e-12)
                            np.testing.assert_allclose(np.concatenate(times),np.arange(24)/2,atol=3e-13)

    def test_invalid_chunks_preserve_state_and_independent_threads(self):
        def calculate(offset):
            x=np.sin(np.arange(24)*.3+offset)
            with self.api.stft_stream(8,noverlap=4) as stream:
                with self.assertRaises(ValueError):stream.push([np.nan])
                with self.assertRaises(TypeError):stream.push(np.array([1j]))
                with self.assertRaises(ValueError):stream.push(np.ones((2,3)))
                t,v=stream.push(x);tt,vv=stream.finish()
                f,wt,wv=signal.stft(x,nperseg=8,noverlap=4)
                np.testing.assert_allclose(np.concatenate((v,vv),axis=-1),wv,rtol=4e-11,atol=3e-12)
                np.testing.assert_allclose(np.concatenate((t,tt)),wt,atol=3e-13)
            return f
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(calculate,range(8)))
        with self.assertRaises(ValueError):self.api.stft_stream(0)
        with self.assertRaises(ValueError):self.api.stft_stream(8,nchannels=0)
        with self.assertRaises(ValueError):self.api.istft_stream(8,input_onesided=False,complex_output=False)
        with self.api.stft_stream(8,nchannels=2) as stream:
            with self.assertRaises(ValueError):stream.push(np.ones((3,4)))

    def test_inverse_warning_retains_samples_and_progress(self):
        x=np.arange(16.)
        f,t,z=signal.stft(x,window='boxcar',nperseg=4,noverlap=0,boundary=None,padded=False)
        with self.api.istft_stream(len(f),window_values=[0,0,0,0],nperseg=4,
                                   noverlap=0,boundary=False) as inverse:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                t,v=inverse.push(z[:,0]);tt,vv=inverse.push(z[:,1])
            self.assertEqual(len(caught),2)
            self.assertTrue(all(issubclass(w.category,RuntimeWarning) for w in caught))
            self.assertEqual(len(v),4);self.assertEqual(len(vv),4)
            np.testing.assert_allclose(t,np.arange(4))
            np.testing.assert_allclose(tt,np.arange(4,8))

    def test_c_cpp_ownership_and_all_symbols(self):
        lines=['#include "scifort_generated.h"','int main(void) {',
               'int status=0,native_status=0; void *handle=0;',
               'double x[64],frame[64],values[4096],power[4096],samples[256],times[128],frequencies[32];',
               'double window_values[1]={0};',
               'int values_used1,values_used2,values_used3,power_used1,power_used2,power_used3;',
               'int samples_used1,samples_used2,times_used1,frequencies_used1;',
               'for(int i=0;i<64;i++){x[i]=1+.01*i;frame[i]=1;}']
        count=0
        for group in STREAM_GROUPS:
            config=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            prefix='scifort_'+group
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            parameters={symbol:re.findall(r'\barg_(\w+)\b',args)
                        for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)}
            multi=group.endswith('_multi');inverse='inverse' in group
            def call(name,complex_input=False):
                policy=config['subroutines'][name]
                args=dict(handle='&handle',state='handle',status='&status',native_status='&native_status',
                    nperseg='4',nfreq='3',nchannels='2',noverlap='2',nfft='4',
                    has_noverlap='1',has_nperseg='1',has_nfft='1',has_input_complex='1',
                    input_complex='1' if complex_input else '0',
                    has_input_onesided='1',input_onesided='1',
                    n_x1='8',n_x2='2',n_frame1='3',n_frame2='2',n_window_values1='0',
                    values_capacity1='4',values_capacity2='2' if multi else '64',values_capacity3='64',
                    power_capacity1='4',power_capacity2='2' if multi else '64',power_capacity3='64',
                    samples_capacity1='64',samples_capacity2='2',times_capacity1='64',frequencies_capacity1='3')
                args.update({n:n for n in ('x','frame','values','power','samples','times','frequencies','window_values')})
                args.update({n:'&'+n for n in ('values_used1','values_used2','values_used3',
                    'power_used1','power_used2','power_used3','samples_used1','samples_used2',
                    'times_used1','frequencies_used1')})
                symbol=policy['symbol']
                lines.append(symbol+'('+','.join(args.get(n,'0') for n in parameters[symbol])+');')
                lines.append('if(status) return '+str(count+10)+';')
            call('create');count+=1
            lines.append('if(!handle) return 1;')
            for name in config['subroutines']:
                if name in ('create','destroy'):continue
                if not name.startswith('initialize'):
                    call('initialize_spectrogram' if name.startswith('spectrogram_') else 'initialize',
                         complex_input=name.endswith('_complex') and not inverse)
                    if inverse and name.startswith('finish'):call('push_real')
                call(name,complex_input=name.endswith('_complex') and not inverse)
                count+=1
            call('destroy');count+=1
            lines += ['if(handle) return 2;',prefix+'_destroy(&handle,&status);',
                      'if(status || handle) return 2;',prefix+'_destroy(&handle,&status);',
                      'if(status || handle) return 3;']
        self.assertEqual(count,36);lines+=['return 0;','}']
        source=self.folder/'stream-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler))
            executable=self.folder/(compiler+'-stream-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)

    def test_all_native_stream_paths(self):
        executable=self.folder/'native-stream-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'bindings/cabi_config/tests/fixtures/signal_stream_reference.f90',
            *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
        records={line.split()[0]:np.array([float(v) for v in line.split()[1:]])
                 for line in fixture.run([executable],env=self.environment).splitlines()}
        seen=set()
        def compare(label,result):
            if label.endswith('.initialize'):
                np.testing.assert_array_equal(records[label],[0]);seen.add(label)
                return
            field=next(iter(result))
            values=result[field].reshape(-1,order='F')
            np.testing.assert_allclose(values.real,records[label],rtol=4e-12,atol=3e-13)
            seen.add(label)
            if np.iscomplexobj(values):
                np.testing.assert_allclose(values.imag,records[label+'.imag'],rtol=4e-12,atol=3e-13)
                seen.add(label+'.imag')
            if 'times' in result:
                np.testing.assert_allclose(result['times'],records[label+'.times'],atol=3e-13)
                seen.add(label+'.times')
        for multi in (False,True):
            suffix='_multi' if multi else ''
            for cx in (False,True):
                for power in (False,True):
                    group='signal_forward_stream'+suffix;raw=self.groups[group]
                    label=group+('.complex' if cx else '.real')+('.power' if power else '.stft')
                    handle=raw.create().outputs['handle']
                    try:
                        args=dict(state=handle,nperseg=4,window='hann',noverlap=2,input_complex=cx)
                        if multi:args['nchannels']=2
                        init='initialize_spectrogram' if power else 'initialize'
                        compare(label+'.initialize',operation(set(),group,raw,init,**args))
                        compare(label+'.frequency_grid',operation(set(),group,raw,'frequency_grid',state=handle))
                        x=np.arange(1.,17.)/10
                        if cx:x=x+1j*x/2
                        if multi:x=np.column_stack((x,2*x))
                        method=('spectrogram_' if power else '')+'push_'+('complex' if cx else 'real')
                        compare(label+'.'+method,operation(set(),group,raw,method,state=handle,x=x))
                        method='spectrogram_finish' if power else 'finish'
                        compare(label+'.'+method,operation(set(),group,raw,method,state=handle))
                    finally:handle.close()
                group='signal_inverse_stream'+suffix;raw=self.groups[group]
                label=group+('.complex' if cx else '.real');handle=raw.create().outputs['handle']
                try:
                    args=dict(state=handle,nfreq=3,nperseg=4,noverlap=2)
                    if multi:args['nchannels']=2
                    compare(label+'.initialize',operation(set(),group,raw,'initialize',**args))
                    frame=np.ones((3,2),complex) if multi else np.ones(3,complex)
                    if multi:frame[:,1]*=2
                    method='push_'+('complex' if cx else 'real')
                    compare(label+'.'+method,operation(set(),group,raw,method,state=handle,frame=frame))
                    method='finish_'+('complex' if cx else 'real')
                    compare(label+'.'+method,operation(set(),group,raw,method,state=handle))
                finally:handle.close()
        self.assertEqual(seen,set(records))
