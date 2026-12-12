# SPDX-License-Identifier: MIT
"""Generated signal utilities: native/C/Python shape and numerical contracts."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import signal
from scifort import _generated
from scifort.signal import Signal
from scifort._signal_utilities import UTILITY_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


def typed(data,meta):
    out=np.asarray(data,dtype=float)
    return out+.1j*out if meta['category']=='complex' else out


def analytic2(x,lengths=None,axes=(-2,-1)):
    axes=tuple(a%x.ndim for a in axes)
    lengths=tuple(x.shape[a] for a in axes) if lengths is None else tuple(lengths)
    spectrum=np.fft.fftn(x,s=lengths,axes=axes)
    for axis,n in zip(axes,lengths):
        mask=np.zeros(n);mask[0]=1;mask[1:(n+1)//2]=2
        shape=[1]*x.ndim;shape[axis]=n
        spectrum*=mask.reshape(shape)
    return np.fft.ifftn(spectrum,s=lengths,axes=axes)


class SignalUtilityTests(unittest.TestCase):
    build_label='signal-utility-production'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in UTILITY_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw_groups={name:getattr(_generated,name[0].upper()+name[1:])(cls.library)
                        for name in UTILITY_GROUPS}
        cls.api=Signal(cls.raw_groups)

    def test_all_eighty_six_raw_methods(self):
        apis=self.raw_groups;groups=UTILITY_GROUPS
        seen=set()
        for group in groups:
         api=apis[group];recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
         for entry in recipe['entries']:
          name=entry['name'];target=entry['target'];meta=api._specs[name]['metadata'];runtime='rank_dispatch' in entry
          rank=3 if runtime else meta.get('x',{}).get('rank',1)
          if 'savgol_irregular'==target:rank=1
          shape=(2,)+(1,)*(rank-2)+(48,) if rank>1 else (48,)
          if target in ('hilbert2','hilbert2_into'):shape=(1,)*(rank-2)+(3,5)
          nx=shape[-1]
          data=np.sin(np.arange(np.prod(shape))*.17).reshape(shape)
          x=typed(data,meta.get('x',dict(category='real')))
          kwargs={};field='values';expected=None;output_shape=shape
          base=target.removesuffix('_into')
          if base=='upfirdn':
           h=typed([.2,.5,.1],meta['h']);kwargs=dict(h=h,x=x,up=2,down=3)
           if rank>1:kwargs['axis']=rank
           expected=signal.upfirdn(h,x,up=2,down=3,axis=-1)
          elif base=='resample_poly':
           taps=typed([.1,.6,.1],meta['taps']);kwargs=dict(x=x,up=2,down=3,taps=taps)
           if rank>1:kwargs['axis']=rank
           expected=signal.resample_poly(x,2,3,axis=-1,window=taps)
          elif base=='decimate':
           kwargs=dict(x=x,q=3)
           if rank>1:kwargs['axis']=rank
           if 'sos' in meta and not meta['sos'].get('optional',False):
            sos=typed([[.2,.1,.03,1.,-.3,.04]],meta['sos']);sos[:,3]=1
            kwargs.update(sos=sos,zero_phase=False)
            expected=signal.sosfilt(sos,x,axis=-1)[...,::3]
           elif 'b' in meta and not meta['b'].get('optional',False):
            b=typed([.2,.1],meta['b']);a=typed([1.,-.4],meta['a']);a[0]=1
            kwargs.update(b=b,a=a,zero_phase=False)
            expected=signal.lfilter(b,a,x,axis=-1)[...,::3]
           else:
            kwargs.update(n=8,ftype='fir')
            expected=signal.decimate(x,3,n=8,ftype='fir',axis=-1)
          elif base=='resample':
           kwargs=dict(x=x,num=31,n_output_times1=0)
           if rank>1:kwargs['axis']=rank
           expected=signal.resample(x,31,axis=-1)
          elif target.startswith('evaluate_'):
           complex_result=meta['weights']['category']=='complex'
           def window(f):return 2+(.1+.2j if complex_result else .1)*f
           kwargs=dict(nx=8,callback=window,n_weights1=8);field='weights'
           expected=window(np.fft.fftfreq(8))
          elif target in ('hilbert','hilbert_into'):
           expected=signal.hilbert(x,axis=-1)
           kwargs=dict(x=x)
           if runtime:kwargs.update(axis=rank)
          elif target in ('hilbert2','hilbert2_into'):
           if runtime:expected=np.stack([signal.hilbert2(row) for row in x.reshape(-1,3,5)]).reshape(shape)
           else:expected=signal.hilbert2(x)
           kwargs=dict(x=x)
           if name=='hilbert2_square':
            kwargs['n']=7;expected=signal.hilbert2(x,7)
          elif target=='detrend':
           kwargs=dict(x=x,kind='linear',breaks=np.array([1,13,49],dtype=np.int32))
           if rank>1:kwargs['axis']=rank
           expected=signal.detrend(x,axis=-1,bp=[0,12,48])
          elif target=='savgol_coeffs':
           kwargs=dict(window_length=5,polyorder=2);expected=signal.savgol_coeffs(5,2)
          elif target in ('savgol_filter','savgol_filter_nd'):
           kwargs=dict(x=x,window_length=5,polyorder=2)
           if rank>1:kwargs['axis']=rank
           expected=signal.savgol_filter(x.real,5,2,axis=-1)
           if np.iscomplexobj(x):expected=expected+1j*signal.savgol_filter(x.imag,5,2,axis=-1)
          elif target=='savgol_irregular':
           times=np.linspace(0,3,48)**1.2;y=typed(1+2*times-.5*times**2,meta['y'])
           kwargs=dict(x=times,y=y,window_length=5,polyorder=2);expected=y
          else:raise AssertionError(target)
          output_shape=np.shape(expected)
          if runtime:
           field='y';kwargs.update(x_shape=np.array(x.shape,dtype=np.int32),y_shape=np.array(output_shape,dtype=np.int32),
                                  x=x.ravel(order='F'),n_y=expected.size)
           expected=expected.ravel(order='F')
          elif field=='values':kwargs.update({'n_values'+str(i):n for i,n in enumerate(output_shape,1)})
          result=getattr(api,name)(**kwargs)
          assert result.status==0,(name,result.status,kwargs)
          np.testing.assert_allclose(result.outputs[field],expected,rtol=3e-9,atol=2e-10,err_msg=name)
          if base=='resample':assert result.outputs['output_times'].size==0
          seen.add((group,name))
        self.assertEqual(len(seen),86)

    def test_facade_all_ranks_and_axes(self):
        api=self.api
        for rank in range(1,16):
            for axis in sorted({0,rank-1}):
                shape=[1]*rank;shape[axis]=32
                if rank>1:shape[(axis+1)%rank]=2
                x=np.sin(np.arange(np.prod(shape))*.17).reshape(shape)
                for complex_data in (False,True):
                    data=x+.2j*x if complex_data else x
                    h=np.array([.2,.5,.1]);h=h+.1j*h if complex_data else h
                    np.testing.assert_allclose(api.upfirdn(h,data,up=2,down=3,axis=axis),
                        signal.upfirdn(h,data,up=2,down=3,axis=axis),rtol=3e-10,atol=2e-11)
                    np.testing.assert_allclose(api.resample_poly(data,2,3,axis=axis,window=h),
                        signal.resample_poly(data,2,3,axis=axis,window=h),rtol=3e-10,atol=2e-11)
                    np.testing.assert_allclose(api.resample(data,21,axis=axis),
                        signal.resample(data,21,axis=axis),rtol=3e-10,atol=2e-11)
                    np.testing.assert_allclose(api.decimate(data,3,n=8,ftype='fir',axis=axis),
                        signal.decimate(data,3,n=8,ftype='fir',axis=axis),rtol=3e-10,atol=2e-11)
                    wanted=signal.savgol_filter(data.real,5,2,axis=axis)
                    if complex_data:wanted=wanted+1j*signal.savgol_filter(data.imag,5,2,axis=axis)
                    np.testing.assert_allclose(api.savgol_filter(data,5,2,axis=axis),wanted,rtol=3e-10,atol=2e-11)
                for n in (None,21,41):
                    np.testing.assert_allclose(api.hilbert(x,N=n,axis=axis),signal.hilbert(x,N=n,axis=axis),
                                               rtol=3e-10,atol=2e-11)
                if rank>=2:
                    other=(axis+1)%rank;axes=(other,axis)
                    for lengths in (None,(3,7),(4,6)):
                        actual=api.hilbert2(x,N=lengths,axes=axes)
                        np.testing.assert_allclose(actual,analytic2(x,lengths,axes),rtol=3e-10,atol=2e-11)

    def test_resampling_windows_times_and_callbacks(self):
        api=self.api
        for complex_data in (False,True):
            x=np.sin(np.arange(96.).reshape(3,32)*.17)
            if complex_data:x=x+.1j*x
            for window in (None,'hann',('kaiser',4.),np.linspace(.5,1.,32)):
                actual,t=api.resample(x,21,t=[.25,.5],axis=-1,window=window)
                expected,et=signal.resample(x,21,t=[.25,.5],axis=-1,window=window)
                np.testing.assert_allclose(actual,expected,rtol=3e-10,atol=2e-11)
                np.testing.assert_allclose(t,et,rtol=3e-13,atol=2e-14)
            for window in (('kaiser',5.),'hann'):
                np.testing.assert_allclose(api.resample_poly(x,2,3,axis=-1,window=window),
                    signal.resample_poly(x,2,3,axis=-1,window=window),rtol=3e-9,atol=2e-10)
            seen=[]
            def window(f):
                self.assertFalse(f.flags.writeable);seen.append(f)
                return 1+.1*f*f
            result=api.resample(x,21,axis=-1,window=window)
            self.assertEqual(len(seen),1)
            np.testing.assert_array_equal(seen[0],np.fft.fftfreq(32))
            np.testing.assert_allclose(result,signal.resample(x,21,axis=-1,window=lambda f:1+.1*f*f),
                                       rtol=3e-10,atol=2e-11)
            marker=RuntimeError('window callback identity')
            def fail(f):raise marker
            with self.assertRaises(RuntimeError) as error:api.resample(x,21,axis=-1,window=fail)
            self.assertIs(error.exception,marker)
            with self.assertRaises(ValueError):api.resample(x,21,axis=-1,window=lambda f:np.ones(2))
            def nested(f):
                return api.resample(np.ones(4),len(f))
            np.testing.assert_allclose(api.resample(x,21,axis=-1,window=nested),
                signal.resample(x,21,axis=-1),rtol=3e-10,atol=2e-11)
        # Complex frequency-domain input retains complex transport even if its values are real.
        x=np.fft.fft(np.sin(np.arange(32.)*.17))
        np.testing.assert_allclose(api.resample(x,21,domain='freq'),signal.resample(x,21,domain='freq'),
                                   rtol=3e-10,atol=2e-11)

    def test_detrending_and_polynomial_helpers(self):
        for rank in (1,2,3):
            shape=(2,)*(rank-1)+(32,)
            x=np.sin(np.arange(np.prod(shape))*.17).reshape(shape)
            for data in (x,x+.2j*x):
                for axis in range(rank):
                    for kind in ('linear','constant','l','c'):
                        n=data.shape[axis];bp=[0,n//2,n]
                        np.testing.assert_allclose(self.api.detrend(data,axis=axis,type=kind,bp=bp),
                            signal.detrend(data,axis=axis,type=kind,bp=bp),rtol=3e-10,atol=2e-11)
        for length in (4,5,7):
            for deriv in (0,1,3):
                for use in ('conv','dot'):
                    for pos in (None,0,length-1):
                        np.testing.assert_allclose(self.api.savgol_coeffs(length,2,deriv=deriv,pos=pos,use=use),
                            signal.savgol_coeffs(length,2,deriv=deriv,pos=pos,use=use),rtol=3e-10,atol=2e-11)
        times=np.linspace(0,3,32)**1.2;query=np.linspace(-.1,3.5,27)
        for complex_data in (False,True):
            y=1+2*times-.5*times**2;factor=1+.2j if complex_data else 1.
            for deriv,expected in ((0,1+2*query-.5*query**2),(1,2-query),(2,-np.ones_like(query))):
                actual=self.api.savgol_irregular(times,factor*y,7,2,deriv=deriv,
                    weights=np.linspace(1,2,32),query=query)
                np.testing.assert_allclose(actual,factor*expected,rtol=3e-9,atol=2e-10)
            self.assertEqual(self.api.savgol_irregular(times,factor*y,7,2,query=[]).size,0)

    def test_custom_filters_layouts_and_validation(self):
        x=np.arange(96.,dtype='>f8').reshape(4,24)[::2,::-2]
        b=np.array([.2,.1]);a=np.array([1.,-.4]);sos=np.array([[.2,.1,.03,1.,-.3,.04]])
        for data in (x,x+.2j*x):
            for coeff in (dict(taps=b),dict(b=b,a=a),dict(sos=sos),dict(sos=sos.astype(complex))):
                expected=(signal.lfilter(b,[1.],data,axis=-1) if 'taps' in coeff else
                          signal.lfilter(b,a,data,axis=-1) if 'b' in coeff else
                          signal.sosfilt(coeff['sos'],data,axis=-1))
                np.testing.assert_allclose(self.api.decimate(data,3,zero_phase=False,**coeff),
                    expected[...,::3],rtol=3e-10,atol=2e-11)
            for mode in ('constant','edge','wrap','reflect','symmetric','line','smooth'):
                np.testing.assert_allclose(self.api.upfirdn(b,data,up=2,down=3,mode=mode),
                    signal.upfirdn(b,np.asarray(data,dtype=data.dtype.newbyteorder('=')),up=2,down=3,mode=mode),
                    rtol=3e-10,atol=2e-11)
        for args in (([],[1.]),([1.],[])):
            with self.assertRaises(ValueError):self.api.upfirdn(*args)
        for q in (0,-1,True,2**31):
            with self.assertRaises((TypeError,ValueError)):self.api.decimate([1.,2.],q)
        with self.assertRaises(ValueError):self.api.resample([1.,2.],0)
        with self.assertRaises(ValueError):self.api.resample([1.,2.],3,t=[0.])
        with self.assertRaises(TypeError):self.api.hilbert([1+1j])
        with self.assertRaises(ValueError):self.api.hilbert2(np.ones((2,3)),axes=(0,0))
        with self.assertRaises(ValueError):self.api.detrend(np.ones((1,)*4))
        with self.assertRaises(TypeError):self.api.detrend([1.,2.],bp=[.5])
        with self.assertRaises(TypeError):self.api.savgol_coeffs(5,2,pos=.5)
        with self.assertRaises(ValueError):self.api.savgol_filter([1.,2.],5,2)
        with self.assertRaises(ValueError):self.api.savgol_irregular([0.,0.],[1.,2.],2,1)

    def test_native_regressions(self):
        for name in ('test_signal_multirate_optional_arrays','test_signal_hilbert_empty',
                     'test_signal_design_optional_frequencies','test_signal_resample_named_windows',
                     'test_signal_nd_optional_arrays'):
            executable=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                ROOT/'test'/(name+'.f90'),*self.objects,'-o',executable],
                cwd=self.folder,staging=self.folder)
            fixture.run([executable],env=self.environment)

    def test_concurrent_independent_calls(self):
        gate=Barrier(4,timeout=30)
        def work(k):
            x=np.sin(np.arange(8*1024).reshape(8,1024)*.017)+.1*k
            if (k//4)%2:x=x+.2j*x
            for mode in ('fir','iir'):
                expected=signal.decimate(x,3,n=8 if mode=='fir' else 4,ftype=mode,axis=-1)
                gate.wait()
                actual=self.api.decimate(x,3,n=8 if mode=='fir' else 4,ftype=mode)
                np.testing.assert_allclose(actual,expected,rtol=3e-8,atol=2e-9)
            gate.wait()
            np.testing.assert_allclose(self.api.savgol_filter(x,9,3),
                signal.savgol_filter(x.real,9,3)+(1j*signal.savgol_filter(x.imag,9,3) if np.iscomplexobj(x) else 0),
                rtol=3e-9,atol=2e-10)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_raw_transport_rejection_and_empty_buffers(self):
        raw=self.raw_groups['signal_analytic_nd']
        shape=np.array([2**30,3,0],dtype=np.int32)
        r=raw.hilbert_into(x_shape=shape.copy(),y_shape=shape.copy(),x=np.empty(0),axis=2,n_y=0)
        self.assertEqual(r.status,0)
        r=raw.hilbert_into(x_shape=np.array([0],dtype=np.int32),y_shape=np.array([7],dtype=np.int32),
                           x=np.empty(0),n=7,n_y=7)
        self.assertEqual(r.status,0);np.testing.assert_allclose(r.outputs['y'],0,atol=1e-14)
        self.assertNotEqual(raw.hilbert_into([2],[3],[1.,2.],n_y=3).status,0)
        self.assertEqual(raw.hilbert_into([2],[2],[1.,2.],axis=0,n_y=2).status,1)
        # Correctly typed flat buffers cannot make invalid shape metadata valid.
        self.assertEqual(raw.hilbert_into([3],[2],[1.,2.],n_y=2).status,9)
        self.assertEqual(raw.hilbert_into([-1],[0],[],n_y=0).status,9)
        rate=self.raw_groups['signal_rate_nd']
        self.assertEqual(rate.resample_into_real([2],[3],[1.,2.],num=3,t=[0.,1.],
                                                 n_y=3,n_output_times1=0).status,11)
        self.assertEqual(self.api.detrend([]).size,0)
        self.assertEqual(self.api.hilbert(np.empty((0,7)),axis=1).shape,(0,7))

    def test_strict_c_cpp_clients(self):
        parameters={};symbols={};lines=[]
        for group in UTILITY_GROUPS:
            lines.append('#include "scifort_generated_'+group+'.h"')
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            parameters.update({symbol:re.findall(r'\barg_(\w+)\b',args)
                for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)})
            config=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            symbols.update({name:p['symbol'] for name,p in config['subroutines'].items()})
        self.assertEqual(len(parameters),86)
        lines+=['static int window(int n,const double*x,int m,double*y,void*p){',
                'int i;(*(int*)p)++;if(n!=m)return 1;',
                'for(i=0;i<n;i++){y[i]=2+x[i];}return 0;}',
                'static int fail(int n,const double*x,int m,double*y,void*p){',
                '(*(int*)p)++;if(n>0 && m>0)y[0]=99*x[0];return 1;}',
                'int main(void){int status=0,calls=0;',
                'double h[2]={1,1},x[3]={1,2,3},y[4]={0},weights[4]={0};']
        lines+=['(void)&'+symbol+';' for symbol in parameters]
        symbol=symbols['upfirdn_rr']
        values=dict(n_h1='2',n_x1='3',n_values1='4',h='h',x='x',values='y',status='&status')
        lines+=[symbol+'('+','.join(values.get(p,'0') for p in parameters[symbol])+');',
                'if(status || y[0]!=1 || y[1]!=3 || y[2]!=5 || y[3]!=3)return 1;']
        symbol=symbols['evaluate_real_frequency_window']
        values=dict(nx='4',n_weights1='4',callback='window',callback_context='&calls',
                    weights='weights',status='&status')
        lines+=[symbol+'('+','.join(values[p] for p in parameters[symbol])+');',
                'if(status || calls!=1 || weights[0]!=2 || weights[2]!=1.5)return 2;',
                'calls=0;weights[0]=37;weights[1]=37;weights[2]=37;weights[3]=37;']
        values['callback']='fail'
        lines+=[symbol+'('+','.join(values[p] for p in parameters[symbol])+');',
                'if(status!=8 || calls!=1 || weights[0]!=37 || weights[3]!=37)return 3;',
                'return 0;','}']
        source=self.folder/'signal-utility-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler))
            exe=self.folder/(compiler+'-signal-utility-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',exe])
            fixture.run([exe],env=self.environment)
