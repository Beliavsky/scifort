# SPDX-License-Identifier: MIT
"""Generated convolution/correlation: all raw methods and Python conventions."""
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
from scifort._convolution import CONVOLUTION_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class ConvolutionTests(unittest.TestCase):
    build_label='signal-convolution-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in CONVOLUTION_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw_groups={name:getattr(_generated,name[0].upper()+name[1:])(cls.library)
                        for name in CONVOLUTION_GROUPS}
        cls.api=Signal(cls.raw_groups)

    def test_all_fifty_five_raw_methods(self):
        seen=set();checks=0
        def call(group,name,**kwargs):
            nonlocal checks
            result=getattr(apis[group],name)(**kwargs)
            assert result.status==0,(group,name,result.status,kwargs.keys())
            seen.add((group,name));checks+=1
            return result.outputs
        apis=self.raw_groups;groups=apis

        def inputs(name,rank):
            suffix=name.rsplit('_',1)[-1]
            if suffix in ('rr','cc','rc','cr'):ca,cb=(s=='c' for s in suffix)
            elif name.endswith('_real_complex'):ca,cb=False,True
            elif name.endswith('_complex_real'):ca,cb=True,False
            else:ca=cb=name.endswith('_complex')
            shape=(3,)+(1,)*(rank-1);other=(2,)+(1,)*(rank-1)
            a=np.array([1.,-2.,.5]).reshape(shape)
            b=np.array([.25,2.]).reshape(other)
            if ca:a=a+1j*.3*a
            if cb:b=b+1j*.7*b
            return a,b

        for group in groups:
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            for entry in recipe['entries']:
                name=entry['name'];target=entry['target']
                if target=='correlation_lags':
                    for mode in ('full','same','valid'):
                        wanted=signal.correlation_lags(3,2,mode)
                        np.testing.assert_array_equal(call(group,name,in1_len=3,in2_len=2,mode=mode,n_values1=len(wanted))['values'],wanted)
                elif target=='choose_conv_method':
                    a,b=inputs(name,1)
                    for measure in (None,True):
                        out=call(group,name,in1=a,in2=b,measure=measure,n_times1=2)
                        assert out['values'] in (0,1)
                        if measure:assert np.all(out['times']>=0)
                elif target=='convolution_shape_nd':
                    for rank in range(1,16):
                        n=[3]+[1]*(rank-1);m=[2]+[1]*(rank-1)
                        out=call(group,name,n=n,m=m,n_values1=rank)
                        np.testing.assert_array_equal(out['values'],[4]+[1]*(rank-1))
                elif 'rank_dispatch' in entry:
                    for rank in range(1,16):
                        a,b=inputs(name,rank)
                        for mode in ('full','same','valid'):
                            wanted=getattr(signal,'correlate' if target=='correlate_nd' else 'convolve')(a,b,mode,method='direct')
                            kwargs=dict(in1_shape=np.array(a.shape,dtype=np.int32),in2_shape=np.array(b.shape,dtype=np.int32),
                                y_shape=np.array(wanted.shape,dtype=np.int32),in1=a.ravel(order='F'),in2=b.ravel(order='F'),
                                mode=mode,n_y=wanted.size)
                            if target in ('convolve_nd','correlate_nd'):kwargs['method']='direct'
                            actual=call(group,name,**kwargs)['y'].reshape(wanted.shape,order='F')
                            np.testing.assert_allclose(actual,wanted,rtol=4e-11,atol=3e-12,err_msg=name)
                elif target=='fftconvolve_flat':
                    for rank in range(1,16):
                        a,b=inputs('both_complex',rank)
                        wanted=signal.fftconvolve(a,b)
                        out=call(group,name,a=a.ravel(order='F'),b=b.ravel(order='F'),
                            n=np.array(a.shape,dtype=np.int32),m=np.array(b.shape,dtype=np.int32),
                            out_dims=np.array(wanted.shape,dtype=np.int32),n_result1=wanted.size)
                        np.testing.assert_allclose(out['result'].reshape(wanted.shape,order='F'),wanted,rtol=4e-11,atol=3e-12)
                else:
                    match=re.search('_r([23])_',name)
                    rank=int(match[1]) if match else 2 if target.endswith('2d') else 1
                    a,b=inputs(name,rank)
                    for mode in ('full','same','valid'):
                        if target.endswith('2d'):
                            for boundary in ('fill','wrap','symm'):
                                wanted=getattr(signal,target)(a,b,mode=mode,boundary=boundary,fillvalue=.3)
                                dims={'n_values'+str(i):n for i,n in enumerate(wanted.shape,1)}
                                out=call(group,name,in1=a,in2=b,mode=mode,boundary=boundary,fillvalue=.3,**dims)
                                np.testing.assert_allclose(out['values'],wanted,rtol=4e-11,atol=3e-12,err_msg=name)
                        else:
                            wanted=getattr(signal,target)(a,b,mode=mode)
                            kwargs=dict(zip(('a','b') if 'a' in entry['argument_docs'] else ('in1','in2'),(a,b)))
                            kwargs.update(mode=mode,**{'n_values'+str(i):n for i,n in enumerate(wanted.shape,1)})
                            np.testing.assert_allclose(call(group,name,**kwargs)['values'],wanted,rtol=4e-11,atol=3e-12,err_msg=name)
        expected={(group,e['name']) for group in groups for e in json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())['entries']}
        assert seen==expected,(expected-seen)
        assert len(seen)==55
        self.assertEqual(len(seen),55)

    def test_facade_all_ranks_types_modes_axes_and_boundaries(self):
        api=self.api
        checks=0
        for rank in range(1,16):
            for ca,cb in ((False,False),(True,True),(False,True),(True,False)):
                a=np.array([1.,-2.,.5]).reshape((3,)+(1,)*(rank-1))
                b=np.array([.25,2.]).reshape((2,)+(1,)*(rank-1))
                if ca:a=a+.3j*a
                if cb:b=b+.7j*b
                for mode in ('full','same','valid'):
                    for method in ('convolve','correlate','fftconvolve','oaconvolve'):
                        wanted=getattr(signal,method)(a,b,mode=mode)
                        actual=getattr(api,method)(a,b,mode=mode)
                        np.testing.assert_allclose(actual,wanted,rtol=4e-11,atol=3e-12,err_msg=str((rank,ca,cb,method,mode)))
                        checks+=1
        for shape_a,shape_b,axes in (((3,2,1),(2,1,4),(0,)),((2,3,4),(1,2,2),(1,2))):
            a=np.arange(np.prod(shape_a),dtype=float).reshape(shape_a)
            b=np.arange(np.prod(shape_b),dtype=float).reshape(shape_b)+.25j
            for mode in ('full','same','valid'):
                for method in ('fftconvolve','oaconvolve'):
                    np.testing.assert_allclose(getattr(api,method)(a,b,mode=mode,axes=axes),
                        getattr(signal,method)(a,b,mode=mode,axes=axes),rtol=4e-11,atol=3e-12)
                    checks+=1
        a=np.arange(12.).reshape(3,4);b=np.array([[.25,2.],[-1.,.5]])
        for ca,cb in ((False,False),(True,True),(False,True),(True,False)):
            x=a+.3j*a if ca else a;y=b+.7j*b if cb else b
            for method in ('convolve2d','correlate2d'):
                for mode in ('full','same','valid'):
                    for boundary in ('fill','wrap','symm'):
                        np.testing.assert_allclose(getattr(api,method)(x,y,mode,boundary,.25),
                            getattr(signal,method)(x,y,mode,boundary,.25),rtol=4e-11,atol=3e-12)
                        checks+=1
        for n in range(1,9):
            for m in range(1,9):
                for mode in ('full','same','valid'):
                    np.testing.assert_array_equal(api.correlation_lags(n,m,mode),signal.correlation_lags(n,m,mode))
                    checks+=1
        for measure in (None,False,True):
            result=api.choose_conv_method(a.ravel(),b.ravel(),measure=measure)
            if measure:
                label,times=result;assert label in ('direct','fft') and min(times.values())>=0
            else:assert result in ('direct','fft')
            checks+=1
        self.assertEqual(checks,999)

    def test_methods_layout_aliases_and_concurrent_calls(self):
        a=np.arange(24.,dtype='>f8').reshape(4,6)[::2,::2]
        b=np.array([[.25,2.],[-1.,.5]])
        for ca,cb in ((False,False),(True,True),(False,True),(True,False)):
            x=a+.3j*a if ca else a;y=b+.7j*b if cb else b
            reference_x=np.asarray(x,dtype=np.complex128 if ca else np.float64)
            reference_y=np.asarray(y,dtype=np.complex128 if cb else np.float64)
            for method in ('auto','direct','fft'):
                for operation in ('convolve','correlate'):
                    for mode in ('full','same','valid'):
                        np.testing.assert_allclose(getattr(self.api,operation)(x,y,mode,method),
                            getattr(signal,operation)(reference_x,reference_y,mode,method),
                            rtol=4e-11,atol=3e-12)
        for operation in ('convolve','correlate','fftconvolve','oaconvolve'):
            np.testing.assert_allclose(getattr(self.api,operation)(a,a),
                getattr(signal,operation)(a.astype(np.float64),a.astype(np.float64)),
                rtol=4e-11,atol=3e-12)
        def work(k):
            x=np.array([1.,2.,3.])+k
            for operation in ('convolve','correlate','fftconvolve','oaconvolve'):
                np.testing.assert_allclose(getattr(self.api,operation)(x,x),
                    getattr(signal,operation)(x,x),rtol=4e-11,atol=3e-12)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))

    def test_invalid_inputs_and_native_output_shapes(self):
        for operation in ('convolve','correlate','fftconvolve','oaconvolve'):
            method=getattr(self.api,operation)
            for a,b in (([],[1.]),(np.ones((2,2)),np.ones(2)),(np.ones((1,)*16),np.ones((1,)*16))):
                with self.assertRaises(ValueError):method(a,b)
            with self.assertRaises(TypeError):method(['invalid'],[1.])
            with self.assertRaises(ValueError):method([1.],[1.],mode='bad')
        for axes in ((),(0,0),2,True):
            with self.assertRaises((ValueError,TypeError)):
                self.api.fftconvolve(np.ones((2,3)),np.ones((2,3)),axes=axes)
        with self.assertRaises(ValueError):self.api.convolve2d([1.],[2.])
        with self.assertRaises(ValueError):self.api.choose_conv_method(np.ones((2,2)),np.ones((2,2)))
        with self.assertRaises(TypeError):self.api.choose_conv_method([1.],[2.],measure=1)
        with self.assertRaises(ValueError):self.api.correlation_lags(0,1)
        with self.assertRaises(ValueError):self.api.correlation_lags(2**31,1)
        with self.assertRaises(TypeError):self.api.correlation_lags(True,1)
        raw=self.raw_groups['signal_convolution']
        self.assertEqual(raw.convolve_real([1.,2.],[3.,4.],n_values1=1).status,9)
        shapes=self.raw_groups['signal_convolution_nd']
        for n,m in ((2**31-1,1),(1,2**31-1)):
            result=shapes.convolution_shape_nd([n],[m],n_values1=1)
            self.assertEqual(result.status,0)
            np.testing.assert_array_equal(result.outputs['values'],[2**31-1])
        self.assertEqual(shapes.convolution_shape_nd([2**31-1],[2],n_values1=1).status,1)
        for mode in (None,'full','same','valid'):
            for operation in ('convolve','correlate'):
                np.testing.assert_allclose(getattr(self.api,operation)([1.,2.],[3.,4.],mode),
                    getattr(signal,operation)([1.,2.],[3.,4.],'full' if mode is None else mode),
                    rtol=4e-11,atol=3e-12)

    def test_concurrent_multidimensional_buffer_views(self):
        gate=Barrier(4,timeout=15)
        def work(k):
            shape=(4,6,8,2)
            x=np.sin(np.arange(np.prod(shape)).reshape(shape)*.03)+k
            kernel=np.arange(12.).reshape(2,2,3,1)*.02
            variant=(k//4)%4
            if variant in (1,3):x=x+.25j*x
            if variant in (1,2):kernel=kernel-.2j*kernel
            for operation in ('convolve','correlate','fftconvolve','oaconvolve'):
                reference=getattr(signal,operation)(x,kernel)
                gate.wait()
                actual=getattr(self.api,operation)(x,kernel)
                np.testing.assert_allclose(actual,reference,rtol=4e-11,atol=3e-12)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_direct_native_optional_axes_regression(self):
        executable=self.folder/'native-optional-axes.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'test/test_signal_fftconvolve_optional_axes.f90',*self.objects,'-o',executable],
            cwd=self.folder,staging=self.folder)
        fixture.run([executable],env=self.environment)

    def test_strict_c_cpp_clients(self):
        parameters={};policies={}
        lines=[]
        for group in CONVOLUTION_GROUPS:
            lines.append('#include "scifort_generated_'+group+'.h"')
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            parameters.update({symbol:re.findall(r'\barg_(\w+)\b',args)
                for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)})
            config=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            policies.update(config['subroutines'])
        self.assertEqual(len(parameters),55)
        lines+=['int main(void){','int status=0,value=-1;',
                'int n[1]={3},m[1]={2},shape[1]={4};',
                'double a[3]={1,-2,.5},b[2]={.25,2},y[4]={0},times[2]={0};']
        lines+=['(void)&'+symbol+';' for symbol in parameters]
        for name in ('convolve_real','choose_conv_method_real','convolve_nd_rr'):
            policy=policies[name];symbol=policy['symbol']
            values=dict(r='1',n_in11='3',n_in21='2',n_values1='4',n_times1='2',
                n_in1='3',n_in2='2',n_y='4',in1_shape='n',in2_shape='m',y_shape='shape',
                in1='a',in2='b',values='&value' if name.startswith('choose') else 'y',
                times='times',status='&status',y='y',axes='n')
            lines+=[symbol+'('+','.join(values.get(p,'0') for p in parameters[symbol])+');',
                    'if(status)return 1;']
            if name.startswith('choose'):lines.append('if(value<0 || value>1)return 2;')
            else:lines.append('if(y[0]!=.25 || y[1]!=1.5 || y[2]!=-3.875 || y[3]!=1)return 3;')
        lines+=['return 0;','}']
        source=self.folder/'convolution-client.c'
        source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler))
            executable=self.folder/(compiler+'-convolution-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)
