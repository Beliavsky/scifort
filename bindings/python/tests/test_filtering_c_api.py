# SPDX-License-Identifier: MIT
"""Generated filtering: raw transport, native regression and Python conventions."""
import json
import itertools
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import signal
from scifort import _generated
from scifort.signal import Signal
from scifort._filtering import FILTERING_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture
from filtering_reference import reference_complex_gust as tf_gust, gust_sos_reference as sos_gust

def cast(data,info,coeff=False):
    value=np.array(data,dtype=float)
    if info['category']=='complex':
        value=value.astype(complex)
        if coeff:value[-1]+=.03j
        else:value+=.1j*value
    return value

def ref_filter(target,b,a,sos,x,zi,method):
    if target=='lfilter':return signal.lfilter(b,a,x,zi=zi)
    if target=='sosfilt':return signal.sosfilt(sos,x,zi=zi)
    if method!='gust':
        return (signal.filtfilt(b,a,x) if target=='filtfilt' else signal.sosfiltfilt(sos,x)),None
    values=np.empty(x.shape,dtype=complex)
    for index in np.ndindex(x.shape[:-1]):
        values[index]=(tf_gust(b.astype(complex),a.astype(complex),x[index].astype(complex),-1)
                       if target=='filtfilt' else sos_gust(sos,x[index],-1))
    return values,None


class FilteringTests(unittest.TestCase):
    build_label='signal-filtering-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in FILTERING_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw_groups={name:getattr(_generated,name[0].upper()+name[1:])(cls.library)
                        for name in FILTERING_GROUPS}
        cls.api=Signal(cls.raw_groups)

    def test_all_eighty_two_raw_methods(self):
        for absent in (False,True):
            self._all_raw(absent)

    def _all_raw(self,absent):
        apis=self.raw_groups;groups=FILTERING_GROUPS
        seen=set()
        for group in groups:
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            api=apis[group]
            for entry in recipe['entries']:
                name=entry['name'];target=entry['target'];spec=api._specs[name];meta=spec['metadata']
                if absent and target not in ('lfilter','sosfilt'):continue
                runtime=bool(entry.get('rank_dispatch'))
                rank=3 if runtime else meta.get('x',{}).get('rank',1)
                shape=(2,)+(1,)*(rank-2)+(48,) if rank>1 else (48,)
                b=cast([.2,.1],meta.get('b',dict(category='real')),True)
                a=cast([1.,-.4],meta.get('a',dict(category='real')),True)
                sos=np.array([[.2,.1,.05,1.,-.3,.08],[.5,-.1,.03,1.,-.2,.02]])
                if meta.get('sos',{}).get('category')=='complex':
                    sos=sos.astype(complex);sos[:,:3]*=1+.1j;sos[:,4:]+=.01j
                x=cast(np.sin(np.arange(np.prod(shape)).reshape(shape)*.17),meta.get('x',dict(category='real')))
                state_shape=list(shape);state_shape[-1]=max(len(a),len(b))-1
                is_sos='sos' in meta
                if is_sos:state_shape=[len(sos),*shape];state_shape[-1]=2
                zi=cast(np.full(state_shape,0. if absent else .125),meta.get('zi',dict(category='real')))
                kwargs={};expected=None;expected_state=None;field='values'
                if target.startswith('valid_sos_gust'):
                    kwargs=dict(sos=sos,n=48);expected=True
                elif target=='lfilter_zi':
                    kwargs=dict(b=b,a=a,n_values1=max(len(a),len(b))-1)
                    expected=signal.lfilter_zi(b,a)
                elif target=='sosfilt_zi':
                    kwargs=dict(sos=sos,n_values1=len(sos),n_values2=2)
                    expected=signal.sosfilt_zi(sos)
                elif target=='lfiltic':
                    history_y=cast([.4,-.2],meta['y']);history_x=cast([.3,.1],meta['x'])
                    kwargs=dict(b=b,a=a,y=history_y,x=history_x,n_values1=max(len(a),len(b))-1)
                    expected=signal.lfiltic(b,a,history_y,history_x)
                else:
                    base=target.removesuffix('_nd').removesuffix('_gust')
                    method='gust' if target.endswith('_gust') else 'pad'
                    expected,expected_state=ref_filter(base,b,a,sos,x,zi,method)
                    kwargs=dict(sos=sos) if is_sos else dict(b=b,a=a)
                    if runtime:
                        field='y';kwargs.update(x_shape=np.asarray(shape,dtype=np.int32),
                            y_shape=np.asarray(shape,dtype=np.int32),x=x.ravel(order='F'),n_y=x.size)
                        if 'zi' in meta:
                            native_shape=[zi.size] if is_sos else state_shape
                            kwargs.update(zi_shape=np.asarray(native_shape,dtype=np.int32),
                                zf_shape=np.asarray(native_shape,dtype=np.int32),zi=zi.ravel(order='F'),
                                want_zf=1,n_zf=zi.size)
                        expected=expected.ravel(order='F')
                        if expected_state is not None:expected_state=expected_state.ravel(order='F')
                    else:
                        kwargs['x']=x
                        kwargs.update({'n_values'+str(i):n for i,n in enumerate(shape,1)})
                        if 'zi' in meta:kwargs['zi']=None if absent else zi
                        if 'zf' in meta:kwargs.update({'n_zf'+str(i):n for i,n in enumerate(state_shape,1)})
                result=getattr(api,name)(**kwargs)
                assert result.status==0,(group,name,result.status)
                np.testing.assert_allclose(result.outputs[field],expected,rtol=2e-9,atol=2e-11,err_msg=name)
                if expected_state is not None:
                    np.testing.assert_allclose(result.outputs['zf'],expected_state,rtol=2e-9,atol=2e-11,err_msg=name+' state')
                seen.add((group,name))
        self.assertEqual(len(seen),30 if absent else 82)

    def test_nd_state_presence_and_ranks(self):
        calls=0
        for group in ('signal_filter','signal_sos_filter'):
            api=self.raw_groups[group]
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            for entry in recipe['entries']:
                if not entry.get('rank_dispatch'):continue
                name=entry['name'];meta=api._specs[name]['metadata'];is_sos='sos' in meta
                b=cast([.2,.1],meta.get('b',dict(category='real')),True)
                a=cast([1.,-.4],meta.get('a',dict(category='real')),True)
                sos=np.array([[.2,.1,.05,1.,-.3,.08],[.5,-.1,.03,1.,-.2,.02]])
                if meta.get('sos',{}).get('category')=='complex':
                    sos=sos.astype(complex);sos[:,:3]*=1+.1j;sos[:,4:]+=.01j
                for rank in range(1,16):
                    for axis in sorted({0,rank-1}):
                        shape=[1]*rank;shape[axis]=32
                        if rank>1:shape[(axis+1)%rank]=2
                        x=cast(np.sin(np.arange(np.prod(shape)).reshape(shape)*.17),meta['x'])
                        state_shape=shape.copy();state_shape[axis]=1
                        if is_sos:state_shape=[len(sos),*shape];state_shape[axis+1]=2
                        size=int(np.prod(state_shape))
                        seed=cast(np.arange(size).reshape(state_shape,order='F')*.03+.07,meta['zi'])
                        state_native_shape=[size] if is_sos else state_shape
                        for use_seed,want_last in itertools.product((False,True),repeat=2):
                            expected_y,expected_state=(signal.sosfilt(sos,x,axis=axis,zi=seed if use_seed else np.zeros_like(seed))
                                if is_sos else signal.lfilter(b,a,x,axis=axis,zi=seed if use_seed else np.zeros_like(seed)))
                            kwargs=dict(sos=sos) if is_sos else dict(b=b,a=a)
                            kwargs.update(x_shape=np.asarray(shape,dtype=np.int32),y_shape=np.asarray(shape,dtype=np.int32),
                                zi_shape=np.asarray(state_native_shape if use_seed else [-9],dtype=np.int32),
                                zf_shape=np.asarray(state_native_shape if want_last else [-8],dtype=np.int32),
                                x=x.ravel(order='F'),zi=seed.ravel(order='F') if use_seed else None,
                                want_zf=int(want_last),n_y=x.size,n_zf=size if want_last else 0,axis=axis+1)
                            result=getattr(api,name)(**kwargs)
                            assert result.status==0,(name,rank,axis,use_seed,want_last,result.status)
                            np.testing.assert_allclose(result.outputs['y'],expected_y.ravel(order='F'),rtol=2e-10,atol=2e-12)
                            if want_last:
                                np.testing.assert_allclose(result.outputs['zf'],expected_state.ravel(order='F'),rtol=2e-10,atol=2e-12)
                            else:assert result.outputs['zf'] is None
                            calls+=1
        self.assertEqual(calls,1392)

    def test_python_axes_states_padding_and_helpers(self):
        api=self.api
        calls=0
        for complex_data in (False,True):
         b=np.array([.2,.1,.05]);a=np.array([1.,-.4]);sos=np.array([[.2,.1,.05,1.,-.3,.08],[.5,-.1,.03,1.,-.2,.02]])
         if complex_data:b=b+.01j;sos=sos.astype(complex);sos[:,:3]+=.01j
         for rank in range(1,16):
          for axis in sorted({0,rank-1}):
           shape=[1]*rank;shape[axis]=32
           if rank>1:shape[(axis+1)%rank]=2
           x=np.sin(np.arange(np.prod(shape))*.17).reshape(shape)
           if complex_data:x=x+.1j*x
           for sos_mode in (False,True):
            state_shape=list(shape);state_shape[axis]=2
            if sos_mode:state_shape=[len(sos),*state_shape]
            zi=np.full(state_shape,.125,dtype=complex if complex_data else float)
            filt=api.sosfilt if sos_mode else api.lfilter
            ref=signal.sosfilt if sos_mode else signal.lfilter
            coeff=(sos,) if sos_mode else (b,a)
            for use_zi in (False,True):
             expected,expected_state=ref(*coeff,x,axis=axis,zi=zi if use_zi else np.zeros_like(zi))
             for want in (False,True,None):
              actual=filt(*coeff,x,axis=axis,zi=zi if use_zi else None,return_state=want)
              paired=use_zi if want is None else want
              np.testing.assert_allclose(actual[0] if paired else actual,expected,rtol=2e-10,atol=2e-12)
              if paired:np.testing.assert_allclose(actual[1],expected_state,rtol=2e-10,atol=2e-12)
              calls+=1
           for padtype in ('odd',None):
            for filt,ref,coeff in ((api.filtfilt,signal.filtfilt,(b,a)),(api.sosfiltfilt,signal.sosfiltfilt,(sos,))):
             actual=filt(*coeff,x,axis=axis,padtype=padtype)
             expected=ref(*coeff,x,axis=axis,padtype=padtype)
             np.testing.assert_allclose(actual,expected,rtol=2e-9,atol=2e-11);calls+=1
         np.testing.assert_allclose(api.lfilter_zi(b,a),signal.lfilter_zi(b,a),rtol=2e-11,atol=2e-12)
         np.testing.assert_allclose(api.sosfilt_zi(sos),signal.sosfilt_zi(sos),rtol=2e-11,atol=2e-12)
         for hx in (None,[],[.2,.3]):
          np.testing.assert_allclose(api.lfiltic(b,a,[.3],hx),signal.lfiltic(b,a,[.3],hx),rtol=2e-11,atol=2e-12)
        for shape in ((0,),(2,0),(0,2),(2,0,3)):
         for axis in range(len(shape)):
          x=np.empty(shape)
          y,z=api.lfilter([2.],[1.],x,axis=axis,return_state=True)
          assert y.shape==shape and z.shape[axis]==0
          assert z.size==0
        for shape in ((10,),(2,10)):
         x=np.arange(np.prod(shape)).reshape(shape)
         actual,state=api.lfilter([2.],[1.],x,return_state=True)
         np.testing.assert_array_equal(actual,2*x);assert state.size==0
        self.assertEqual(calls,928)

    def test_gustafsson_axes_and_truncation(self):
        for complex_data in (False,True):
            b=np.array([.2,.1,.05]);a=np.array([1.,-.4])
            sos=np.array([[.2,.1,.05,1.,-.3,.08],[.5,-.1,.03,1.,-.2,.02]])
            if complex_data:
                b=b+.01j;sos=sos.astype(complex);sos[:,:3]+=.01j
            for axis in (0,1,-1):
                x=np.sin(np.arange(96.).reshape(3,32)*.17)
                if axis==0:x=x.T
                if complex_data:x=x+.1j*x
                for irlen in (None,1,7):
                    moved=np.moveaxis(x,axis,-1)
                    for sos_mode in (False,True):
                        expected=np.empty(moved.shape,dtype=complex)
                        for index in np.ndindex(moved.shape[:-1]):
                            expected[index]=(sos_gust(sos,moved[index],-1 if irlen is None else irlen)
                                if sos_mode else tf_gust(b.astype(complex),a.astype(complex),
                                    moved[index].astype(complex),-1 if irlen is None else irlen))
                        actual=(self.api.sosfiltfilt(sos,x,axis=axis,method='gust',irlen=irlen)
                            if sos_mode else self.api.filtfilt(b,a,x,axis=axis,method='gust',irlen=irlen))
                        np.testing.assert_allclose(actual,np.moveaxis(expected,-1,axis),rtol=3e-9,atol=3e-11)

    def test_invalid_parameters_shapes_and_output_transport(self):
        api=self.api
        for b,a in (([],[1.]),([1.],[]),([1.],[0.]),([np.nan],[1.]),([1.],[np.inf])):
            with self.assertRaises(ValueError):api.lfilter(b,a,[1.,2.])
        for axis in (2,-3,True):
            with self.assertRaises((ValueError,TypeError)):api.lfilter([1.],[1.],np.ones((2,3)),axis=axis)
        for seed in (np.ones(1),np.ones((2,1))):
            with self.assertRaises(ValueError):api.lfilter([1.,2.,3.],[1.],np.ones((2,3)),zi=seed)
        with self.assertRaises(TypeError):api.lfilter([1.],[1.],[1.],return_state=1)
        with self.assertRaises(TypeError):api.lfilter(['bad'],[1.],[1.])
        for sos in ([],np.ones(6),np.ones((1,5)),np.zeros((1,6))):
            with self.assertRaises(ValueError):api.sosfilt(sos,[1.,2.])
        for options in (dict(padtype='bad'),dict(padlen=-1),dict(method='bad'),dict(method='gust',irlen=0)):
            with self.assertRaises(ValueError):api.filtfilt([.2,.1],[1.,-.4],np.ones(32),**options)
        # Absent descriptors are intentionally invalid: they must not be inspected.
        raw=self.raw_groups['signal_filter'];shape=np.array([4],dtype=np.int32)
        options=dict(b=[.2,.1],a=[1.,-.4],x=[1.,2.,3.,4.],x_shape=shape.copy(),
            y_shape=shape.copy(),zi_shape=np.array([-9],dtype=np.int32),
            zf_shape=np.array([-8],dtype=np.int32),n_y=4)
        self.assertEqual(raw.lfilter_nd_real(**options).status,0)
        with self.assertRaises(ValueError):raw.lfilter_nd_real(**options,want_zf=2)
        for update in (dict(axis=0),dict(y_shape=[3]),dict(n_y=3)):
            values=dict(options);values.update(update)
            self.assertNotEqual(raw.lfilter_nd_real(**values).status,0)
        values=dict(options,zi=[.3],zi_shape=np.array([2],dtype=np.int32))
        self.assertEqual(raw.lfilter_nd_real(**values).status,9)
        state=np.full(1,37.)
        values=dict(options,b=[.2,.1],a=[0.],want_zf=1,n_zf=1,
                    zf_shape=np.array([1],dtype=np.int32),out={'zf':state})
        self.assertNotEqual(raw.lfilter_nd_real(**values).status,0)
        np.testing.assert_array_equal(state,[37.])
        self.assertEqual(raw.lfilter_real([.2,.1],[1.,-.4],[1.,2.],n_values1=1,n_zf1=1).status,9)

    def test_layout_broadcasts_shared_views_and_concurrent_calls(self):
        x=np.arange(96.,dtype='>f8').reshape(4,24)[::2,::-2]
        b=np.array([.2,.1,.05]);a=np.array([1.,-.4]);seed=np.array([[.1,.2]])
        actual,last=self.api.lfilter(b,a,x,zi=seed)
        wanted,state=signal.lfilter(b,a,x.astype(float),zi=np.broadcast_to(seed,(2,2)).copy())
        np.testing.assert_allclose(actual,wanted,rtol=2e-11,atol=2e-12)
        np.testing.assert_allclose(last,state,rtol=2e-11,atol=2e-12)
        # Coefficients may share the signal's storage at the facade boundary.
        view=np.linspace(.05,.1,32)
        np.testing.assert_allclose(self.api.lfilter(view[:2],[1.,-.4],view),
                                   signal.lfilter(view[:2],[1.,-.4],view),rtol=2e-11,atol=2e-12)
        gate=Barrier(4,timeout=15)
        def work(k):
            samples=np.full((32,8192),float(k+1))
            gate.wait()
            values,states=self.api.lfilter([2.],[1.],samples,return_state=True)
            np.testing.assert_array_equal(values,2*samples)
            assert states.shape==(32,0)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_empty_sos_states_nonfinite_samples_and_normalization(self):
        sos=np.array([[.2,.1,.05,1.,-.3,.08]])
        for shape in ((0,),(2,0),(0,2),(2,0,3)):
            for axis in range(len(shape)):
                x=np.empty(shape);natural=[1,*shape];natural[axis+1]=2
                seed=np.full(natural,.125)
                actual,state=self.api.sosfilt(sos,x,axis=axis,zi=seed)
                self.assertEqual(actual.shape,shape)
                np.testing.assert_array_equal(state,seed)
        for shape in ((0,32),(32,0)):
            axis=1 if shape[0]==0 else 0
            for operation,coeff in (('filtfilt',([.2,.1],[1.,-.4])),('sosfiltfilt',(sos,))):
                for method in ('pad','gust'):
                    actual=getattr(self.api,operation)(*coeff,np.empty(shape),axis=axis,method=method)
                    self.assertEqual(actual.shape,shape)
        for samples in ([1.,np.nan,3.],[1.,np.inf,3.],[1.,-np.inf,3.]):
            with np.errstate(invalid='ignore'):
                np.testing.assert_allclose(self.api.lfilter([.2,.1],[2.,-.4],samples),
                    signal.lfilter([.2,.1],[2.,-.4],samples),equal_nan=True)
        samples=np.sin(np.arange(32.)*.17)
        np.testing.assert_allclose(self.api.lfilter([.2,.1],[2.,-.4],samples),
            signal.lfilter([.2,.1],[2.,-.4],samples),rtol=2e-11,atol=2e-12)
        with self.assertRaises(ValueError):self.api.lfilter([.2,.1],[1.,-.4],[1.],zi=[np.nan])
        with self.assertRaises(ValueError):self.api.lfilter_zi([1.],[1.,-1.])

    def test_direct_native_optional_states(self):
        executable=self.folder/'native-optional-states.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'test/test_signal_lfilter_optional_states.f90',*self.objects,'-o',executable],
            cwd=self.folder,staging=self.folder)
        fixture.run([executable],env=self.environment)

    def test_strict_c_cpp_clients(self):
        parameters={};symbols={};lines=[]
        for group in FILTERING_GROUPS:
            lines.append('#include "scifort_generated_'+group+'.h"')
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            parameters.update({symbol:re.findall(r'\barg_(\w+)\b',args)
                for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)})
            policy=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            symbols.update({name:p['symbol'] for name,p in policy['subroutines'].items()})
        self.assertEqual(len(parameters),82)
        lines+=['int main(void){','int status=0;',
                'int shape[1]={4},state_shape[1]={1};',
                'double b[2]={.2,.1},a[2]={1.,-.4},x[4]={1.,2.,3.,4.};',
                'double y[4]={0},seed[1]={.125},last[1]={0};']
        lines+=['(void)&'+symbol+';' for symbol in parameters]
        symbol=symbols['lfilter_nd_real']
        values=dict(n_b1='2',n_a1='2',rank_x='1',n_x='4',rank_y='1',n_y='4',
            rank_zi='1',n_zi='1',rank_zf='1',n_zf='1',x_shape='shape',y_shape='shape',
            zi_shape='state_shape',zf_shape='state_shape',b='b',a='a',x='x',y='y',
            has_zi='1',zi='seed',want_zf='1',zf='last',status='&status',has_axis='1',axis='1')
        lines+=[symbol+'('+','.join(values[p] for p in parameters[symbol])+');',
                'if(status || y[0]<.324999999 || y[0]>.325000001)return 1;',
                'if(last[0]<=0)return 2;','last[0]=37.;']
        for flag in ('has_zi','want_zf'):
            invalid=dict(values);invalid[flag]='2'
            lines+=[symbol+'('+','.join(invalid[p] for p in parameters[symbol])+');',
                    'if(status!=9 || last[0]!=37.)return 3;']
        lines+=['return 0;','}']
        source=self.folder/'filtering-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertTrue(shutil.which(compiler))
            executable=self.folder/(compiler+'-filtering-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)
