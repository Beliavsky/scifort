# SPDX-License-Identifier: MIT
"""Generated FFT interfaces, all ranks, native plans and independent references."""
import inspect
import math
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import fft as reference
from scifort import _generated
from scifort.fft import Transforms,FFT_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class FFTTests(unittest.TestCase):
    build_label='fft-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in FFT_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in FFT_GROUPS}
        cls.api=Transforms(cls.groups)

    def test_all_69_generated_methods(self):
        seen=set()
        for group,raw in self.groups.items():
            if group=='fft_plans':continue
            for method in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(group=group,method=method):
                    z=group.endswith('complex');nd=group.startswith('fft_nd_') or method.endswith('_nd')
                    a=np.arange(1,13 if nd else 9,dtype=float)
                    if z:a=a+.1j*a[::-1]
                    shape=[3,4] if nd else [8];outshape=list(shape)
                    if method.startswith(('rfft','ihfft')):outshape[-1]=outshape[-1]//2+1
                    elif method.startswith(('irfft','hfft')):outshape[-1]=2*(outshape[-1]-1)
                    if 'shift' in method:outshape=shape
                    options=dict(x=a,a=a,x_shape=np.asarray(shape,dtype=np.int32),
                        y_shape=np.array(outshape,dtype=np.int32),a_shape=np.asarray(shape,dtype=np.int32),
                        b_shape=np.array(shape,dtype=np.int32),n_output=math.prod(outshape),
                        n=8,target=16,dln=.2,mu=.5)
                    parameters=inspect.signature(getattr(raw,method)).parameters
                    # Leave native optional full lengths absent; an explicit n is only for frequencies.
                    if 'vectors' in group:options.pop('n')
                    result=getattr(raw,method)(**{k:v for k,v in options.items() if k in parameters})
                    self.assertEqual(result.status,0);seen.add((group,method))
                    for value in result.outputs.values():self.assertTrue(np.all(np.isfinite(value)))
        raw=self.groups['fft_plans'];handle=raw.plan_create(8).outputs['handle']
        try:
            self.assertEqual(raw.plan_length(handle).outputs['n'],8)
            self.assertEqual(raw.plan_initialize(handle,8).status,0)
            self.assertEqual(raw.plan_execute(handle,np.ones(8),False).status,0)
            self.assertEqual(raw.plan_clear(handle).status,0)
            self.assertEqual(raw.plan_destroy(handle).status,0)
        finally:handle.close()
        seen.update(('fft_plans',n) for n in vars(type(raw)) if not n.startswith('_'))
        self.assertEqual(len(seen),69)

    def test_fourier_vectors_and_lengths(self):
        rng=np.random.default_rng(91)
        for n in (1,2,3,4,7,8,17,25,28,35):
            for z in (False,True):
                a=rng.normal(size=n)
                if z:a=a+.2j*rng.normal(size=n)
                methods=('fft','ifft','irfft','hfft')+(() if z else ('rfft','ihfft'))
                for method in methods:
                    for norm in (None,'backward','forward','ortho'):
                        for length in (None,n+1):
                            if method in ('irfft','hfft') and n==1 and length is None:continue
                            actual=getattr(self.api,method)(a,n=length,norm=norm)
                            expected=getattr(reference,method)(a,n=length,norm=norm)
                            np.testing.assert_allclose(actual,expected,rtol=3e-11,atol=3e-11)

    def test_real_to_real_all_types_and_orthogonalization(self):
        rng=np.random.default_rng(23)
        for n in (2,3,7,16,17):
            for z in (False,True):
                a=rng.normal(size=n)
                if z:a=a+.3j*rng.normal(size=n)
                for method in ('dct','idct','dst','idst'):
                    for kind in (1,2,3,4):
                        for norm in (None,'forward','ortho'):
                            for orthogonalize in (None,False,True):
                                actual=getattr(self.api,method)(a,type=kind,norm=norm,orthogonalize=orthogonalize)
                                expected=getattr(reference,method)(a.real,type=kind,norm=norm,orthogonalize=orthogonalize)
                                if z:expected=expected+1j*getattr(reference,method)(a.imag,type=kind,norm=norm,orthogonalize=orthogonalize)
                                np.testing.assert_allclose(actual,expected,rtol=6e-11,atol=6e-11)

    def test_nd_ranks_one_through_fifteen(self):
        for rank in range(1,16):
            shape=(3,)+(1,)*(rank-1)
            for z in (False,True):
                a=np.arange(3,dtype=float).reshape(shape)+.2
                if z:a=a+.1j
                methods=('fftn','ifftn','dctn','idctn','dstn','idstn')+(() if z else ('rfftn','ihfftn'))
                for method in methods:
                    actual=getattr(self.api,method)(a,axes=(0,),norm='ortho')
                    expected=getattr(reference,method)(a,axes=(0,),norm='ortho')
                    np.testing.assert_allclose(actual,expected,rtol=3e-11,atol=3e-11)
                for method in ('irfftn','hfftn'):
                    np.testing.assert_allclose(getattr(self.api,method)(a,axes=(0,)),
                                               getattr(reference,method)(a,axes=(0,)),rtol=3e-11,atol=3e-11)
                for method in ('fftshift','ifftshift'):
                    np.testing.assert_array_equal(getattr(self.api,method)(a,axes=(0,)),getattr(reference,method)(a,axes=(0,)))

    def test_padding_axis_order_two_axis_and_views(self):
        rng=np.random.default_rng(5)
        for z in (False,True):
            base=rng.normal(size=(3,4,5))
            if z:base=base+.2j*rng.normal(size=base.shape)
            for a in (base,base.transpose(2,1,0),base[::-1,::2,::-1]):
                for method in ('fftn','ifftn','dctn','idctn','dstn','idstn'):
                    for axes,s in ((None,None),((2,0),(4,6)),((0,),None),((),())):
                        np.testing.assert_allclose(getattr(self.api,method)(a,s=s,axes=axes),
                            getattr(reference,method)(a,s=s,axes=axes),rtol=4e-11,atol=4e-11)
                for method in ('fft2','ifft2','irfft2','hfft2')+(() if z else ('rfft2','ihfft2')):
                    for axes in ((-2,-1),(2,0)):
                        np.testing.assert_allclose(getattr(self.api,method)(a,s=(4,6),axes=axes),
                            getattr(reference,method)(a,s=(4,6),axes=axes),rtol=4e-11,atol=4e-11)
                for method in ('fft','ifft','dct','idct','dst','idst'):
                    np.testing.assert_allclose(getattr(self.api,method)(a,n=6,axis=0,norm='ortho'),
                        getattr(reference,method)(a,n=6,axis=0,norm='ortho'),rtol=4e-11,atol=4e-11)
        a=np.arange(8,dtype='>f8');a.flags.writeable=False
        np.testing.assert_allclose(self.api.fft(a),reference.fft(a),atol=2e-12)

    def test_hankel_transforms_and_offsets(self):
        rng=np.random.default_rng(19)
        for n in (7,8,17,24):
            for bias in (0.,.3,-.2):
                dln=.2;mu=.5;offset=self.api.fhtoffset(dln,mu,bias=bias)
                self.assertAlmostEqual(offset,reference.fhtoffset(dln,mu,bias=bias),places=11)
                a=rng.normal(size=n)
                actual=self.api.fht(a,dln,mu,offset,bias)
                np.testing.assert_allclose(actual,reference.fht(a,dln,mu,offset,bias),rtol=3e-10,atol=3e-10)
                np.testing.assert_allclose(self.api.ifht(actual,dln,mu,offset,bias),a,rtol=4e-10,atol=4e-10)
        for rank in range(2,16):
            a=np.arange(4,dtype=float).reshape((4,)+(1,)*(rank-1))+.1
            actual=self.api.fht(a,.2,.5,axis=0)
            expected=np.moveaxis(reference.fht(np.moveaxis(a,0,-1),.2,.5),-1,0)
            np.testing.assert_allclose(actual,expected,rtol=3e-10,atol=3e-10)

    def test_frequencies_fast_lengths_and_shifts(self):
        for n in (1,2,3,8,17,31):
            for spacing in (None,.3,-.3):
                d=1. if spacing is None else spacing
                np.testing.assert_allclose(self.api.fftfreq(n,spacing),reference.fftfreq(n,d),atol=2e-15)
                np.testing.assert_allclose(self.api.rfftfreq(n,spacing),reference.rfftfreq(n,d),atol=2e-15)
            for real in (None,False,True):
                up=self.api.next_fast_len(n,real);down=self.api.prev_fast_len(n,real)
                self.assertGreaterEqual(up,n);self.assertLessEqual(down,n)
                for value in (up,down):
                    for p in (2,3,5,7):
                        while value%p==0:value//=p
                    self.assertEqual(value,1)
        a=np.array([[np.nan,np.inf,-np.inf],[1.,2.,3.]])
        for axes in (None,(),0,(0,1)):
            for method in ('fftshift','ifftshift'):
                np.testing.assert_array_equal(getattr(self.api,method)(a,axes),getattr(reference,method)(a,axes))

    def test_plan_ownership_reinitialization_and_threads(self):
        rng=np.random.default_rng(9)
        for n in (1,7,16,17,25,28):
            a=rng.normal(size=n)+.2j*rng.normal(size=n);saved=a.copy()
            with self.api.plan() as plan:
                self.assertEqual(plan.length,0);plan.initialize(n);self.assertEqual(plan.length,n)
                np.testing.assert_allclose(plan.execute(a),reference.fft(a),rtol=3e-11,atol=3e-11)
                np.testing.assert_allclose(plan.inverse(plan.execute(a)),a,rtol=3e-11,atol=3e-11)
                np.testing.assert_array_equal(a,saved)
                with self.assertRaises(ValueError):plan.initialize(0)
                self.assertEqual(plan.length,n)
                plan.clear();self.assertEqual(plan.length,0)
                with self.assertRaises(ValueError):plan.execute(a)
                plan.initialize(n)
            self.assertTrue(plan.closed);plan.close()
            with self.assertRaises(ValueError):plan.execute(a)
        def work(k):
            a=np.arange(17)+k
            with self.api.plan(17) as plan:return plan.execute(a),self.api.fft(a),self.api.fht(a,.2,.5)
        serial=[work(k) for k in range(12)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual,expected in zip(pool.map(work,range(12)),serial):
                for a,b in zip(actual,expected):np.testing.assert_array_equal(a,b)
        with self.api.plan(17) as plan:
            with ThreadPoolExecutor(max_workers=4) as pool:
                for k,result in enumerate(pool.map(lambda k:plan.execute(np.arange(17)+k),range(12))):
                    np.testing.assert_allclose(result,reference.fft(np.arange(17)+k),atol=3e-11)

    def test_empty_and_invalid_contracts(self):
        for shape in ((0,4),(2,0,4)):
            a=np.empty(shape)
            self.assertEqual(self.api.fftn(a,axes=(-1,)).shape,shape)
            self.assertEqual(self.api.fht(a,.2,.5).shape,shape)
            self.assertEqual(self.api.fftshift(a).shape,shape)
        np.testing.assert_array_equal(self.api.fft([],n=4),np.zeros(4))
        for name in ('fft','ifft','rfft','irfft','hfft','ihfft','dct','dst'):
            for a in ([],[np.nan,1.],[np.inf,1.]):
                with self.assertRaises(ValueError):getattr(self.api,name)(a)
        for name in ('fft','dct'):
            for n in (0,-1):
                with self.assertRaises(ValueError):getattr(self.api,name)([1.,2.],n=n)
        for a in (1.,np.zeros((1,)*16)):
            with self.assertRaises(ValueError):self.api.fftn(a)
        for s,axes in (((2,), (0,0)),((2,2),(0,)),((0,),None)):
            with self.assertRaises(ValueError):self.api.fftn(np.ones((2,3)),s=s,axes=axes)
        for kind in (0,5):
            with self.assertRaises(ValueError):self.api.dct([1.,2.],type=kind)
        with self.assertRaises(ValueError):self.api.dct([1.],type=1)
        with self.assertRaises(TypeError):self.api.rfft([1+1j])
        with self.assertRaises(TypeError):self.api.fht([1+1j],.2,.5)
        for orth in (0,1,'true'):
            with self.assertRaises(TypeError):self.api.dct([1.,2.],orthogonalize=orth)
        raw=self.groups['fft_nd_real']
        result=raw.fftn_real([2,2],[2,2],[1.,2.],n_output=4)
        self.assertEqual(result.status,9)
        result=raw.fftn_real([-1],[1],[1.],n_output=1)
        self.assertEqual(result.status,9)

    def test_strict_c_and_cpp_all_symbols_and_plan_lifetimes(self):
        lines=['#include <math.h>','#include <stdio.h>','#include <stddef.h>']
        lines+=['#include "scifort_generated_'+g+'.h"' for g in FFT_GROUPS]
        lines+=['int main(void){',' int status=0,integer_value=0;',
            ' int input_shape[2]={3,4},output_shape[2]={3,4},lengths[2]={3,4},axes[2]={1,2};',
            ' double input[64],output[128],scalar_value=0;',
            ' for(int i=0;i<64;i++){input[i]=1+.1*i;}',
            ' for(int i=0;i<128;i++){output[i]=-71;}']
        count=0
        for group in FFT_GROUPS:
            if group=='fft_plans':continue
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            for symbol,parameters in re.findall(r'void (\w+)\(([^;]+)\);',header):
                count+=1;method=symbol.removeprefix('scifort_'+group+'_')
                names=re.findall(r'\barg_(\w+)\b',parameters)
                nd=group.startswith('fft_nd_') or method.endswith('_nd')
                shape=[3,4] if nd else [8];outshape=list(shape)
                if method.startswith(('rfft','ihfft')):outshape[-1]=outshape[-1]//2+1
                elif method.startswith(('irfft','hfft')):outshape[-1]=2*(outshape[-1]-1)
                if 'shift' in method:outshape=shape
                lines += [f' output_shape[0]={outshape[0] if nd else 3};output_shape[1]={outshape[-1] if nd else 4};']
                values=dict(tensor_rank='2',n_input=str(math.prod(shape)),n_output=str(math.prod(outshape)),
                    n_s='0',n_axes='0',x_shape='input_shape',y_shape='output_shape',
                    a_shape='input_shape',b_shape='output_shape',x='input',a='input',y='output',b='output',
                    s='lengths',axes='axes',type='2',norm='0',orthogonalize='0',real='0',
                    n='0' if 'vectors' in group else '8',d='1',dln='.2',mu='.5',bias='0',offset='0',initial='0',axis='2',
                    target='16',value='&integer_value' if re.search(r'int\s*\*\s*arg_value',parameters) else '&scalar_value',
                    status='&status')
                values.update({n:'0' for n in names if n.startswith('has_')})
                lines+=[' '+symbol+'('+','.join(values[n] for n in names)+');',
                    ' if(status){fprintf(stderr,"'+symbol+' status %d\\n",status);return '+str(count)+';}']
        self.assertEqual(count,63)
        lines+=[' void*handle=NULL;int n=0;double x[16],back[16];',
            ' for(int i=0;i<8;i++){x[2*i]=i+1;x[2*i+1]=0;}',
            ' scifort_fft_plan_create(0,0,&handle,&status);if(status || !handle)return 70;',
            ' scifort_fft_plan_length(handle,&n,&status);if(status || n!=0)return 71;',
            ' scifort_fft_plan_initialize(handle,8,&status);if(status)return 72;',
            ' scifort_fft_plan_execute(8,handle,x,0,output,&status);if(status || fabs(output[0]-36)>1e-12)return 73;',
            ' scifort_fft_plan_execute(8,handle,output,1,back,&status);if(status)return 74;',
            ' for(int i=0;i<16;i++){if(fabs(back[i]-x[i])>1e-11)return 75;}',
            ' scifort_fft_plan_initialize(handle,0,&status);if(status==0)return 76;',
            ' scifort_fft_plan_length(handle,&n,&status);if(status || n!=8)return 77;',
            ' scifort_fft_plan_clear(handle,&status);if(status)return 78;',
            ' scifort_fft_plan_length(handle,&n,&status);if(status || n!=0)return 79;',
            ' scifort_fft_plan_destroy(&handle,&status);if(status || handle)return 80;',
            ' scifort_fft_plan_destroy(&handle,&status);if(status || handle)return 81;',
            ' scifort_fft_plan_length(NULL,&n,&status);if(status!=9)return 82;',
            ' return 0;','}']
        client=self.folder/'fft-client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if shutil.which(compiler):
                executable=self.folder/(compiler+'-fft.exe')
                fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',client,self.path,'-o',executable])
                fixture.run([executable],env=self.environment)

    def test_dependent_native_regressions(self):
        for name in ('fft','fft_nd','fft_helpers','fftlog','signal_fft_plans','signal_fft_bluestein',
                     'signal_fft_mixed_radix','signal_fft_butterflies','signal_spectral'):
            with self.subTest(program=name):
                executable=self.folder/(name+'.exe')
                source=ROOT/'test'/('test_'+name+'.f90')
                if name in ('signal_fft_plans','signal_spectral'):
                    # The public facade imports unrelated signal modules. Only
                    # USE association changes; all numerical assertions stay.
                    text=source.read_text().replace('use scifort_signal,','use scifort_signal_spectral,')
                    text=text.replace('use scifort_signal\n','use scifort_signal_spectral\n    use scifort_kinds, only: dp\n')
                    source=self.folder/('provider_'+name+'.f90');source.write_text(text,encoding='ascii')
                run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                    source,*self.objects,'-o',executable],
                    cwd=self.folder,staging=self.folder)
                fixture.run([executable],env=self.environment)

    def test_all_63_stateless_methods_against_direct_native(self):
        executable=self.folder/'fft-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'bindings/cabi_config/tests/fixtures/fft_reference.f90',*self.objects,'-o',executable],
            cwd=self.folder,staging=self.folder)
        records={}
        for line in fixture.run([executable],env=self.environment).splitlines():
            name,category,values=line.split(maxsplit=2);values=np.fromstring(values,sep=' ')
            if category=='complex':values=values[::2]+1j*values[1::2]
            records[name]=values
        self.assertEqual(len(records),63)
        for group,raw in self.groups.items():
            if group=='fft_plans':continue
            for method in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(group=group,method=method):
                    nd=group.startswith('fft_nd_') or method.endswith('_nd')
                    a=np.arange(1,13 if nd else 9,dtype=float)
                    if group.endswith('complex'):a=a+.1j*a[::-1]
                    shape=[3,4] if nd else [8];outshape=list(shape)
                    if method.startswith(('rfft','ihfft')):outshape[-1]=outshape[-1]//2+1
                    elif method.startswith(('irfft','hfft')):outshape[-1]=2*(outshape[-1]-1)
                    if 'shift' in method:outshape=shape
                    options=dict(x=a,a=a,x_shape=np.asarray(shape,dtype=np.int32),
                        y_shape=np.array(outshape,dtype=np.int32),a_shape=np.asarray(shape,dtype=np.int32),
                        b_shape=np.array(shape,dtype=np.int32),n_output=math.prod(outshape),n=8,target=16,dln=.2,mu=.5)
                    if 'vectors' in group:options.pop('n')
                    parameters=inspect.signature(getattr(raw,method)).parameters
                    result=getattr(raw,method)(**{k:v for k,v in options.items() if k in parameters})
                    self.assertEqual(result.status,0)
                    self.assertEqual(len(result.outputs),1)
                    actual=next(iter(result.outputs.values()))
                    np.testing.assert_array_equal(np.asarray(actual).reshape(-1),records[method])


if __name__=='__main__':unittest.main()
