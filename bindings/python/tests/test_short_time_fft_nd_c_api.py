# SPDX-License-Identifier: MIT
"""All multidimensional ShortTimeFFT overloads and public plan properties."""
import json
import re
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from scifort import _generated
from scifort.signal import Signal
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

class ShortTimeNDTests(unittest.TestCase):
    build_label='signal-short-time-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/signal_short_time_fft_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw=_generated.Signal_short_time_fft(cls.library)
        cls.api=Signal({'signal_short_time_fft':cls.raw})

    def test_all_144_new_raw_methods(self):
        raw=self.raw;count=set()
        recipe=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_short_time_fft.json').read_text())
        def call(method,**kwargs):
            entry=next((e for e in recipe['entries'] if e['name']==method),None)
            fields=dict(entry.get('output_record',{}).get('fields',{})) if entry else {}
            if entry:fields.update({n:dict(argument=n,**p) for n,p in entry.get('output_capacity',{}).items()})
            dims={d:0 for p in fields.values() if p['sizes'] for d in entry['shapes'][p['argument']]}
            r=getattr(raw,method)(**kwargs,**dims);count.add(method)
            if r.status==9 and fields:
                sizes={d:int(r.outputs[s]) for p in fields.values() if p['sizes'] for d,s in zip(entry['shapes'][p['argument']],p['sizes'])}
                assert any(sizes.values()),(method,r)
                r=getattr(raw,method)(**kwargs,**sizes)
            assert r.status==0,(method,r.status)
            out=dict(r.outputs)
            for p in fields.values():
                if p['sizes']:out[p['argument']]=out[p['argument']][tuple(slice(int(out[s])) for s in p['sizes'])].copy()
            return out

        def reference(ref,x,axis,kind,detrend=None):
            moved=np.moveaxis(x,axis,-1)
            pieces=[]
            for index in np.ndindex(moved.shape[:-1]):
                v=moved[index]
                piece=ref.stft_detrend(v,detrend) if kind.startswith('stft_detrend') else ref.spectrogram(v) if kind=='spectrogram' else ref.stft(v)
                pieces.append(piece)
            shape=moved.shape[:-1]+pieces[0].shape
            return np.moveaxis(np.stack(pieces).reshape(shape),-2,axis)
        win=signal.get_window('hann',4)
        for complex_input in (False,True):
            h=raw.create().outputs['handle'];mode='twosided' if complex_input else 'onesided';ref=signal.ShortTimeFFT(win,2,2.,fft_mode=mode)
            assert raw.initialize_real(h,win,2,2.,fft_mode=mode).status==0
            try:
                for rank in range(2,15):
                    for axis in (rank-1,0):
                        shape=[1]*rank;shape[axis]=8;shape[(axis+1)%rank]=2
                        data=np.sin(np.arange(np.prod(shape)).reshape(shape)*.3)
                        if complex_input:data=data+1j*np.cos(data)
                        suffix='complex' if complex_input else 'real'
                        for kind in ('stft','stft_detrend','spectrogram'):
                            name=kind+'_nd'+str(rank)+'_'+suffix
                            opts=dict(plan=h,x=data,axis=axis+1)
                            if kind=='stft_detrend':opts['detrend']='constant'
                            out=call(name,**opts);field='power' if kind=='spectrogram' else 'values'
                            wanted=reference(ref,data,axis,kind,'constant')
                            np.testing.assert_allclose(out[field],wanted,rtol=4e-11,atol=3e-12,err_msg=name)
                            if kind=='stft':z=out['values']
                        if rank<=3:
                            name='stft_detrend_callable_nd'+str(rank)+'_'+suffix
                            out=call(name,plan=h,x=data,axis=axis+1,detrend=lambda x:x-np.mean(x))
                            np.testing.assert_allclose(out['values'],reference(ref,data,axis,'stft_detrend','constant'),rtol=4e-11,atol=3e-12)
                        name='cross_spectrogram_nd'+str(rank)+'_'+suffix
                        other=data*.5
                        out=call(name,plan=h,x=data,y=other,axis=axis+1)
                        np.testing.assert_allclose(out['values'],reference(ref,data,axis,'stft')*np.conj(reference(ref,other,axis,'stft')),rtol=4e-11,atol=3e-12)
                        name='istft_nd'+str(rank+1)+'_'+suffix
                        out=call(name,plan=h,s=z,k0=0,k1=8,f_axis=axis+1,t_axis=rank+1)
                        np.testing.assert_allclose(out['x'],data,rtol=4e-11,atol=3e-12)
                        # Change both coefficient-axis positions. Native output drops time and
                        # replaces frequency with samples while preserving the other axis order.
                        permuted=np.moveaxis(z,(axis,rank),(-1,0))
                        out=call(name,plan=h,s=permuted,k0=0,k1=8,f_axis=rank+1,t_axis=1)
                        np.testing.assert_allclose(out['x'],np.moveaxis(data,axis,-1),rtol=4e-11,atol=3e-12)
                for prop in recipe['properties']:
                    kwargs=dict(plan=h)
                    if prop['shape']:kwargs.update({prop['shape'][0]:4})
                    r=getattr(raw,prop['name'])(**kwargs);assert r.status==0
                    count.add(prop['name'])
                    if prop['component']=='win':np.testing.assert_allclose(r.outputs['value'],ref.win,atol=3e-13)
                    if prop['component']=='dual_win':np.testing.assert_allclose(r.outputs['value'],ref.dual_win,atol=3e-13)
            finally:h.close()
        expected={e['name'] for e in recipe['entries'] if re.search(r'_nd\d',e['name'])}|{e['name'] for e in recipe['properties']}
        self.assertEqual(len(expected),144)
        assert count==expected,(len(count),len(expected),expected-count)

    @staticmethod
    def reference(ref,data,axis,kind='stft',detrend=None):
        moved=np.moveaxis(data,axis,-1);pieces=[]
        for index in np.ndindex(moved.shape[:-1]):
            x=moved[index]
            value=(ref.stft_detrend(x,detrend) if kind=='stft_detrend' else
                   ref.spectrogram(x) if kind=='spectrogram' else ref.stft(x))
            pieces.append(value)
        return np.moveaxis(np.stack(pieces).reshape(moved.shape[:-1]+pieces[0].shape),-2,axis)

    def test_facade_all_ranks_and_layouts(self):
        w=signal.get_window('hann',4)
        for complex_input in (False,True):
            mode='twosided' if complex_input else 'onesided';ref=signal.ShortTimeFFT(w,2,2.,fft_mode=mode)
            with self.api.short_time_fft(w,2,2.,fft_mode=mode) as plan:
                for rank in range(2,15):
                    for axis in (0,rank-1):
                        shape=[1]*rank;shape[axis]=8;shape[(axis+1)%rank]=2
                        data=np.sin(np.arange(np.prod(shape)).reshape(shape)*.3)
                        if complex_input:data=data+1j*np.cos(data)
                        data=np.flip(data,axis=axis)
                        z=plan.stft(data,axis=axis)
                        np.testing.assert_allclose(z,self.reference(ref,data,axis),rtol=4e-11,atol=3e-12)
                        np.testing.assert_allclose(plan.istft(z,k1=8,f_axis=axis),data,rtol=4e-11,atol=3e-12)
                        np.testing.assert_allclose(plan.spectrogram(data,axis=axis),self.reference(ref,data,axis,'spectrogram'),rtol=4e-11,atol=3e-12)
                        np.testing.assert_allclose(plan.stft_detrend(data,'constant',axis=axis),self.reference(ref,data,axis,'stft_detrend','constant'),rtol=4e-11,atol=3e-12)
                        other=data.real.copy()
                        cross=plan.spectrogram(data,other,axis=axis)
                        wanted=self.reference(ref,data,axis)*np.conj(self.reference(ref,other,axis))
                        np.testing.assert_allclose(cross,wanted,rtol=4e-11,atol=3e-12)
                data=np.arange(16.,dtype='>f8').reshape(2,8)
                np.testing.assert_allclose(plan.stft(data),self.reference(ref,data,1),rtol=4e-11,atol=3e-12)

    def test_inverse_axis_permutations(self):
        x=np.sin(np.arange(48.).reshape(2,3,8)*.13)
        with self.api.short_time_fft_from_window('hann',4,2,2.) as plan:
            z=plan.stft(x)
            for f in range(4):
                for t in range(4):
                    if f==t:continue
                    coefficients=np.moveaxis(z,(2,3),(f,t))
                    got=plan.istft(coefficients,k1=8,f_axis=f,t_axis=t)
                    np.testing.assert_allclose(got,np.moveaxis(x,2,f-(t<f)),rtol=4e-11,atol=3e-12)
            single=x[0,0];z=plan.stft(single)
            np.testing.assert_allclose(plan.istft(z.T,k1=8,f_axis=1,t_axis=0),single,rtol=4e-11,atol=3e-12)

    def test_properties_are_native_independent_values(self):
        w=signal.get_window('hann',8)
        for mode,scale in (('onesided',None),('onesided2X','magnitude'),('centered','psd')):
            with self.api.short_time_fft(w,4,17.,mfft=9,phase_shift=2,fft_mode=mode,scale_to=scale) as plan:
                ref=signal.ShortTimeFFT(w,4,17.,mfft=9,phase_shift=2,fft_mode=mode,scale_to=scale)
                np.testing.assert_allclose(plan.win,ref.win,rtol=4e-12,atol=3e-13)
                np.testing.assert_allclose(plan.dual_win,ref.dual_win,rtol=4e-12,atol=3e-13)
                self.assertEqual((plan.hop,plan.fs,plan.mfft,plan.phase_shift),(4,17.,9,2))
                self.assertEqual((plan.fft_mode,plan.scaling,plan.status),(mode,scale,0))
                data=plan.win;data[:]=999
                np.testing.assert_allclose(plan.win,ref.win,rtol=4e-12,atol=3e-13)
                data=plan.dual_win;data[:]=999
                np.testing.assert_allclose(plan.dual_win,ref.dual_win,rtol=4e-12,atol=3e-13)
                self.assertEqual(self.raw.get_p_min(plan._handle).outputs['value'],plan.p_min)
        with self.api.short_time_fft_equal_dual(w,4,17.,scale_to='unitary') as plan:
            self.assertEqual(plan.scaling,'unitary')
        with self.assertRaises(ValueError):self.api.short_time_fft(np.zeros(4),2,2.)
        handle=self.raw.create().outputs['handle']
        try:
            self.assertFalse(self.raw.invertible(handle).outputs['value'])
            result=self.raw.get_dual_win(handle,dual_win_capacity1=4)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['dual_win_used1'],0)
        finally:handle.close()

    def test_nd_callbacks_once_reentry_close_and_threads(self):
        w=signal.get_window('hann',4)
        def work(rank):
            x=np.sin(np.arange(16.).reshape((2,)+(1,)*(rank-2)+(8,))*.3)
            with self.api.short_time_fft(w,2,2.) as plan:
                calls=[]
                def callback(values):
                    self.assertFalse(values.flags.writeable);calls.append(1)
                    self.assertEqual(plan.stft(x).shape[-1],plan.p_num(8))
                    return values-values.mean()
                got=plan.stft_detrend(x,callback)
                ref=signal.ShortTimeFFT(w,2,2.)
                np.testing.assert_allclose(got,self.reference(ref,x,rank-1,'stft_detrend','constant'),rtol=4e-11,atol=3e-12)
                self.assertEqual(len(calls),2*plan.p_num(8))
                def close(values):plan.close();return values
                np.testing.assert_allclose(plan.stft_detrend(x,close),self.reference(ref,x,rank-1),rtol=4e-11,atol=3e-12)
                self.assertTrue(plan.closed)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,(2,3,2,3)))

    def test_invalid_axes_ranks_and_shapes(self):
        with self.api.short_time_fft_from_window('hann',4,2,2.) as plan:
            with self.assertRaises(ValueError):plan.stft(np.ones((1,)*15))
            with self.assertRaises(ValueError):plan.stft(np.ones((2,8)),axis=2)
            with self.assertRaises(ValueError):plan.stft(np.ones((0,8)))
            with self.assertRaises(ValueError):plan.spectrogram(np.ones((2,8)),np.ones((3,8)))
            with self.assertRaises(ValueError):plan.stft_detrend(np.ones((1,1,1,8)),lambda x:x)
            with self.assertRaises(ValueError):plan.istft(np.ones((1,)*16))
            with self.assertRaises(ValueError):plan.istft(np.ones((3,5,2)),f_axis=1,t_axis=1)

    def test_existing_multidimensional_native_regressions(self):
        for name in ('test_signal_short_time_fft_nd','test_signal_short_time_fft_rank45','test_signal_short_time_fft_high_rank'):
            executable=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                ROOT/'test'/(name+'.f90'),*self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
            fixture.run([executable],env=self.environment)
