# SPDX-License-Identifier: MIT
"""Relative extrema and FIR design through generated production adapters."""
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from build_library import ROOT
from scifort import _generated
from scifort.signal import Signal
from scifort._extrema_design import EXTREMA_DESIGN_GROUPS
import test_quadrature_c_api as fixture


class ExtremaDesignTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in EXTREMA_DESIGN_GROUPS)
    build_label='extrema-design-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in EXTREMA_DESIGN_GROUPS}
        cls.api=Signal(cls.groups)

    def test_extrema_indices_shapes_and_all_native_methods(self):
        raw=self.groups['signal_relative_extrema']
        x=np.array([0.,2.,1.,3.,-1.,1.,0.])
        for mode in ('clip','wrap'):
            for order in (1,2,10):
                for name,comparator in (('argrelmax',np.greater),('argrelmin',np.less),('argrelextrema',np.greater_equal)):
                    opts=dict(order=order,mode=mode)
                    if name=='argrelextrema':opts['comparator']=comparator
                    reference=signal.argrelextrema(x,comparator,order=order,mode=mode)
                    actual=getattr(self.api,name)(x,**opts)
                    np.testing.assert_array_equal(actual[0],reference[0])
                    expected=np.zeros(x.shape,bool);expected[reference]=True
                    np.testing.assert_array_equal(getattr(self.api,name+'_mask')(x,**opts),expected)
                    native=getattr(raw,name)(x,**opts,n_value1=x.size)
                    self.assertEqual(native.status,0)
                    used=native.outputs['value_used1']
                    np.testing.assert_array_equal(native.outputs['value'][:used]-1,reference[0])
        self.assertEqual(raw.argrelmax(x,n_value1=0).status,9)
        for value in ([],[np.nan,1.,np.inf],[2.,2.,2.]):
            for name in ('argrelmax','argrelmin'):
                np.testing.assert_array_equal(getattr(self.api,name)(value)[0],getattr(signal,name)(np.asarray(value))[0])

    def test_all_mask_ranks_axes_layouts_and_empty_extents(self):
        for rank in range(1,16):
            shape=[1]*rank;shape[-1]=7
            if rank>1:shape[0]=2
            x=np.arange(np.prod(shape),dtype=float).reshape(shape)%5
            for xx in (x,x[...,::-1],x.astype('>f8')):
                for axis in {0,rank-1,-1}:
                    for name,cmp in (('argrelmax',np.greater),('argrelmin',np.less),('argrelextrema',np.greater_equal)):
                        opts=dict(axis=axis,order=2,mode='wrap')
                        ref=signal.argrelextrema(xx,cmp,**opts)
                        expected=np.zeros(shape,bool);expected[ref]=True
                        if name=='argrelextrema':opts['comparator']=cmp
                        np.testing.assert_array_equal(getattr(self.api,name+'_mask')(xx,**opts),expected)
                        actual=getattr(self.api,name)(xx,**opts)
                        for a,b in zip(actual,ref):np.testing.assert_array_equal(a,b)
            empty=np.empty((0,)+tuple(shape[1:]))
            np.testing.assert_array_equal(self.api.argrelmax_mask(empty),np.zeros(empty.shape,bool))

    def test_firwin2d_separable_and_radial_options(self):
        for cutoff in (.2,[.2],[.2,.5]):
            actual=self.api.firwin_2d([7,9],'hamming',cutoff,window2='hann',
                fs=2.,pass_zero='lowpass' if np.size(cutoff)==1 else 'bandpass',
                fc2=[.1,.4],pass_zero2='bandpass',scale2=False)
            row=signal.firwin(7,cutoff,window='hamming',fs=2.,pass_zero=True if np.size(cutoff)==1 else False)
            col=signal.firwin(9,[.1,.4],window='hann',fs=2.,pass_zero=False,scale=False)
            np.testing.assert_allclose(actual,np.outer(row,col),rtol=2e-12,atol=3e-14)
        for cutoff in (.2,[.2]):
            actual=self.api.firwin_2d([7,9],('kaiser',3.),cutoff,window2=('kaiser',4.))
            row=signal.firwin(7,cutoff,window=('kaiser',3.),fs=2.)
            col=signal.firwin(9,cutoff,window=('kaiser',4.),fs=2.)
            np.testing.assert_allclose(actual,np.outer(row,col),rtol=2e-12,atol=3e-14)
            radial=self.api.firwin_2d([7,9],'hann',cutoff,circular=True,
                ellipse_axes=[1.2,.8],ellipse_angle=.2)
            self.assertEqual(radial.shape,(9,7));self.assertTrue(np.all(np.isfinite(radial)))
        a=self.api.firwin_2d([7,9],'hann',.2,circular=True)
        b=self.api.firwin_2d([7,9],'hann',[.2],circular=True)
        np.testing.assert_array_equal(a,b)

    def test_remez_references_diagnostics_and_nonconvergence(self):
        raw=self.groups['signal_remez']
        for n,kind,bands,desired in ((17,'bandpass',[0.,.3,.4,1.],[1.,0.]),
            (20,'bandpass',[0.,.3,.4,1.],[1.,0.]),(11,'hilbert',[.1,.9],[1.]),
            (12,'differentiator',[.1,.9],[1.])):
            taps,iterations,ripple=self.api.remez(n,bands,desired,fs=2.,type=kind,return_info=True)
            ref=signal.remez(n,bands,desired,fs=2.,type=kind)
            # The native independent exchange uses a different minimax grid;
            # retain its existing ordinary-design coefficient contract.
            np.testing.assert_allclose(taps,ref,rtol=0,atol=3e-4)
            self.assertGreater(iterations,0);self.assertGreater(ripple,0.)
            np.testing.assert_allclose(taps,taps[::-1]*(1 if kind=='bandpass' else -1),atol=2e-14)
            r=raw.remez(numtaps=n,bands=bands,desired=desired,fs=2.,filter_type=kind,n_value1=n)
            self.assertEqual(r.status,0);np.testing.assert_array_equal(r.outputs['value'],taps)
        r=raw.remez(numtaps=31,bands=[0.,.3,.4,1.],desired=[1.,0.],fs=2.,maxiter=1,n_value1=31)
        self.assertEqual(r.status,2)
        self.assertEqual(raw.remez(numtaps=17,bands=[0.,.3,.4,1.],desired=[1.,0.],fs=2.,n_value1=1).status,9)

    def test_errors_callback_identity_reentry_and_concurrency(self):
        for action in (lambda:self.api.argrelmax([1.],order=0),lambda:self.api.argrelmax([1.],axis=2),
            lambda:self.api.argrelmax([1.],mode='invalid'),lambda:self.api.argrelextrema([1.],None),
            lambda:self.api.argrelextrema([1.,2.],lambda a,b:1),
            lambda:self.api.firwin_2d([0,3],'hann',.2),
            lambda:self.api.firwin_2d([100000,100000],'hann',.2),
            lambda:self.api.firwin_2d([3,5],'hann',.2,circular=True,fc2=[.3]),
            lambda:self.api.firwin_2d([3,5],'hann',.2,circular=True,fc2=[.3],ellipse_axes=[1.,2.]),
            lambda:self.api.firwin_2d([3,5],'hann',.2,ellipse_axes=[1.,2.]),
            lambda:self.api.remez(17,[0.,.4],[1.,0.]),
            lambda:self.api.remez(31,[0.,.3,.4,1.],[1.,0.],fs=2.,maxiter=1)):
            with self.assertRaises((ValueError,TypeError)):action()
        marker=RuntimeError('identity')
        def fail(a,b):raise marker
        with self.assertRaises(RuntimeError) as caught:self.api.argrelextrema([1.,2.],fail)
        self.assertIs(caught.exception,marker)
        raw=self.groups['signal_relative_extrema'];out=np.full(3,7,np.intc)
        with self.assertRaises(RuntimeError):
            raw.argrelextrema_mask_into(x_shape=[3],mask_shape=[3],x=[0.,1.,0.],
                comparator=fail,n_mask=3,out={'mask':out})
        np.testing.assert_array_equal(out,7)
        def nested(a,b):
            self.assertEqual(self.api.argrelmax([0.,1.,0.])[0][0],1)
            return a>b
        np.testing.assert_array_equal(self.api.argrelextrema([0.,1.,0.],nested)[0],[1])
        def work(k):return self.api.argrelextrema_mask(np.arange(7.)%3,np.greater,order=1+k%2)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for k,result in enumerate(pool.map(work,range(12))):
                np.testing.assert_array_equal(result,self.api.argrelmax_mask(np.arange(7.)%3,order=1+k%2))

    def test_native_regressions(self):
        # Combined native regressions also cover the unchanged peak helper,
        # which is outside this batch's C-ABI dependency closure.
        peak_object=self.folder/'peak_excursion.o'
        fixture.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,'-c',
            ROOT/'src/signal_peak_excursion.f90','-o',peak_object],cwd=self.folder)
        names=('test_signal_relative_extrema_excursion','test_signal_extrema_nd','test_signal_extrema_public',
               'test_signal_fir2d_anisotropic','test_signal_fir2d_anisotropic_public','test_signal_remez')
        imports=['    use scifort_signal_relative_extrema','    use scifort_signal_peak_excursion',
            '    use scifort_signal_fir2d','    use scifort_signal_design','    use scifort_signal_remez']
        for name in names:
            text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii');lines=[];skip=False
            for line in text.splitlines():
                if skip:skip=line.rstrip().endswith('&');continue
                if re.match(r'\s*use scifort_signal\s*,',line,re.I):
                    skip=line.rstrip().endswith('&');lines+=imports
                    if 'use scifort_kinds' not in text:lines+=['    use scifort_kinds, only: dp']
                else:lines.append(line)
            source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n',encoding='ascii')
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,peak_object,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        header='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in EXTREMA_DESIGN_GROUPS)
        symbol='scifort_signal_relative_extrema_argrelextrema'
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1])
        values=dict(n_x1='3',n_value1='3',x='x',comparator='compare',comparator_context='0',
            has_order='0',order='0',has_mode='0',mode='0',status='&status',value_used1='&used',value='indices')
        call=symbol+'('+','.join(values[n] for n in params)+');'
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in EXTREMA_DESIGN_GROUPS)
        text+='''
static double compare(double a,double b,void*p){(void)p;return a>b?1:0;}
int main(void){int status=0,used=0,indices[3]={0};double x[3]={0,1,0};
'''+call+'''
return status || used!=1 || indices[0]!=2;}
'''
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_extrema.c');source.write_text(text,encoding='ascii')
            exe=self.folder/(compiler+'_extrema.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
