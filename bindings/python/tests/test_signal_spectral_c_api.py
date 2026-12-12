# SPDX-License-Identifier: MIT
"""Generated spectral records, optional arguments and synchronous callbacks."""
import inspect
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal as reference
from scifort import _generated
from scifort._spectral import Spectral,SPECTRAL_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class SpectralTests(unittest.TestCase):
    build_label='signal-spectral-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in SPECTRAL_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in SPECTRAL_GROUPS}
        cls.api=Spectral();cls.api._configure_spectral(cls.groups)
        t=np.arange(37,dtype=float)
        cls.x=np.sin(t*.7)+.02*t;cls.y=np.cos(t*.3)+.1*np.sin(t*.7)

    def assert_arrays(self,actual,expected):
        self.assertEqual(len(actual),len(expected))
        for a,b in zip(actual,expected):
            np.testing.assert_allclose(a,b,rtol=3e-11,atol=2e-12)

    def test_all_sixteen_methods_against_scipy(self):
        count=0
        for group,raw in self.groups.items():
            for name in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(method=name):
                    base=name.split('_')[0]
                    mixed_rc=name.endswith('_real_complex')
                    mixed_cr=name.endswith('_complex_real')
                    both=name.endswith('_complex') and not mixed_rc
                    x=self.x.astype(complex)*(1+.3j) if both or mixed_cr else self.x
                    y=self.y.astype(complex)*(1-.2j) if both or mixed_rc else self.y
                    args=(x,y) if base in ('csd','coherence') else (x,)
                    options=dict(fs=2.,window='hann',detrend='constant')
                    if base!='periodogram':options.update(nperseg=12,noverlap=5)
                    if base!='coherence':options['nfft']=16
                    if np.iscomplexobj(x) or len(args)==2 and np.iscomplexobj(y):
                        if base!='coherence':options['return_onesided']=False
                    if base=='stft':options.update(boundary=None,padded=False)
                    # SciPy 1.15.3 coherence fails with mixed real/complex inputs:
                    # its real auto-spectrum has fewer bins. Compare the same
                    # signals promoted to complex, as the native overload does.
                    ref_args=tuple(a.astype(complex) for a in args) if base=='coherence' and (mixed_rc or mixed_cr) else args
                    expected=getattr(reference,base)(*ref_args,**options)
                    actual=getattr(self.api,base)(*args,**options)
                    self.assert_arrays(actual,expected);count+=1
        self.assertEqual(count,16)

    def test_default_presence_explicit_windows_and_modes(self):
        for method in ('periodogram','welch','stft','spectrogram'):
            with self.subTest(method=method):
                self.assert_arrays(getattr(self.api,method)(self.x),getattr(reference,method)(self.x))
        for window in (np.hanning(12),('tukey',.3),('general_cosine',[.5,.5])):
            self.assert_arrays(self.api.welch(self.x,window=window,nperseg=12),
                               reference.welch(self.x,window=window,nperseg=12))
        for mode in ('psd','complex','magnitude','angle','phase'):
            self.assert_arrays(self.api.spectrogram(self.x,nperseg=12,mode=mode),
                               reference.spectrogram(self.x,nperseg=12,mode=mode))

    def test_callbacks_reentry_errors_and_concurrency(self):
        def subtract(segment):segment-=segment.mean()
        expected=self.api.welch(self.x,nperseg=12,detrend='constant')
        self.assert_arrays(self.api.welch(self.x,nperseg=12,detrend=subtract),expected)
        def nested(segment):
            self.api.periodogram(self.y)
            return segment-segment.mean()
        self.assert_arrays(self.api.welch(self.x,nperseg=12,detrend=nested),expected)
        error=RuntimeError('callback identity')
        def fail(segment):raise error
        with self.assertRaises(RuntimeError) as caught:self.api.welch(self.x,detrend=fail)
        self.assertIs(caught.exception,error)
        def work(i):
            self.assert_arrays(self.api.welch(self.x,nperseg=12,detrend=subtract),expected)
            return True
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(pool.map(work,range(16))))
        z=self.x+1j*self.y
        self.assert_arrays(self.api.welch(z,nperseg=12,detrend=subtract),
                           self.api.welch(z,nperseg=12,detrend='constant'))
        self.assert_arrays(self.api.csd(self.x,z,nperseg=12,detrend=subtract),
                           self.api.csd(self.x,z,nperseg=12,detrend='constant'))

    def test_capacities_and_invalid_calls(self):
        raw=self.groups['signal_spectral_real']
        result=raw.periodogram(self.x,f_capacity=1,p_capacity=1)
        self.assertNotEqual(result.status,0)
        np.testing.assert_array_equal(result.outputs['power'],0)
        self.assertGreater(result.outputs['power_used1'],1)
        for method in ('periodogram','welch','stft','spectrogram'):
            for options in (dict(fs=-1),dict(window='unknown'),dict(nfft=0)):
                with self.subTest(method=method,options=options):
                    with self.assertRaises((ValueError,KeyError)):getattr(self.api,method)(self.x,**options)
        for x,y in ((self.x[:16],self.y[:17]),(self.x[:14],self.y[:17])):
            with self.assertRaises(ValueError):self.api.coherence(x,y)
            self.assertTrue(np.isfinite(self.api.coherence(x,y,nperseg=8)[1]).all())

    def test_empty_layouts_and_input_protection(self):
        for dtype in (float,complex):
            for name in ('periodogram','welch','stft','spectrogram'):
                result=getattr(self.api,name)(np.array([],dtype=dtype))
                self.assertTrue(all(value.size==0 for value in result))
        wanted=self.api.periodogram(self.x)
        for x in (self.x.astype('>f8'),np.repeat(self.x,2)[::2]):
            self.assert_arrays(self.api.periodogram(x),wanted)
        original=self.x.copy()
        def fail(segment):
            segment[:]=0
            raise RuntimeError('discard callback scratch')
        with self.assertRaises(RuntimeError):self.api.periodogram(self.x,detrend=fail)
        np.testing.assert_array_equal(self.x,original)

    def test_native_coherence_grids(self):
        executable=self.folder/'coherence-grids.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'test/test_signal_coherence_grids.f90',*self.objects,'-o',executable],
            cwd=self.folder,staging=self.folder)
        fixture.run([executable],env=self.environment)

    def test_all_methods_direct_native_records(self):
        executable=self.folder/'spectral-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'bindings/cabi_config/tests/fixtures/signal_spectral_reference.f90',
            *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
        records={line.split()[0]:np.array([float(v) for v in line.split()[1:]])
                 for line in fixture.run([executable],env=self.environment).splitlines()}
        x=np.arange(1.,9.);y=x/2;z=x+1j*y;w=y-1j*x
        count=0
        for raw in self.groups.values():
            for name in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(method=name):
                    rc=name.endswith('_real_complex');cr=name.endswith('_complex_real')
                    both=name.endswith('_complex') and not rc
                    options=dict(x=z if both or cr else x,y=w if both or rc else y,
                        f_capacity=8,p_capacity=8,t_capacity=3,p_f_capacity=8,p_t_capacity=3,
                        v_f_capacity=8,v_t_capacity=3)
                    method=getattr(raw,name)
                    result=method(**{k:v for k,v in options.items() if k in inspect.signature(method).parameters})
                    self.assertEqual(result.status,0)
                    out=result.outputs;pieces=[]
                    for field in ('frequencies','times','power','values'):
                        if field not in out:continue
                        a=out[field];rank=a.ndim
                        a=a[tuple(slice(out[field+'_used'+str(i+1)]) for i in range(rank))]
                        pieces.append(a.real.reshape(-1,order='F'))
                        if np.iscomplexobj(a):pieces.append(a.imag.reshape(-1,order='F'))
                    np.testing.assert_array_equal(np.concatenate(pieces),records[name]);count+=1
        self.assertEqual(count,16)

    def test_strict_c_and_cpp_every_symbol(self):
        fields=('frequencies','times','power','values')
        lines=['#include "scifort_generated.h"','int main(void) {',
               'double x[16]={1,2,3,4,5,6,7,8}, y[16]={2,3,4,5,6,7,8,9};',
               'double coefficients[1]={0}, weights[1]={0};','int status;']
        for field in fields:
            lines.append('double '+field+'[2048];')
            for axis in ((1,) if field in ('frequencies','times') else (1,2)):
                lines.append('int '+field+'_used'+str(axis)+';')
        count=0
        for group in SPECTRAL_GROUPS:
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            for symbol,parameters in re.findall(r'void (\w+)\(([^;]+)\);',header):
                names=re.findall(r'\barg_(\w+)\b',parameters)
                arguments=[]
                for name in names:
                    if name in ('x','y'):value=name
                    elif name in fields:value=name
                    elif name.startswith(('n_x','n_y')):value='8'
                    elif 'capacity' in name:value='16'
                    elif name=='window_coefficients':value='coefficients'
                    elif name=='window_values':value='weights'
                    elif '_used' in name or name=='status':value='&'+name
                    elif name in ('detrend_callback','callback_context'):value='NULL'
                    else:value='0'
                    arguments.append(value)
                count+=1
                lines.extend([symbol+'('+','.join(arguments)+');','if(status) return '+str(count)+';'])
        self.assertEqual(count,16)
        # All declared used-size locals are passed by address in this cohort.
        lines.append('return 0; }')
        source=self.folder/'spectral-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):self.fail(compiler+' required for consuming ABI check')
            executable=self.folder/(compiler+'-spectral.exe')
            fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)

    def test_dependent_native_regressions(self):
        dependent_objects=[]
        for name in ('signal_spectral_nd','signal_timefreq_nd','signal_short_time_fft'):
            obj=self.folder/(name+'.o')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                '-c',ROOT/'src'/(name+'.f90'),'-o',obj],cwd=self.folder,staging=self.folder)
            dependent_objects.append(obj)
        names=('signal_spectral','signal_spectral_complex','signal_spectrogram_modes',
               'signal_windowed_estimators','signal_stft_boundaries','signal_spectral_callback_nd',
               'signal_stft_callable_detrend')
        for name in names:
            with self.subTest(program=name):
                source=ROOT/'test'/('test_'+name+'.f90')
                # The broad public facade only reexports these original targets.
                # Avoid compiling unrelated filter/design modules in this check.
                text=source.read_text().replace('use scifort_signal\n',
                    'use scifort_kinds, only : dp\n    use scifort_signal_spectral\n'
                    '    use scifort_signal_spectral_complex\n')
                if name=='signal_spectral_complex':
                    for method in ('periodogram','welch','csd','coherence','stft','spectrogram'):
                        text=re.sub(r'\b'+method+r'\(',method+'_complex(',text)
                local=self.folder/(name+'.f90');local.write_text(text,encoding='ascii')
                executable=self.folder/(name+'.exe')
                run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                    local,*dependent_objects,*self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
                fixture.run([executable],env=self.environment)


if __name__=='__main__':unittest.main()
