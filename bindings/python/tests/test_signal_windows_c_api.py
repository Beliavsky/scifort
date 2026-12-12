# SPDX-License-Identifier: MIT
"""Native windows and allocated DPSS records through generated C/Python calls."""
import inspect
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.signal import windows as reference
from scifort import _generated
from scifort.signal import Signal,SIGNAL_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class SignalWindowTests(unittest.TestCase):
    build_label='signal-window-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in SIGNAL_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in SIGNAL_GROUPS}
        cls.api=Signal(cls.groups);cls.windows=cls.api.windows

    def test_all_nine_methods_and_direct_native_agreement(self):
        executable=self.folder/'window-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
            ROOT/'bindings/cabi_config/tests/fixtures/signal_windows_reference.f90',
            *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
        records={line.split()[0]:np.array([float(v) for v in line.split()[1:]])
                 for line in fixture.run([executable],env=self.environment).splitlines()}
        count=0
        for group,raw in self.groups.items():
            for name in (n for n in vars(type(raw)) if not n.startswith('_')):
                with self.subTest(group=group,method=name):
                    options=dict(n=8,m=8,nw=2.,n_values=8,name='hann',at=80.,beta=6.,
                                 sample_capacity=10,taper_capacity=2,ratio_capacity=2)
                    if name=='general_cosine':options['coefficients']=[.5,.5]
                    parameters=inspect.signature(getattr(raw,name)).parameters
                    result=getattr(raw,name)(**{n:v for n,v in options.items() if n in parameters})
                    self.assertEqual(result.status,0)
                    if group=='signal_dpss':
                        out=result.outputs
                        self.assertEqual((out['samples_used'],out['tapers_used'],out['ratios_used']),(8,1,1))
                        values=np.concatenate((out['tapers'][:8,:1].reshape(-1,order='F'),out['ratios'][:1]))
                        np.testing.assert_array_equal(out['tapers'][8:],0)
                        np.testing.assert_array_equal(out['tapers'][:,1:],0)
                        np.testing.assert_array_equal(out['ratios'][1:],0)
                    else:values=result.outputs['values']
                    np.testing.assert_array_equal(values,records[name]);count+=1
        self.assertEqual(count,9)

    def test_fixed_windows_all_lengths_and_periodicity(self):
        names=('boxcar','hann','hamming','blackman','bartlett','flattop','triang','parzen',
               'bohman','blackmanharris','nuttall','barthann','cosine','lanczos')
        for name in names:
            for n in (0,1,2,7,8,17):
                for sym in (False,True):
                    with self.subTest(name=name,n=n,sym=sym):
                        np.testing.assert_allclose(getattr(self.windows,name)(n,sym=sym),
                            getattr(reference,name)(n,sym=sym),rtol=5e-13,atol=5e-14)

    def test_parameterized_windows_and_factory(self):
        for name,args in (('kaiser',(6.,)),('gaussian',(1.5,)),('general_gaussian',(1.5,2.)),
                          ('general_hamming',(.4,)),('tukey',(.25,)),('chebwin',(80.,)),
                          ('taylor',()),('kaiser_bessel_derived',(6.,))):
            for n in (0,2,8,16):
                for sym in (True,False):
                    if name=='kaiser_bessel_derived' and not sym:continue
                    with self.subTest(name=name,n=n,sym=sym):
                        np.testing.assert_allclose(getattr(self.windows,name)(n,*args,sym=sym),
                            getattr(reference,name)(n,*args,sym=sym),rtol=5e-12,atol=5e-13)
        for sym in (False,True):
            for center in (None,2.25) if not sym else (None,):
                np.testing.assert_allclose(self.windows.exponential(9,center=center,tau=2.,sym=sym),
                    reference.exponential(9,center=center,tau=2.,sym=sym),rtol=5e-14,atol=5e-14)
        for fftbins in (None,False,True):
            np.testing.assert_array_equal(self.api.get_window('hann',8,fftbins),
                self.windows.window_samples('hann',8,fftbins=fftbins))
        for norm in (None,False,True):
            np.testing.assert_allclose(self.windows.taylor(17,nbar=5,sll=60.,norm=norm),
                reference.taylor(17,nbar=5,sll=60.,norm=True if norm is None else norm),rtol=5e-12,atol=5e-13)

    def test_coefficients_presence_empty_views_and_factory(self):
        for coefficients in ([],[.5,.5],np.array([.42,.5,.08],dtype='>f8'),
                             np.array([.42,0,.5,0,.08,0])[::2]):
            for n in (0,1,8):
                for sym in (False,True):
                    result=self.windows.general_cosine(n,coefficients,sym)
                    np.testing.assert_allclose(result,reference.general_cosine(n,coefficients,sym=sym),
                                               rtol=5e-13,atol=5e-14)
                    np.testing.assert_array_equal(result,self.windows.get_window('general_cosine',n,
                        fftbins=not sym,coefficients=coefficients))
        with self.assertRaises(ValueError):self.windows.get_window('general_cosine',8)
        np.testing.assert_array_equal(self.windows.get_window('general_cosine',8,coefficients=[]),0)

    def test_dpss_scipy_norm_presence_solvers_and_ratios(self):
        for m,nw in ((2,.25),(8,2.),(17,3.),(64,3.5)):
            for k in (None,1,min(m,4)):
                for sym in (False,True):
                    for norm in (None,2,'approximate','subsample'):
                        with self.subTest(m=m,k=k,sym=sym,norm=norm):
                            values,ratios=self.windows.dpss(m,nw,k,sym,norm,True)
                            if m==2 and k==2 and sym:
                                # SciPy 1.15.3 raises IndexError for this case.
                                # Use the exact even/odd eigenvectors of its 2x2
                                # sinc concentration matrix instead.
                                expected=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
                                if norm=='approximate':expected*=np.sqrt(2.)*4/(4+nw)
                                elif norm=='subsample':expected*=np.sqrt(2.)
                                b=np.sin(np.pi*nw)/np.pi
                                expected_ratios=np.array([nw+b,nw-b])
                            else:
                                expected,expected_ratios=reference.dpss(m,nw,Kmax=k,sym=sym,norm=norm,return_ratios=True)
                            np.testing.assert_allclose(values,expected,rtol=8e-9,atol=5e-10)
                            np.testing.assert_allclose(ratios,expected_ratios,rtol=8e-10,atol=5e-11)
        for solver in ('ql','partial','auto'):
            for ratio_method in ('direct','fft','auto'):
                values,ratios=self.windows.dpss(96,3.5,4,False,2,True,solver=solver,ratio_method=ratio_method)
                expected,expected_ratios=reference.dpss(96,3.5,4,sym=False,norm=2,return_ratios=True)
                np.testing.assert_allclose(values,expected,rtol=8e-9,atol=5e-10)
                np.testing.assert_allclose(ratios,expected_ratios,rtol=8e-10,atol=5e-11)

    def test_capacity_counts_errors_and_native_endpoints(self):
        raw=self.groups['signal_dpss']
        for method in (raw.dpss_native_default,raw.dpss):
            result=method(8,2.,sample_capacity=7,taper_capacity=1,ratio_capacity=1)
            self.assertEqual(result.status,9)
            self.assertEqual(result.outputs['samples_used'],8)
            np.testing.assert_array_equal(result.outputs['tapers'],0)
            np.testing.assert_array_equal(result.outputs['ratios'],0)
            self.assertEqual(method(-1,2.).status,1)
            result=method(0,2.)
            self.assertEqual(result.status,0)
            self.assertEqual((result.outputs['samples_used'],result.outputs['tapers_used']),(0,0))
        self.assertEqual(self.windows.dpss(0,2.).size,0)
        np.testing.assert_array_equal(self.windows.dpss(1,.25),[1.])
        for call in (lambda:self.windows.dpss(8,np.nan),lambda:self.windows.dpss(8,4.),
                     lambda:self.windows.dpss(8,2.,0),lambda:self.windows.dpss(8,2.,9),
                     lambda:self.windows.dpss(8,2.,solver='unknown'),
                     lambda:self.windows.general_cosine(8,[np.nan]),lambda:self.windows.gaussian(8,0),
                     lambda:self.windows.kaiser_bessel_derived(7,6.),lambda:self.windows.exponential(8,center=2.)):
            with self.assertRaises(ValueError):call()
        for call in (lambda:self.windows.hann(3.5),lambda:self.windows.hann(True),
                     lambda:self.windows.dpss(8,2.,True),lambda:self.windows.dpss(8,2.,norm=True),
                     lambda:self.windows.dpss(8,2.,return_ratios=1),lambda:self.windows.hann(8,sym=1)):
            with self.assertRaises(TypeError):call()

    def test_concurrent_independent_calls(self):
        def work(i):
            n=16+i%7
            np.testing.assert_allclose(self.windows.hann(n),reference.hann(n),atol=3e-14)
            values,ratios=self.windows.dpss(n,2.,3,return_ratios=True)
            expected,expected_ratios=reference.dpss(n,2.,3,return_ratios=True)
            np.testing.assert_allclose(values,expected,rtol=8e-9,atol=5e-10)
            np.testing.assert_allclose(ratios,expected_ratios,rtol=8e-10,atol=5e-11)
            return True
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(pool.map(work,range(32))))

    def test_dependent_native_regressions(self):
        for name in ('signal_windows_extra','signal_windows_advanced','signal_windows_cosine_dpss',
                     'signal_dpss_partial','signal_dpss_subsample','signal_dpss_fft_ratios'):
            with self.subTest(program=name):
                source=ROOT/'test'/('test_'+name+'.f90')
                if name=='signal_dpss_subsample':
                    text=source.read_text().replace('use scifort_signal,','use scifort_signal_dpss,')
                    source=self.folder/('provider_'+name+'.f90');source.write_text(text,encoding='ascii')
                executable=self.folder/(name+'.exe')
                run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,
                    source,*self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
                fixture.run([executable],env=self.environment)

    def test_strict_c_and_cpp_all_symbols(self):
        lines=['#include "scifort_generated.h"','#include <math.h>','#include <stdio.h>',
            'int main(void){double output[20],tapers[20],ratios[2],coeff[2]={.5,.5};',
            'int samples,taper_count,ratio_count,status;']
        count=0
        for group in SIGNAL_GROUPS:
            config=json.loads((ROOT/'bindings/cabi_config'/(group+'.json')).read_text())
            for symbol,parameters in re.findall(r'void (\w+)\(([^;]+)\);',
                    (ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()):
                method=symbol.removeprefix('scifort_'+group+'_');policy=config['subroutines'][method]
                names=re.findall(r'\barg_(\w+)\b',parameters)
                kwargs=dict(n='8',m='8',nw='2.',n_values='8',sample_capacity='10',taper_capacity='2',
                    ratio_capacity='2',n_coefficients='2' if method=='general_cosine' else '0',coefficients='coeff',
                    values='output',tapers='tapers',ratios='ratios',samples_used='&samples',tapers_used='&taper_count',
                    ratios_used='&ratio_count',status='&status',at='80.',beta='6.',nbar='0',sll='0',norm='0',
                    sym='0',fftbins='0',parameter='0',parameter2='0',kmax='0',solver='0',ratio_method='0')
                if 'character_inputs' in policy and 'name' in policy['character_inputs']:
                    kwargs['name']=str(policy['character_inputs']['name']['hann'])
                kwargs.update({name:'0' for name in names if name.startswith('has_')})
                lines+=[' '+symbol+'('+','.join(kwargs[name] for name in names)+');',
                        ' if(status){fprintf(stderr,"'+symbol+' %d\\n",status);return '+str(count+1)+';}']
                count+=1
        self.assertEqual(count,9)
        lines+=['return 0;}'];client=self.folder/'signal-client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if shutil.which(compiler):
                executable=self.folder/(compiler+'-signal.exe')
                fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                             client,self.path,'-o',executable])
                fixture.run([executable],env=self.environment)
