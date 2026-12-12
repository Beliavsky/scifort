# SPDX-License-Identifier: MIT
"""Generated analog responses, bilinear maps and elliptic prototype contracts."""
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
from build_library import ROOT
import test_quadrature_c_api as fixture
import test_signal_design_c_api as design_fixture
from signal_design_reference import cropped,nearest_root_comparison

GROUPS=('signal_analog','signal_bilinear','signal_ellipap')


class AnalogInterfaceTests(unittest.TestCase):
    build_label='signal-analog-production'
    roots=design_fixture.SignalDesignTests.roots+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        # Reuse only objects whose source/dependency/compiler fingerprints still match.
        import os
        suffix='checked' if os.environ.get('SCIFORT_QUADRATURE_CHECKED','1')!='0' else 'optimized'
        folder=ROOT/'build'/(cls.build_label+'-'+suffix)
        base=ROOT/'build'/('signal-design-production-'+suffix)
        if not folder.exists():
            folder.mkdir()
            for path in base.iterdir():
                if path.suffix in ('.o','.mod') or path.name=='objects.json':
                    shutil.copy2(path,folder/path.name)
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library)
                    for g in (*design_fixture.GROUPS,*GROUPS)}
        cls.api=Signal(cls.groups)

    def cases(self):
        for group in GROUPS:
            api=self.groups[group]
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            settings=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups'][group]
            for entry in recipe['entries']:
                name=entry['name'];spec=api._specs[name];kwargs={}
                for n in spec['inputs']:
                    meta=spec['metadata'][n]
                    if meta.get('optional',False):continue
                    if meta['rank']:
                        data=dict(b=[.2,.1],a=[1.,2.,2.],num=[1.,0.],den=[1.,2.,2.],
                            z=[-.2+.3j,-.2-.3j],p=[-.7+.8j,-.7-.8j],c=[1.,3.,2.])[n]
                        if n=='z' and meta['category']=='real':data=[-.2]
                        if n=='p' and meta['category']=='real':data=[-1.,-2.]
                        kwargs[n]=np.asarray(data,dtype=complex if meta['category']=='complex' else float)
                    else:kwargs[n]=dict(n=4,rp=1.,rs=40.,k=1.2,fs=2.)[n]
                    if not meta['rank'] and meta['category']=='complex':kwargs[n]=complex(kwargs[n],.1)
                if entry['target'] in ('freqs','freqs_zpk'):kwargs['worn']=17
                if entry['target']=='findfreqs':kwargs['n']=17
                if entry['target']=='polynomial_roots':kwargs['n_roots1']=2
                for dim in settings.get('output_dimensions',{}).get(name,{}):
                    kwargs[dim]=17 if dim=='n_values1' else 32
                yield group,api,entry,kwargs

    def assert_zpk(self,actual,expected):
        for name,value in zip(('zeros','poles'),expected[:2]):nearest_root_comparison(cropped(actual,name),value)
        np.testing.assert_allclose(cropped(actual,'gain'),expected[2],rtol=2e-11,atol=2e-12)

    def test_all_eighteen_raw_methods(self):
        count=0
        for group,api,entry,kw in self.cases():
            name=entry['name'];target=entry['target']
            with self.subTest(group=group,method=name):
                result=getattr(api,name)(**kw);self.assertEqual(result.status,0)
                out=result.outputs
                if target=='freqs':
                    expected=signal.freqs(kw['b'],kw.get('a',[1.]),worN=17)
                    np.testing.assert_allclose(cropped(out,'frequencies'),expected[0],rtol=2e-13)
                    np.testing.assert_allclose(cropped(out,'response'),expected[1],rtol=2e-12,atol=2e-13)
                elif target=='freqs_zpk':
                    expected=signal.freqs_zpk(kw['z'],kw['p'],kw['k'],worN=17)
                    np.testing.assert_allclose(cropped(out,'frequencies'),expected[0],rtol=2e-13)
                    np.testing.assert_allclose(cropped(out,'response'),expected[1],rtol=2e-12,atol=2e-13)
                elif target=='findfreqs':
                    np.testing.assert_allclose(out['values'],signal.findfreqs(kw['num'],kw['den'],17),rtol=2e-13)
                elif target=='bilinear':
                    b,a=signal.bilinear(kw['b'],kw['a'])
                    np.testing.assert_allclose(cropped(out,'b'),b,rtol=2e-12,atol=2e-13)
                    np.testing.assert_allclose(cropped(out,'a'),a,rtol=2e-12,atol=2e-13)
                elif target=='bilinear_zpk':self.assert_zpk(out,signal.bilinear_zpk(kw['z'],kw['p'],kw['k'],kw['fs']))
                elif target=='ellipap':self.assert_zpk(out,signal.ellipap(kw['n'],kw['rp'],kw['rs']))
                elif target=='polynomial_roots':
                    self.assertTrue(out['ok'])
                    nearest_root_comparison(out['roots'][:out['roots_used1']],np.array([-1.,-2.]))
                else:self.fail('missing reference for '+target)
                count+=1
        self.assertEqual(count,18)

    def test_independent_concurrent_raw_calls(self):
        cases=[]
        for group,api,entry,kw in self.cases():
            method=getattr(api,entry['name']);result=method(**kw);self.assertEqual(result.status,0)
            for value in kw.values():
                if isinstance(value,np.ndarray):value.flags.writeable=False
            cases.append((method,kw,result.outputs))
        gate=Barrier(4,timeout=60)
        def work(_):
            for repeat in range(4):
                for method,kw,expected in cases:
                    gate.wait();result=method(**kw);self.assertEqual(result.status,0)
                    for name,value in expected.items():np.testing.assert_array_equal(result.outputs[name],value)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_root_failure_flag_capacity_and_nonfinite_inputs(self):
        method=self.groups['signal_analog'].polynomial_roots
        for data,ok in (([],False),([0.,0.],True),([2.],True),([1.,np.nan],False),([1.,np.inf],False)):
            result=method(np.asarray(data,complex),n_roots1=max(0,len(data)-1))
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['ok'],ok)
            self.assertEqual(result.outputs['roots_used1'],0)
        result=method([1.,3.,2.],n_roots1=1)
        self.assertEqual(result.status,9);self.assertEqual(result.outputs['roots_used1'],2)
        with self.assertRaises(ValueError):self.api.polynomial_roots([1.,np.nan])
        np.testing.assert_array_equal(self.api.polynomial_roots([1.,0.,0.]),[0.,0.])

    def test_facade_grids_and_plot_hook(self):
        api=self.api;b=[1.,0.];a=[1.,2.,2.]
        for grid in (None,1,17,[],np.linspace(.1,3.,21)[::-1]):
            expected=signal.freqs(b,a,worN=200 if grid is None else grid)
            actual=api.freqs(b,a,worN=grid)
            for x,y in zip(actual,expected):np.testing.assert_allclose(x,y,rtol=2e-12,atol=2e-13)
            z,p,k=signal.tf2zpk(b,a)
            actual=api.freqs_zpk(z,p,k,worN=grid)
            for x,y in zip(actual,expected):np.testing.assert_allclose(x,y,rtol=2e-12,atol=2e-13)
        calls=[];actual=api.freqs(b,a,worN=13,plot=lambda w,h:calls.append((w,h)))
        self.assertEqual(len(calls),1);self.assertIs(calls[0][0],actual[0])
        for kind,num,den in (('ba',b,a),('zp',[],[]),('zp',[-.2],[-1.,-2.])):
            np.testing.assert_allclose(api.findfreqs(num,den,19,kind=kind),
                signal.findfreqs(num,den,19,kind=kind),rtol=2e-13)
        explicit=np.linspace(.1,3.,11)
        for grid in (explicit.astype('>f8'),np.repeat(explicit,2)[::2],explicit[::-1]):
            np.testing.assert_allclose(api.freqs(b,a,worN=grid)[1],signal.freqs(b,a,worN=grid)[1],rtol=2e-12)

    def test_facade_bilinear_and_prototype_endpoints(self):
        api=self.api
        for fs in (1.,2.,10.):
            actual=api.bilinear([.2,.1],[1.,2.,2.],fs=fs)
            expected=signal.bilinear([.2,.1],[1.,2.,2.],fs=fs)
            for x,y in zip(actual,expected):np.testing.assert_allclose(x,y,rtol=2e-12,atol=2e-13)
            actual=api.bilinear_zpk([],[-1.],1.,fs)
            expected=signal.bilinear_zpk([],[-1.],1.,fs)
            for x,y in zip(actual,expected):np.testing.assert_allclose(x,y,rtol=2e-12,atol=2e-13)
        # A genuinely complex TF uses the exact frequency-mapping identity as reference.
        b,a=api.bilinear([1.+2.j],[1.,1.-1.j],fs=2.)
        w=np.linspace(.02,2.8,21);s=4j*np.tan(w/2)
        np.testing.assert_allclose(signal.freqz(b,a,worN=w)[1],(1.+2.j)/(s+1.-1.j),rtol=2e-12)
        for n in (0,1,4,20):
            expected=signal.ellipap(n,1.,40.);actual=api.ellipap(n,1.,40.)
            nearest_root_comparison(actual[0],np.atleast_1d(expected[0]))
            nearest_root_comparison(actual[1],np.atleast_1d(expected[1]))
            np.testing.assert_allclose(actual[2],expected[2],rtol=2e-10,atol=2e-12)
        z,p,k=api.bilinear_zpk([],[],2.,1.)
        self.assertEqual(z.size,0);self.assertEqual(p.size,0);self.assertEqual(k,2.)
        for call in (lambda:api.freqs([1.],worN=-1),lambda:api.findfreqs([],[],0),
            lambda:api.bilinear([1.],[1.],fs=0.),lambda:api.bilinear_zpk([1.],[],1.,1.),
            lambda:api.ellipap(21,1.,40.)):
            with self.assertRaises(ValueError):call()

    def test_strict_c_cpp_symbol_contracts(self):
        lines=['/* SPDX-License-Identifier: MIT */'];count=0
        for group in GROUPS:
            path=ROOT/'include'/('scifort_generated_'+group+'.h');lines.append('#include "'+path.name+'"')
            for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',path.read_text()):
                count+=1;lines.append('static void (* volatile p'+str(count)+')('+args+')=&'+symbol+';')
        self.assertEqual(count,18)
        lines+=['int main(void){',*['if(!p'+str(i)+')return 1;' for i in range(1,19)],'return 0;}']
        source=self.folder/'analog-client.c';source.write_text('\n'.join(lines)+'\n')
        for compiler,std in (('gcc','c11'),('g++','c++11')):
            compiler=shutil.which(compiler)
            if not compiler:self.skipTest('GNU C/C++ compilers required')
            exe=self.folder/(std+'.exe')
            fixture.run([compiler,'-std='+std,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe])
            fixture.run([exe],env=self.environment)

    def test_native_and_c_helper_contracts_with_fp_traps(self):
        exe=self.folder/'native-analog-foreign.exe'
        fixture.run([self.compiler,*self.flags,'-ffpe-trap=invalid,zero,overflow',
            '-I',self.folder,ROOT/'test/test_signal_analog_foreign.f90',self.path,'-o',exe])
        self.assertIn('test_signal_analog_foreign: PASS',fixture.run([exe],env=self.environment))

    def test_existing_native_provider_and_dependent_regressions(self):
        for name in ('test_signal_analog','test_signal_bilinear_ellipap','test_signal_zpk_design'):
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                self.path,'-o',exe])
            text=fixture.run([exe],env=self.environment)
            self.assertTrue('passed' in text or 'PASS' in text,name)


if __name__=='__main__':unittest.main()
