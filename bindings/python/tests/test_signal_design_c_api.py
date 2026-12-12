# SPDX-License-Identifier: MIT
"""Generated filter design: production C symbols and Python numerical contracts."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import numpy as np
from scipy import signal
from scifort import _generated
from build_library import ROOT
import test_quadrature_c_api as fixture
from signal_design_reference import cropped, reference

GROUPS=('signal_design','signal_analog_design','signal_analog_prototypes',
        'signal_bessel_design','signal_frequency_transforms','signal_zpk_conversion',
        'signal_iir_extra','signal_analog_sos','signal_elliptic','signal_zpk_design')


class SignalDesignTests(unittest.TestCase):
    build_label='signal-design-production'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={name:getattr(_generated,name[0].upper()+name[1:])(cls.library)
                    for name in GROUPS}

    def cases(self):
        scalars=dict(n=4,order=4,numtaps=9,cutoff=.3,rp=1.,rs=40.,attenuation=60.,
            width=.1,ripple=60.,k=1.2,wp=.2,ws=.3,gpass=1.,gstop=40.,w0=.25,
            qfactor=10.,freq=100.,m=.3)
        arrays=dict(b=[.2,.1],a=[1.,-.4],sos=[[.2,.1,.03,1.,-.3,.04]],
            cutoff=[.3],wp=[.2],ws=[.3],w=np.linspace(.1,2.8,17))
        settings=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups']
        for group,api in self.groups.items():
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            for entry in recipe['entries']:
                name=entry['name'];spec=api._specs[name];kwargs={}
                for n in spec['inputs']:
                    meta=spec['metadata'][n]
                    if meta.get('optional',False):continue
                    category=meta['category']
                    if n in spec.get('character_inputs',{}):
                        value='butter' if n=='family' else 'iir' if n=='ftype' else None
                    elif category=='logical':value=True
                    elif meta['rank']:
                        if n in ('z','p'):
                            value=([-.1+.05j,-.1-.05j] if n=='z' else [-.3+.1j,-.3-.1j]) if category=='complex' else ([-.1,-.2] if n=='z' else [-.3,-.4])
                        else:value=arrays[n]
                        value=np.asarray(value,dtype=complex if category=='complex' else float)
                    else:
                        value=scalars[n]
                        if category=='complex':value=complex(value)
                    self.assertIsNotNone(value,(name,n));kwargs[n]=value
                if 'btype' in spec['inputs']:kwargs['btype']='lowpass'
                if 'worn' in spec['inputs']:kwargs['worn']=32
                if entry['target']=='gammatone':kwargs['fs']=1000.
                if entry['target']=='iirfilter':kwargs['ftype']='butter'
                if entry['target']=='iircomb':kwargs['ftype']='notch'
                for dim in settings[group].get('output_dimensions',{}).get(name,{}):
                    kwargs[dim]=6 if dim=='n_out_sos2' else 9 if dim=='n_values1' else 256
                yield group,api,entry,kwargs

    def test_all_103_methods_against_scipy(self):
        count=0
        for group,api,entry,kwargs in self.cases():
            with self.subTest(group=group,method=entry['name']):
                result=getattr(api,entry['name'])(**kwargs)
                self.assertEqual(result.status,0)
                reference({'provider':group},entry,kwargs,result)
                count+=1
        self.assertEqual(count,103)

    def test_concurrent_calls_have_independent_storage(self):
        cases=[]
        for _,api,entry,kwargs in self.cases():
            method=getattr(api,entry['name']);result=method(**kwargs)
            self.assertEqual(result.status,0)
            for value in kwargs.values():
                if isinstance(value,np.ndarray):value.flags.writeable=False
            cases.append((method,kwargs,result.outputs))
        gate=Barrier(4,timeout=60)
        def work(_):
            for method,kwargs,expected in cases:
                gate.wait();result=method(**kwargs)
                self.assertEqual(result.status,0)
                for field,value in expected.items():
                    np.testing.assert_allclose(result.outputs[field],value,rtol=3e-12,atol=5e-13)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_empty_roots_grids_and_optional_record_fields(self):
        api=self.groups['signal_analog_prototypes']
        result=api.buttap(0,n_out_zeros1=0,n_out_poles1=0)
        self.assertEqual(result.status,0)
        self.assertEqual(cropped(result.outputs,'gain'),1.)
        self.assertEqual(cropped(result.outputs,'poles').size,0)
        result=self.groups['signal_design'].freqz_real([1.],w=[],
            n_out_frequencies1=0,n_out_response1=0)
        self.assertEqual(result.status,0)
        self.assertEqual(cropped(result.outputs,'response').size,0)
        method=self.groups['signal_analog_design'].analog_iir
        result=method(1,[2.],family='butter',roots_only=True,
            n_out_b1=0,n_out_a1=0,n_out_zeros1=0,n_out_poles1=1)
        self.assertEqual(result.status,0)
        self.assertEqual(cropped(result.outputs,'b').size,0)
        np.testing.assert_allclose(cropped(result.outputs,'poles'),[-2.],atol=1e-14)
        with self.assertRaises(TypeError):method(1,[2.])
        with self.assertRaises(TypeError):method(1,[2.],'lowpass','butter')

    def test_invalid_shapes_parameters_and_result_capacity(self):
        api=self.groups['signal_design']
        self.assertNotEqual(api.freqz_real([],n_out_frequencies1=32,n_out_response1=32).status,0)
        self.assertNotEqual(api.sosfreqz_real(np.ones((1,5)),
            n_out_frequencies1=32,n_out_response1=32).status,0)
        result=api.freqz_real([1.],worn=4,n_out_frequencies1=3,n_out_response1=4)
        self.assertEqual(result.status,9)
        self.assertEqual(result.outputs['out_frequencies_used1'],4)
        api=self.groups['signal_iir_extra']
        result=api.buttord_vector([.2,.4],[.3],1.,40.,n_out_cutoffs1=2)
        self.assertNotEqual(result.status,0)
        api=self.groups['signal_analog_prototypes']
        self.assertNotEqual(api.buttap(-1,n_out_zeros1=0,n_out_poles1=0).status,0)
        api=self.groups['signal_zpk_design']
        result=api.iirfilter_zpk(3,[.3],n_out_zeros1=2,n_out_poles1=3)
        self.assertEqual(result.status,9)
        self.assertEqual(result.outputs['out_zeros_used1'],3)
        self.assertEqual(result.outputs['out_poles_used1'],3)
        result=api.iirfilter_zpk(3,[2.],analog=True,n_out_zeros1=0,n_out_poles1=3)
        self.assertEqual(result.status,0)
        self.assertEqual(cropped(result.outputs,'zeros').size,0)

    def test_band_filter_and_explicit_frequency_layout(self):
        api=self.groups['signal_design']
        for cutoff,btype in (([.2,.4],'bandpass'),([.2,.4],'bandstop')):
            result=api.butter_vector(3,cutoff,btype=btype,
                n_out_b1=7,n_out_a1=7,n_out_sos1=3,n_out_sos2=6)
            self.assertEqual(result.status,0)
            b,a=signal.butter(3,cutoff,btype=btype)
            w=np.linspace(.02,2.9,31)
            np.testing.assert_allclose(signal.freqz(cropped(result.outputs,'b'),
                cropped(result.outputs,'a'),worN=w)[1],signal.freqz(b,a,worN=w)[1],
                rtol=3e-10,atol=2e-12)
        w=np.linspace(.1,2.5,19)
        for grid in (w,w.astype('>f8'),np.repeat(w,2)[::2],w[::-1]):
            result=api.freqz_real([.2,.1],a=[1.,-.4],w=grid,
                n_out_frequencies1=grid.size,n_out_response1=grid.size)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(cropped(result.outputs,'response'),
                signal.freqz([.2,.1],[1.,-.4],worN=grid)[1],rtol=2e-12,atol=2e-13)

    def test_strict_c_and_cpp_clients(self):
        lines=['/* SPDX-License-Identifier: MIT */'];count=0
        for group in GROUPS:
            header=ROOT/'include'/('scifort_generated_'+group+'.h')
            lines.append('#include "'+header.name+'"')
            for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header.read_text()):
                count+=1
                lines.append('static void (* volatile p'+str(count)+')('+args+')=&'+symbol+';')
        self.assertEqual(count,103)
        lines+=['int main(void){double beta=-1;int status=-1;',
            *['if(!p'+str(i)+')return 90;' for i in range(1,104)],
            'scifort_signal_design_kaiser_beta(0,&beta,&status);',
            'return status || beta!=0;}']
        client=self.folder/'filter_design_client.c';client.write_text('\n'.join(lines)+'\n')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            compiler=shutil.which(compiler)
            if not compiler:self.skipTest('GCC C/C++ clients require gcc and g++')
            executable=self.folder/('design-'+standard+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra',
                '-Werror','-I',ROOT/'include',client,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)

    def test_native_root_design_contract(self):
        executable=self.folder/'native-root-design.exe'
        fixture.run([self.compiler,*self.flags,'-ffpe-trap=invalid,zero,overflow',
            '-I',self.folder,ROOT/'test/test_signal_zpk_design.f90',self.path,'-o',executable])
        text=fixture.run([executable],env=self.environment)
        self.assertIn('test_signal_zpk_design: PASS',text)


if __name__=='__main__':unittest.main()
