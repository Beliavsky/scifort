# SPDX-License-Identifier: MIT
"""Complex Bessel and real/complex Hankel caller-buffer interfaces."""
import ctypes as C
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import types
import unittest

import numpy as np
from scipy import special

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'bindings/python'))
from build_library import build
from scifort import _generated


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class CylindricalValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_CYLINDRICAL_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('cylindrical-checked' if checked else 'cylindrical-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+x+'.f90' for x in ['bessel_i','bessel_k','bessel_jy',
                'bessel_order','bessel_derivatives','hankel','bessel_complex']]
            sources+=['src/c_api/'+x+'_bridge.f90' for x in
                      ['complex_bessel_values','hankel_values','complex_hankel_values']]
            sources+=['src/c_api/generated/'+x+'_generated.f90'
                      for x in ['complex_bessel_values','hankel_values','complex_hankel_values']]
            cls.path=cls.folder/'cylindrical.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_CYLINDRICAL_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'cylindrical-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_CYLINDRICAL_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_cylindrical_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Complex_bessel_values','Hankel_values','Complex_hankel_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.bessel=module.Complex_bessel_values(cls.library)
        cls.hankel=module.Hankel_values(cls.library)
        cls.complex=module.Complex_hankel_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))



    def test_complex_bessel_values_and_alias(self):
        v=np.array([0.,-.5,2.3,1.25])
        z=np.array([2.+1j,.5-3j,-2.+1j,-3.-1j])
        for name in ['jv','jve','yv','yve','iv','ive','kv','kve']:
            result=getattr(self.bessel,name+'_array')(v,z)
            self.assertEqual(result.status,0)
            self.assertEqual(result.outputs['value'].dtype,np.dtype(np.complex128))
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(v,z),
                                       rtol=2e-9,atol=3e-11)
        np.testing.assert_equal(self.bessel.jn_array(v,z).outputs['value'],
                                self.bessel.jv_array(v,z).outputs['value'])

    def test_scaled_bessel_relations_and_large_arguments(self):
        v=np.array([0.,-.5,2.3])
        z=np.array([2.+1j,.5-3j,-2.+1j])
        for unscaled,scaled,factor in [('jv','jve',np.exp(-np.abs(z.imag))),
                                      ('yv','yve',np.exp(-np.abs(z.imag))),
                                      ('iv','ive',np.exp(-np.abs(z.real))),
                                      ('kv','kve',np.exp(z))]:
            raw=getattr(self.bessel,unscaled+'_array')(v,z).outputs['value']
            actual=getattr(self.bessel,scaled+'_array')(v,z).outputs['value']
            np.testing.assert_allclose(actual,raw*factor,rtol=3e-12,atol=3e-13)
        # The scaled API remains finite where the corresponding unscaled value
        # would overflow or underflow. References use the independently scaled API.
        for name,z in [('jve',2.+800j),('yve',2.+800j),('ive',800.+2j),('kve',800.+2j)]:
            result=getattr(self.bessel,name+'_array')([0.],[z])
            self.assertEqual(result.status,0)
            self.assertTrue(np.isfinite(result.outputs['value']).all())
            np.testing.assert_allclose(result.outputs['value'],[getattr(special,name)(0.,z)],
                                       rtol=3e-9,atol=3e-12)

    def test_hankel_values_derivatives_and_scaling(self):
        v=np.array([0.,-.5,2.3,1.25])
        x=np.array([1.,2.,-2.,-3.])
        z=np.array([2.+1j,.5-3j,-2.+1j,-3.-1j])
        for group,arg in [(self.hankel,x),(self.complex,z)]:
            reference_arg=arg.astype(complex)
            for name in ['hankel1','hankel1e','hankel2','hankel2e']:
                result=getattr(group,name+'_array')(v,arg)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(v,reference_arg),
                                           rtol=2e-9,atol=3e-11)
            for name,base in [('h1vp','hankel1'),('h2vp','hankel2')]:
                for n in [0,1,3]:
                    result=getattr(group,name+'_array')(v,arg,n)
                    self.assertEqual(result.status,0)
                    np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(v,reference_arg,n),
                                               rtol=3e-9,atol=3e-10)
                np.testing.assert_equal(getattr(group,name+'_array')(v,arg).outputs['value'],
                                        getattr(group,name+'_array')(v,arg,1).outputs['value'])
                np.testing.assert_equal(getattr(group,name+'_array')(v,arg,0).outputs['value'],
                                        getattr(group,base+'_array')(v,arg).outputs['value'])
            for base,sign in [('hankel1',-1),('hankel2',1)]:
                raw=getattr(group,base+'_array')(v,arg).outputs['value']
                scaled=getattr(group,base+'e_array')(v,arg).outputs['value']
                np.testing.assert_allclose(scaled,raw*np.exp(sign*1j*arg),rtol=3e-12,atol=3e-13)
        for name in ['hankel1e','hankel2e']:
            arg=2.+(800j if name=='hankel1e' else -800j)
            result=getattr(self.complex,name+'_array')([0.],[arg])
            self.assertEqual(result.status,0)
            self.assertTrue(np.isfinite(result.outputs['value']).all())
            np.testing.assert_allclose(result.outputs['value'],[getattr(special,name)(0.,arg)],
                                       rtol=3e-9,atol=3e-12)

    def test_branch_conventions_and_special_values(self):
        v=np.array([.25,.25])
        z=np.array([-2.+1e-5j,-2.-1e-5j])
        for group,names in [(self.bessel,['jv','yv','iv','kv']),
                            (self.complex,['hankel1','hankel2'])]:
            for name in names:
                result=getattr(group,name+'_array')(v,z)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(v,z),
                                           rtol=3e-9,atol=3e-11)
                self.assertGreater(abs(result.outputs['value'][0]-result.outputs['value'][1]),1e-4)
        # Native Hankel dispatch treats either signed zero imaginary component
        # as a real-axis call; preserve that convention at the ABI boundary.
        for name in ['hankel1','hankel1e','hankel2','hankel2e','h1vp','h2vp']:
            real=getattr(self.hankel,name+'_array')([.25,.25],[-2.,-2.])
            cplx=getattr(self.complex,name+'_array')([.25,.25],
                        np.array([complex(-2.,0.),complex(-2.,-0.)]))
            np.testing.assert_equal(real.outputs['value'],cplx.outputs['value'])
        for group in [self.bessel,self.hankel,self.complex]:
            for name in group._specs:
                method=getattr(group,name.removeprefix('values_'))
                result=method([np.nan,0.],[1.,np.inf])
                self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value']).all())
        for name in ['jv','jve','iv','ive']:
            np.testing.assert_equal(getattr(self.bessel,name+'_array')([0.,1.],[0j,0j]).outputs['value'],[1.,0.])
        for name in ['kv','kve','yve']:
            self.assertTrue(np.isnan(getattr(self.bessel,name+'_array')([0.],[0j]).outputs['value']).all())
        singular=self.hankel.hankel2_array([0.],[0.]).outputs['value'][0]
        self.assertTrue(np.isnan(singular.real) and np.isposinf(singular.imag))
        for group in [self.hankel,self.complex]:
            for name in ['h1vp','h2vp']:
                result=getattr(group,name+'_array')([0.],[1.],-1)
                self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value']).all())

    def test_empty_arrays_shapes_guards_and_buffers(self):
        for group in [self.bessel,self.hankel,self.complex]:
            for name in group._specs:
                method=getattr(group,name.removeprefix('values_'))
                result=method([],[])
                self.assertEqual(result.status,0)
                self.assertEqual(result.outputs['value'].size,0)
                out=np.full(2,99.+0j)
                result=method([0.,1.],[1.,2.],out={'value':out})
                self.assertEqual(result.status,0)
                self.assertIs(result.outputs['value'],out)
                with self.assertRaises(ValueError):method([0.],[1.,2.])
                with self.assertRaises(ValueError):method(0.,[1.])
                with self.assertRaises(ValueError):method([0.],[1.],out={'value':np.empty(2,dtype=complex)})
                with self.assertRaises(TypeError):method([0.],[1.],out={'value':np.empty(1)})
                out.setflags(write=False)
                with self.assertRaises(ValueError):method([0.,1.],[1.,2.],out={'value':out})
        out=np.full(1,99.+0j)
        for group in [self.hankel,self.complex]:
            for name in ['h1vp','h2vp']:
                for n in [2**31-1,2**31,-2**31-1]:
                    with self.assertRaises(ValueError):getattr(group,name+'_array')([0.],[1.],n,out={'value':out})
                    np.testing.assert_equal(out,[99.+0j])
                with self.assertRaises((TypeError,ValueError)):getattr(group,name+'_array')([0.],[1.],1.5)
        z=np.ones(2,dtype=complex)
        with self.assertRaises(ValueError):self.bessel.jv_array([0.,1.],z,out={'value':z})
        with self.assertRaises(ValueError):self.complex.hankel1_array([0.,1.],z,out={'value':z})

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-cylindrical-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_cylindrical_values_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-cylindrical.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/cylindrical_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions(self):
        imports={
          'test_special_hankel':'use scifort_kinds, only: dp\nuse scifort_hankel\n'
            'use scifort_bessel_jy, only: jv,yv',
          'test_special_hankel_complex':'use scifort_kinds, only: dp\nuse scifort_hankel',
          'test_special_bessel_complex':'use scifort_kinds, only: dp\nuse scifort_bessel_complex, only: '
            'iv=>iv_complex,ive=>ive_complex,ivp=>ivp_complex,jn=>jn_complex,jv=>jv_complex, &\n'
            'jve=>jve_complex,jvp=>jvp_complex,kv=>kv_complex,kve=>kve_complex,kvp=>kvp_complex, &\n'
            'yv=>yv_complex,yve=>yve_complex,yvp=>yvp_complex'}
        includes=[x for p in self.includes for x in ('-I',str(p))]
        for name,replacement in imports.items():
            source=(ROOT/'test'/f'{name}.f90').read_text()
            lines=source.splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1)
            start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+replacement+'\n'+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
