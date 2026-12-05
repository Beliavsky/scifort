# SPDX-License-Identifier: MIT
"""Scaled Airy, Airy integral and Bessel derivative C/Python agreement."""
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
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'bindings/python'))
from build_library import build
from scifort import _generated


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class SpecialValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_VALUES_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('values-checked' if checked else 'values-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+x+'.f90' for x in ['bessel_i','bessel_k','bessel_jy',
                'bessel_order','bessel_derivatives','hankel','bessel_complex','airy']]
            sources+=['src/c_api/'+x+'_bridge.f90' for x in
                      ['airy_values','bessel_derivatives','complex_bessel_derivatives']]
            sources+=['src/c_api/generated/'+x+'_generated.f90'
                      for x in ['airy_values','bessel_derivatives','complex_bessel_derivatives']]
            cls.path=cls.folder/'values.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_VALUES_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'values-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_VALUES_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_values_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Airy_values','Bessel_derivatives','Complex_bessel_derivatives']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.airy=module.Airy_values(cls.library)
        cls.bessel=module.Bessel_derivatives(cls.library)
        cls.complex=module.Complex_bessel_derivatives(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))


    def test_real_airy_scaling_integrals_and_scalar_array(self):
        x=np.array([-3.,0.,.5,2.,5.])
        for name,keys,tol in [('airye',['eai','eaip','ebi','ebip'],2e-11),
                               ('itairy',['apt','bpt','ant','bnt'],2e-10)]:
            result=getattr(self.airy,name+'_array')(x)
            self.assertEqual(result.status,0)
            if name=='airye':
                references=special.airye(x)
            else:
                # Independently integrate SciPy Airy values: scipy.itairy loses
                # about 2e-5 in the positive Ai integral at x=5 on SciPy 1.15.3.
                references=[np.array([quad(lambda t:special.airy(sign*t)[index],0,point,
                                   epsabs=1e-12,epsrel=1e-12)[0] for point in x])
                            for sign,index in [(1,0),(1,2),(-1,0),(-1,2)]]
            for key,ref in zip(keys,references):
                np.testing.assert_allclose(result.outputs[key],ref,rtol=tol,atol=tol,equal_nan=True)
            for i,point in enumerate(x):
                scalar=getattr(self.airy,name)(point)
                self.assertEqual(scalar.status,0)
                for key in keys:
                    np.testing.assert_equal(scalar.outputs[key],result.outputs[key][i])
        positive=self.airy.itairy(3.).outputs
        negative=self.airy.itairy(-3.).outputs
        for a,b in [('apt','ant'),('bpt','bnt'),('ant','apt'),('bnt','bpt')]:
            self.assertEqual(negative[a],-positive[b])
        extreme=self.airy.itairy_array([np.inf,-np.inf,np.nan]).outputs
        np.testing.assert_equal(extreme['apt'][:2],[1/3,-2/3])
        self.assertTrue(np.isposinf(extreme['bpt'][0]))
        self.assertTrue(np.isneginf(extreme['bnt'][1]))
        self.assertTrue(all(np.isnan(v[2]) for v in extreme.values()))
        scaled=self.airy.airye_array([100.,np.inf,np.nan]).outputs
        self.assertTrue(all(np.isfinite(v[0]) and np.isnan(v[1:]).all() for v in scaled.values()))

    def test_complex_airy_scaling_and_branches(self):
        z=np.array([.5+.25j,2.-.5j,-3.+1j,-3.-1j,20.+1j])
        actual=self.airy.complex_airye_array(z)
        self.assertEqual(actual.status,0)
        for key,reference in zip(['eai','eaip','ebi','ebip'],special.airye(z)):
            np.testing.assert_allclose(actual.outputs[key],reference,rtol=2e-9,atol=2e-11)
        for value in actual.outputs.values():
            self.assertEqual(value.dtype,np.dtype(np.complex128))
            np.testing.assert_allclose(value[3],value[2].conjugate(),rtol=2e-11,atol=2e-11)
        invalid=self.airy.complex_airye_array([complex(np.nan,0),complex(np.inf,1)])
        self.assertEqual(invalid.status,0)
        self.assertTrue(all(np.isnan(v.real).all() for v in invalid.outputs.values()))

    def test_real_complex_derivatives_orders_and_default(self):
        v=np.array([0.,-.5,2.3])
        x=np.array([.5,2.,4.])
        z=x+np.array([.25j,-.5j,1j])
        for name in ['jvp','yvp','ivp','kvp']:
            for n in [0,1,2,3]:
                for group,arg in [(self.bessel,x),(self.complex,z)]:
                    actual=getattr(group,name+'_array')(v,arg,n)
                    self.assertEqual(actual.status,0)
                    np.testing.assert_allclose(actual.outputs['value'],getattr(special,name)(v,arg,n),
                                               rtol=3e-10,atol=3e-11)
                for i in range(len(x)):
                    scalar=getattr(self.bessel,name)(v[i],x[i],n)
                    self.assertEqual(scalar.status,0)
                    np.testing.assert_allclose(scalar.outputs['value'],getattr(special,name)(v[i],x[i],n),
                                               rtol=3e-10,atol=3e-11)
            np.testing.assert_equal(getattr(self.bessel,name+'_array')(v,x).outputs['value'],
                                    getattr(self.bessel,name+'_array')(v,x,1).outputs['value'])
            for group,arg in [(self.bessel,x),(self.complex,z)]:
                invalid=getattr(group,name+'_array')(v,arg,-1)
                self.assertEqual(invalid.status,0)
                self.assertTrue(np.isnan(invalid.outputs['value']).all())
        for name in ['yvp','kvp']:
            singular=getattr(self.bessel,name)(0.,0.).outputs['value']
            self.assertTrue(np.isinf(singular))
        self.assertTrue(np.isnan(self.bessel.jvp(np.nan,1.).outputs['value']))

    def test_empty_shapes_buffers_and_integer_guards(self):
        for name in ['airye_array','itairy_array','complex_airye_array']:
            result=getattr(self.airy,name)([])
            self.assertEqual(result.status,0)
            self.assertTrue(all(v.size==0 for v in result.outputs.values()))
        for group in [self.bessel,self.complex]:
            for name in ['jvp','yvp','ivp','kvp']:
                result=getattr(group,name+'_array')([],[])
                self.assertEqual(result.status,0)
                self.assertEqual(result.outputs['value'].size,0)
        out=np.full(3,99.)
        result=self.bessel.jvp_array([0.,1.,2.],[1.,2.,3.],out={'value':out})
        self.assertEqual(result.status,0)
        self.assertIs(result.outputs['value'],out)
        cout=np.full(2,99.+0j)
        result=self.complex.jvp_array([0.,1.],[1.+1j,2.+1j],out={'value':cout})
        self.assertEqual(result.status,0)
        self.assertIs(result.outputs['value'],cout)
        for args in [([0.],[1.,2.]),(0.,[1.]),([0.],1.)]:
            with self.assertRaises(ValueError):self.bessel.jvp_array(*args)
        for order in [2**31-1,2**31,-2**31-1]:
            out[:]=99.
            with self.assertRaises(ValueError):self.bessel.jvp_array([0.]*3,[1.]*3,order,out={'value':out})
            np.testing.assert_equal(out,[99.]*3)
        with self.assertRaises((ValueError,TypeError)):self.bessel.jvp(0.,1.,1.5)
        with self.assertRaises(TypeError):self.bessel.jvp_array([0.],[1.],out={'value':np.empty(1,dtype=np.float32)})
        with self.assertRaises(TypeError):self.complex.jvp_array([0.],[1j],out={'value':np.empty(1)})
        with self.assertRaises(ValueError):self.bessel.jvp_array([0.],[1.],out={'value':np.empty(2)})
        buffer=np.ones(2)
        with self.assertRaises(ValueError):self.bessel.jvp_array(buffer,[1.,2.],out={'value':buffer})
        with self.assertRaises(ValueError):self.airy.airye_array(buffer,out={'eai':buffer})

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-values-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_special_values_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-values.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/values_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions(self):
        imports={
          'test_special_airy_complete':'use scifort_kinds, only: dp\nuse scifort_airy',
          'test_special_complex_airye':'use scifort_kinds, only: dp\nuse scifort_airy',
          'test_special_bessel_derivatives':'use scifort_kinds, only: dp\nuse scifort_bessel_derivatives\n'
            'use scifort_bessel_jy, only: jv,yv\nuse scifort_bessel_order, only: iv,kv',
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
