# SPDX-License-Identifier: MIT
"""Airy/Bessel allocated-result C/Python transport and focused native regressions."""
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


class SpecialZerosTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_ZEROS_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('zeros-checked' if checked else 'zeros-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+x+'.f90' for x in ['bessel_i','bessel_k','bessel_jy',
                'bessel_order','bessel_derivatives','hankel','bessel_complex','airy','bessel_zeros']]
            sources+=['src/c_api/generated/'+x+'_generated.f90'
                      for x in ['airy_zeros','bessel_zeros','complex_bessel_zeros']]
            cls.path=cls.folder/'zeros.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_ZEROS_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'zeros-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_ZEROS_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_zeros_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Airy_zeros','Bessel_zeros','Complex_bessel_zeros']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.airy=module.Airy_zeros(cls.library)
        cls.bessel=module.Bessel_zeros(cls.library)
        cls.complex=module.Complex_bessel_zeros(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_airy_reference_companions_and_prefix(self):
        for name,keys in [('ai_zeros',['a','ap','ai','aip']),('bi_zeros',['b','bp','bi','bip'])]:
            actual=getattr(self.airy,name)(7)
            self.assertEqual(actual.status,0)
            expected=getattr(special,name)(7)
            for key,reference in zip(keys,expected):
                np.testing.assert_allclose(actual.outputs[key],reference,rtol=3e-11,atol=2e-12)
            short=getattr(self.airy,name)(1)
            for key in keys:np.testing.assert_array_equal(short.outputs[key],actual.outputs[key][:1])
            self.assertTrue(np.all(np.diff(actual.outputs[keys[0]])<0))

    def test_real_bessel_families_order_and_metadata(self):
        for name in ['jn_zeros','jnp_zeros','yn_zeros','ynp_zeros']:
            for order in [0,2,-3]:
                actual=getattr(self.bessel,name)(order,6)
                self.assertEqual(actual.status,0)
                np.testing.assert_allclose(actual.outputs['zeros'],getattr(special,name)(abs(order),6),rtol=3e-11,atol=2e-11)
                self.assertTrue(np.all(np.diff(actual.outputs['zeros'])>0))
        actual=self.bessel.jnyn_zeros(2,5)
        self.assertEqual(actual.status,0)
        for key,reference in zip(['jzeros','jpzeros','yzeros','ypzeros'],special.jnyn_zeros(2,5)):
            np.testing.assert_allclose(actual.outputs[key],reference,rtol=3e-11,atol=2e-11)
        actual=self.bessel.jnjnp_zeros(12)
        self.assertEqual(actual.status,0)
        for key,reference in zip(['zeros','orders','serials','kinds'],special.jnjnp_zeros(12)):
            if key=='zeros':np.testing.assert_allclose(actual.outputs[key],reference,rtol=3e-11,atol=2e-11)
            else:np.testing.assert_array_equal(actual.outputs[key],reference)

    def test_real_and_complex_y_companions(self):
        for group,is_complex in [(self.bessel,False),(self.complex,True)]:
            for name in ['y0_zeros','y1_zeros','y1p_zeros']:
                actual=getattr(group,name)(3)
                self.assertEqual(actual.status,0)
                roots,companion=getattr(special,name)(3,is_complex)
                np.testing.assert_allclose(actual.outputs['zeros'],roots,rtol=2e-9,atol=2e-9)
                # SciFort returns actual Y0'=-Y1; SciPy's companion is Y1.
                if name=='y0_zeros':companion=-companion
                key='values' if name=='y1p_zeros' else 'derivatives'
                np.testing.assert_allclose(actual.outputs[key],companion,rtol=2e-9,atol=2e-9)
                self.assertEqual(actual.outputs['zeros'].dtype,np.dtype(np.complex128 if is_complex else np.float64))

    def test_shapes_limits_dtypes_and_supplied_buffers(self):
        out={key:np.full(4,99.) for key in ['a','ap','ai','aip']}
        result=self.airy.ai_zeros(4,out=out)
        self.assertEqual(result.status,0)
        self.assertIs(result.outputs['a'],out['a'])
        for count in [0,-1,2**31]:
            with self.assertRaises(ValueError):self.airy.ai_zeros(count)
        with self.assertRaises((TypeError,ValueError)):self.airy.ai_zeros(1.5)
        with self.assertRaises(ValueError):self.bessel.jnjnp_zeros(1201)
        with self.assertRaises(ValueError):self.complex.y0_zeros(1001)
        with self.assertRaises(ValueError):self.bessel.jn_zeros(0,268433001)
        with self.assertRaises(ValueError):self.airy.ai_zeros(4,out={'a':np.empty(5)})
        with self.assertRaises(TypeError):self.airy.ai_zeros(4,out={'a':np.empty(4,dtype=np.float32)})
        with self.assertRaises(ValueError):self.airy.ai_zeros(4,out={'a':out['a'],'ap':out['a']})
        with self.assertRaises(TypeError):self.complex.y0_zeros(3,out={'zeros':np.empty(3)})

    def test_native_c_cpp_agreement_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-zeros-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_special_zeros_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-zeros.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/zeros_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions_with_direct_imports(self):
        # Preserve existing assertions and references; bypass only the broad umbrella module.
        imports={
            'test_special_airy': 'use scifort_kinds, only: dp\nuse scifort_airy',
            'test_special_airy_complete': 'use scifort_kinds, only: dp\nuse scifort_airy',
            'test_special_bessel_zeros': 'use scifort_kinds, only: dp\nuse scifort_bessel_zeros\n'
                'use scifort_bessel_jy, only: jv,yv\nuse scifort_bessel_derivatives, only: jvp,yvp',
            'test_special_complex_bessel_zeros': 'use scifort_kinds, only: dp\nuse scifort_bessel_zeros\n'
                'use scifort_bessel_complex, only: yv=>yv_complex,yvp=>yvp_complex'}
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
