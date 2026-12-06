# SPDX-License-Identifier: MIT
"""Spherical Bessel flags, integer arrays and zero-based Riccati allocations."""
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


class SphericalValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_SPHERICAL_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('spherical-checked' if checked else 'spherical-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+x+'.f90' for x in ['bessel_i','bessel_k','bessel_jy',
                'bessel_order','bessel_derivatives','hankel','bessel_complex','spherical_bessel','spherical_bessel_complex']]
            sources+=['src/c_api/'+x+'_bridge.f90' for x in
                      ['spherical_bessel_values','complex_spherical_bessel_values']]
            sources+=['src/c_api/generated/'+x+'_generated.f90'
                      for x in ['spherical_bessel_values','complex_spherical_bessel_values','riccati_bessel']]
            cls.path=cls.folder/'spherical.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_SPHERICAL_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'spherical-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_SPHERICAL_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_spherical_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Spherical_bessel_values','Complex_spherical_bessel_values','Riccati_bessel']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.real=module.Spherical_bessel_values(cls.library)
        cls.complex=module.Complex_spherical_bessel_values(cls.library)
        cls.riccati=module.Riccati_bessel(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))




    def test_real_scalar_bulk_and_derivative_references(self):
        n=np.array([0,1,3,6],dtype=np.intc)
        x=np.array([.5,2.,4.,8.])
        for name in ['spherical_jn','spherical_yn','spherical_in','spherical_kn']:
            for derivative in [False,True]:
                actual=getattr(self.real,name+'_array')(n,x,derivative)
                self.assertEqual(actual.status,0)
                np.testing.assert_allclose(actual.outputs['value'],getattr(special,name)(n,x,derivative),
                                           rtol=3e-11,atol=3e-13)
                for i in range(len(x)):
                    scalar=getattr(self.real,name)(int(n[i]),x[i],derivative)
                    self.assertEqual(scalar.status,0)
                    np.testing.assert_equal(scalar.outputs['value'],actual.outputs['value'][i])
            np.testing.assert_equal(getattr(self.real,name+'_array')(n,x).outputs['value'],
                                    getattr(self.real,name+'_array')(n,x,False).outputs['value'])
        for name,extra in [('spherical_jn',0),('spherical_yn',1),('spherical_in',0)]:
            for derivative in [False,True]:
                positive=getattr(self.real,name+'_array')(n,x,derivative).outputs['value']
                negative=getattr(self.real,name+'_array')(n,-x,derivative).outputs['value']
                np.testing.assert_allclose(negative,positive*(-1.)**(n+extra+int(derivative)),rtol=3e-13,atol=3e-14)

    def test_complex_branches_derivatives_and_turning_region(self):
        n=np.array([0,1,3,6],dtype=np.intc)
        z=np.array([.5+.2j,2.-.5j,-2.+1j,-3.-1j])
        for name in ['spherical_jn','spherical_yn','spherical_in','spherical_kn']:
            for derivative in [False,True]:
                actual=getattr(self.complex,name+'_array')(n,z,derivative)
                self.assertEqual(actual.status,0)
                np.testing.assert_allclose(actual.outputs['value'],getattr(special,name)(n,z,derivative),
                                           rtol=3e-9,atol=3e-11)
            expected=getattr(self.real,name+'_array')(n,[-2.,-3.,-4.,-5.]).outputs['value']
            actual=getattr(self.complex,name+'_array')(n,[-2.+0j,-3.+0j,-4.+0j,-5.+0j])
            np.testing.assert_equal(actual.outputs['value'].real,expected)
            np.testing.assert_equal(actual.outputs['value'].imag,0.)
        for derivative in [False,True]:
            z=np.array([20.+1j,40.+2j])
            n=np.array([20,40],dtype=np.intc)
            actual=self.complex.spherical_jn_array(n,z,derivative)
            np.testing.assert_allclose(actual.outputs['value'],special.spherical_jn(n,z,derivative),
                                       rtol=3e-9,atol=3e-12)

    def test_riccati_lengths_order_zero_and_native_failures(self):
        for name in ['riccati_jn','riccati_yn']:
            for n in [0,1,6]:
                actual=getattr(self.riccati,name)(n,2.)
                self.assertEqual(actual.status,0)
                expected=getattr(special,name)(n,2.)
                for key,ref in zip(['values','derivatives'],expected):
                    self.assertEqual(actual.outputs[key].shape,(n+1,))
                    np.testing.assert_allclose(actual.outputs[key],ref,rtol=3e-11,atol=3e-13)
            out={'values':np.full(4,99.),'derivatives':np.full(4,99.)}
            good=getattr(self.riccati,name)(3,2.,out=out)
            self.assertEqual(good.status,0)
            self.assertIs(good.outputs['values'],out['values'])
            for x in [np.nan,np.inf,-np.inf]:
                for a in out.values():a[:]=99.
                bad=getattr(self.riccati,name)(3,x,out=out)
                self.assertEqual(bad.status,1)
                for a in out.values():np.testing.assert_equal(a,[99.]*4)
            for n in [-1,1073741824,2**31-1]:
                with self.assertRaises(ValueError):getattr(self.riccati,name)(n,1.)
            with self.assertRaises(ValueError):getattr(self.riccati,name)(3,1.,out={'values':np.empty(3)})
        zero=self.riccati.riccati_jn(3,0.)
        np.testing.assert_equal(zero.outputs['values'],[0.]*4)
        np.testing.assert_equal(zero.outputs['derivatives'],[1.,0.,0.,0.])
        zero=self.riccati.riccati_yn(3,0.)
        self.assertEqual(zero.outputs['values'][0],-1.)
        self.assertEqual(zero.outputs['derivatives'][0],0.)
        self.assertTrue(np.isneginf(zero.outputs['values'][1:]).all())
        self.assertTrue(np.isposinf(zero.outputs['derivatives'][1:]).all())

    def test_empty_invalid_orders_flags_and_caller_buffers(self):
        for group in [self.real,self.complex]:
            for name in ['spherical_jn','spherical_yn','spherical_in','spherical_kn']:
                method=getattr(group,name+'_array')
                empty=method(np.empty(0,dtype=np.intc),[])
                self.assertEqual(empty.status,0)
                self.assertEqual(empty.outputs['value'].size,0)
                invalid=method([-1],[1.])
                self.assertEqual(invalid.status,0)
                self.assertTrue(np.isnan(invalid.outputs['value']).all())
                dtype=np.complex128 if group is self.complex else np.float64
                out=np.full(2,99,dtype=dtype)
                good=method([0,1],[1.,2.],out={'value':out})
                self.assertEqual(good.status,0)
                self.assertIs(good.outputs['value'],out)
                with self.assertRaises(ValueError):method([0],[1.,2.])
                with self.assertRaises(ValueError):method(0,[1.])
                with self.assertRaises(ValueError):method([1073741824],[1.])
                with self.assertRaises((TypeError,ValueError)):method([1.5],[1.])
                with self.assertRaises(TypeError):method([0],[1.],derivative=1)
                with self.assertRaises(ValueError):method([0],[1.],out={'value':out})
                wrong=np.empty(1,dtype=np.float32)
                with self.assertRaises(TypeError):method([0],[1.],out={'value':wrong})
        for name in ['spherical_jn','spherical_yn','spherical_in','spherical_kn']:
            result=getattr(self.real,name+'_array')([0,1],[np.nan,np.inf])
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value'][0]))
            result=getattr(self.complex,name+'_array')([0,1],[np.nan,np.inf])
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value']).all())
        np.testing.assert_allclose(self.real.spherical_jn_array([0,1],[0.,0.]).outputs['value'],[1.,0.])
        np.testing.assert_allclose(self.real.spherical_jn_array([0,1],[0.,0.],True).outputs['value'],[0.,1/3])
        x=np.ones(2)
        with self.assertRaises(ValueError):self.real.spherical_jn_array([0,1],x,out={'value':x})
        z=np.ones(2,dtype=complex)
        with self.assertRaises(ValueError):self.complex.spherical_jn_array([0,1],z,out={'value':z})

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-spherical-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_spherical_values_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-spherical.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/spherical_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions(self):
        imports={
          'test_special_spherical_bessel':'use scifort_kinds, only: dp\nuse scifort_spherical_bessel',
          'test_special_spherical_bessel_complex':'use scifort_kinds, only: dp\n'
            'use scifort_spherical_bessel, only: r_jn=>spherical_jn,r_yn=>spherical_yn, &\n'
            'r_in=>spherical_in,r_kn=>spherical_kn\n'
            'use scifort_spherical_bessel_complex, only: c_jn=>spherical_jn_complex,c_yn=>spherical_yn_complex, &\n'
            'c_in=>spherical_in_complex,c_kn=>spherical_kn_complex',
          'test_special_riccati_bessel':'use scifort_kinds, only: dp\nuse scifort_spherical_bessel'}
        includes=[x for p in self.includes for x in ('-I',str(p))]
        for name,replacement in imports.items():
            source=(ROOT/'test'/f'{name}.f90').read_text()
            lines=source.splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1)
            start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+replacement+'\n'+''.join(lines[finish+1:])
            if name=='test_special_spherical_bessel_complex':
                interfaces='\n'.join('    interface spherical_'+suffix+'\n'
                    '        procedure :: r_'+suffix+',c_'+suffix+'\n'
                    '    end interface spherical_'+suffix for suffix in ['jn','yn','in','kn'])
                source=source.replace('    implicit none','    implicit none\n'+interfaces,1)
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
