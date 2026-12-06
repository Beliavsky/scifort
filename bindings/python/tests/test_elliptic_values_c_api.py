# SPDX-License-Identifier: MIT
"""Legendre, real/complex Carlson and four-output Jacobi transport."""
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


class EllipticValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_ELLIPTIC_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('elliptic-checked' if checked else 'elliptic-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+x+'.f90' for x in
                     ['carlson_elliptic','legendre_elliptic','jacobi_elliptic']]
            groups=['legendre_elliptic_values','carlson_elliptic_values',
                    'complex_carlson_values','jacobi_elliptic_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'elliptic.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_ELLIPTIC_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'elliptic-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_ELLIPTIC_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_elliptic_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Legendre_elliptic_values','Carlson_elliptic_values','Complex_carlson_values','Jacobi_elliptic_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.legendre=module.Legendre_elliptic_values(cls.library)
        cls.carlson=module.Carlson_elliptic_values(cls.library)
        cls.complex=module.Complex_carlson_values(cls.library)
        cls.jacobi=module.Jacobi_elliptic_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))




    def test_legendre_scalar_bulk_endpoints_and_parameters(self):
        m=np.array([-100.,-2.,0.,.5,.99,1.-1e-12])
        for name in ['ellipk','ellipe']:
            result=getattr(self.legendre,name+'_array')(m)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(m),rtol=2e-12,atol=3e-13)
            for i,point in enumerate(m):
                scalar=getattr(self.legendre,name)(point)
                self.assertEqual(scalar.status,0)
                np.testing.assert_equal(scalar.outputs['value'],result.outputs['value'][i])
        p=np.array([1e-100,1e-12,.5,1.,5.])
        result=self.legendre.ellipkm1_array(p)
        np.testing.assert_allclose(result.outputs['value'],special.ellipkm1(p),rtol=2e-12,atol=3e-13)
        phi=np.array([-7.,-.7,0.,.3,5.,20.])
        for name in ['ellipkinc','ellipeinc']:
            result=getattr(self.legendre,name+'_array')(phi,m)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(phi,m),rtol=3e-12,atol=3e-12)
            for i in range(len(m)):
                scalar=getattr(self.legendre,name)(phi[i],m[i])
                self.assertEqual(scalar.status,0)
                np.testing.assert_equal(scalar.outputs['value'],result.outputs['value'][i])
        self.assertTrue(np.isposinf(self.legendre.ellipk(1.).outputs['value']))
        self.assertEqual(self.legendre.ellipe(1.).outputs['value'],1.)
        self.assertTrue(np.isposinf(self.legendre.ellipkm1(0.).outputs['value']))
        self.assertTrue(np.isnan(self.legendre.ellipk(1.1).outputs['value']))
        self.assertTrue(np.isnan(self.legendre.ellipkm1(-1.).outputs['value']))
        for name in ['ellipk','ellipe','ellipkm1']:
            self.assertTrue(np.isnan(getattr(self.legendre,name)(np.nan).outputs['value']))
        self.assertEqual(self.legendre.ellipk(-np.inf).outputs['value'],0.)
        self.assertTrue(np.isposinf(self.legendre.ellipe(-np.inf).outputs['value']))

    def test_carlson_real_values_principal_values_and_homogeneity(self):
        x=np.array([0.,.5,1.,2.]);y=np.array([1.,1.5,2.,3.])
        z=np.array([2.,2.5,3.,4.]);p=np.array([3.,3.5,4.,5.])
        for name,args,degree in [('elliprc',[x,y],-.5),('elliprf',[x,y,z],-.5),
                                 ('elliprd',[x,y,z],-1.5),('elliprg',[x,y,z],.5),
                                 ('elliprj',[x,y,z,p],-1.5)]:
            actual=getattr(self.carlson,name+'_array')(*args)
            self.assertEqual(actual.status,0)
            np.testing.assert_allclose(actual.outputs['value'],getattr(special,name)(*args),rtol=2e-12,atol=3e-13)
            for i in range(len(x)):
                scalar=getattr(self.carlson,name)(*[a[i] for a in args])
                self.assertEqual(scalar.status,0)
                np.testing.assert_equal(scalar.outputs['value'],actual.outputs['value'][i])
            for scale in [1e-100,1e100]:
                result=getattr(self.carlson,name+'_array')(*[a*scale for a in args])
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value']/scale**degree,actual.outputs['value'],
                                           rtol=5e-12,atol=3e-13)
        for name,args in [('elliprc',[[1.,2.],[-2.,-3.]]),
                          ('elliprj',[[0.,1.],[1.,2.],[2.,3.],[-.5,-1.]])]:
            result=getattr(self.carlson,name+'_array')(*args)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(*args),rtol=3e-12,atol=3e-13)
        self.assertTrue(np.isnan(self.carlson.elliprc(1.,0.).outputs['value']))
        self.assertTrue(np.isposinf(self.carlson.elliprf(0.,0.,1.).outputs['value']))
        self.assertEqual(self.carlson.elliprg(0.,0.,0.).outputs['value'],0.)
        self.assertTrue(np.isnan(self.carlson.elliprf(-1.,2.,3.).outputs['value']))

    def test_complex_carlson_values_conjugates_and_domains(self):
        x=np.array([1.+.2j,2.-.3j,1.+1j])
        y=np.array([2.-.4j,3.+.2j,1.-1j])
        z=np.array([3.+.1j,4.-.2j,2.+0j])
        p=np.array([4.+.3j,5.-.1j,2.+.5j])
        for name,args in [('elliprc',[x,y]),('elliprf',[x,y,z]),('elliprd',[x,y,z]),
                          ('elliprg',[x,y,z]),('elliprj',[x,y,z,p])]:
            actual=getattr(self.complex,name+'_array')(*args)
            self.assertEqual(actual.status,0)
            np.testing.assert_allclose(actual.outputs['value'],getattr(special,name)(*args),rtol=3e-11,atol=3e-12)
            conjugates=getattr(self.complex,name+'_array')(*[a.conjugate() for a in args])
            np.testing.assert_allclose(conjugates.outputs['value'],actual.outputs['value'].conjugate(),rtol=3e-12,atol=3e-13)
        for name,args in [('elliprc',[[1.+2j],[-2.+0j]]),
                          ('elliprj',[[1.+1j],[1.-1j],[2.+0j],[2.+.5j]])]:
            result=getattr(self.complex,name+'_array')(*args)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(*args),rtol=3e-11,atol=3e-12)
        for name,args in [('elliprf',[[-1.+0j],[2.+0j],[3.+0j]]),
                          ('elliprj',[[1.+.2j],[2.+.3j],[3.+.4j],[-1.+.5j]])]:
            result=getattr(self.complex,name+'_array')(*args)
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value']).all())
        # Approach the RF cut from either side; exact cut arguments are rejected.
        x=np.array([-1.+1e-5j,-1.-1e-5j])
        actual=self.complex.elliprf_array(x,[2.,2.],[3.,3.])
        np.testing.assert_allclose(actual.outputs['value'],special.elliprf(x,2.,3.),rtol=3e-11,atol=3e-12)

    def test_jacobi_four_outputs_amplitude_periods_and_endpoints(self):
        u=np.array([-20.,-3.,0.,.5,2.,20.]);m=np.array([.5,0.,1.,.3,1.,.5])
        result=self.jacobi.ellipj_array(u,m)
        self.assertEqual(result.status,0)
        for key,ref in zip(['sn','cn','dn','ph'],special.ellipj(u,m)):
            np.testing.assert_allclose(result.outputs[key],ref,rtol=3e-12,atol=3e-12)
        for i in range(len(u)):
            scalar=self.jacobi.ellipj(u[i],m[i])
            self.assertEqual(scalar.status,0)
            for key in ['sn','cn','dn','ph']:np.testing.assert_equal(scalar.outputs[key],result.outputs[key][i])
        sn,cn,dn,ph=[result.outputs[k] for k in ['sn','cn','dn','ph']]
        np.testing.assert_allclose(sn*sn+cn*cn,1.,rtol=3e-13,atol=3e-13)
        np.testing.assert_allclose(dn*dn+m*sn*sn,1.,rtol=3e-13,atol=3e-13)
        mask=m<1
        np.testing.assert_allclose(special.ellipkinc(ph[mask],m[mask]),u[mask],rtol=3e-12,atol=3e-12)
        for args in [(1.,-1.),(1.,2.),(np.nan,.5),(np.inf,.5)]:
            invalid=self.jacobi.ellipj(*args)
            self.assertEqual(invalid.status,0)
            self.assertTrue(all(np.isnan(v) for v in invalid.outputs.values()))
        out={key:np.full(len(u),99.) for key in ['sn','cn','dn','ph']}
        actual=self.jacobi.ellipj_array(u,m,out=out)
        self.assertEqual(actual.status,0)
        for key in out:self.assertIs(out[key],actual.outputs[key])
        with self.assertRaises(ValueError):self.jacobi.ellipj_array(u,m,out={'sn':out['sn'],'cn':out['sn']})

    def test_shapes_empty_aliases_and_supplied_buffers(self):
        for group in [self.legendre,self.carlson,self.complex,self.jacobi]:
            for name,spec in group._specs.items():
                if not spec['dimensions']:continue
                method=getattr(group,name.removeprefix('values_'))
                args=[np.array([1.,2.]) for a in spec['inputs']]
                if group is self.jacobi:args[1]=np.array([.2,.5])
                empty=method(*[[] for a in args])
                self.assertEqual(empty.status,0)
                self.assertTrue(all(v.size==0 for v in empty.outputs.values()))
                key=spec['outputs'][0];dtype=np.complex128 if group is self.complex else np.float64
                out=np.empty(2,dtype=dtype)
                good=method(*args,out={key:out})
                self.assertEqual(good.status,0)
                self.assertIs(good.outputs[key],out)
                with self.assertRaises(ValueError):method(*args,out={key:np.empty(3,dtype=dtype)})
                with self.assertRaises(TypeError):method(*args,out={key:np.empty(2,dtype=np.float32)})
                bad=list(args);bad[0]=np.array([1.])
                if len(args)>1:
                    with self.assertRaises(ValueError):method(*bad)
                with self.assertRaises(ValueError):method(*[a[0] for a in args])
                out.setflags(write=False)
                with self.assertRaises(ValueError):method(*args,out={key:out})
                aliased=list(args);aliased[0]=np.ones(2,dtype=dtype)
                with self.assertRaises(ValueError):method(*aliased,out={key:aliased[0]})

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-elliptic-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_elliptic_values_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-elliptic.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/elliptic_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions(self):
        imports={
          'test_special_legendre_elliptic':'use scifort_legendre_elliptic',
          'test_special_jacobi_elliptic':'use scifort_jacobi_elliptic\nuse scifort_legendre_elliptic, only: ellipk,ellipkinc',
          'test_special_carlson_elliptic':'use scifort_kinds, only: dp\nuse scifort_carlson_elliptic',
          'test_special_complex_carlson_elliptic':'use scifort_kinds, only: dp\nuse scifort_carlson_elliptic'}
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
