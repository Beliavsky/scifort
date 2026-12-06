# SPDX-License-Identifier: MIT
"""Orthogonal polynomial integer arrays, parameters, normalizations and complex values."""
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


class PolynomialValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_POLYNOMIAL_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('polynomial-checked' if checked else 'polynomial-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/orthogonal_polynomials.f90']
            groups=['polynomial_values','complex_polynomial_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'polynomial.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_POLYNOMIAL_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'polynomial-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_POLYNOMIAL_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_polynomial_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Polynomial_values','Complex_polynomial_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.real=module.Polynomial_values(cls.library)
        cls.complex=module.Complex_polynomial_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))





    @staticmethod
    def inputs(spec, complex_x=False):
        n=np.array([0,1,4,7,12],dtype=np.intc)
        x=np.array([-.7,-.3,.2,.5,.9])
        if complex_x:x=x+np.array([.2j,-.3j,.4j,-.2j,.1j])
        data=dict(n=n,x=x,alpha=np.array([.2,.4,.7,1.,1.2]),beta=np.array([.3,.5,.8,1.1,1.4]),
                  p=np.array([2.5,3.,3.5,4.,4.5]),q=np.array([1.2,1.4,1.6,1.8,2.]),k=.6)
        return [data[a] for a in spec['inputs']]

    def test_all_real_families_scalar_bulk_and_scipy(self):
        for name,spec in self.real._specs.items():
            if not name.endswith('_array'):continue
            method=name.removeprefix('values_');native=method.removesuffix('_array')
            args=self.inputs(spec)
            actual=getattr(self.real,method)(*args)
            self.assertEqual(actual.status,0)
            reference=getattr(special,native)(*args)
            np.testing.assert_allclose(actual.outputs['value'],reference,rtol=5e-12,atol=3e-12,err_msg=native)
            for i in range(5):
                scalar=getattr(self.real,native)(*[a if np.ndim(a)==0 else a[i] for a in args])
                self.assertEqual(scalar.status,0)
                np.testing.assert_equal(scalar.outputs['value'],actual.outputs['value'][i])

    def test_all_supported_complex_families_and_conjugates(self):
        for name,spec in self.complex._specs.items():
            method=name.removeprefix('values_');native=method.removesuffix('_array')
            args=self.inputs(spec,complex_x=True)
            actual=getattr(self.complex,method)(*args)
            self.assertEqual(actual.status,0)
            np.testing.assert_allclose(actual.outputs['value'],getattr(special,native)(*args),
                                       rtol=3e-10,atol=3e-11,err_msg=native)
            conjugate_args=[a.conjugate() if param=='x' else a for param,a in zip(spec['inputs'],args)]
            conjugate=getattr(self.complex,method)(*conjugate_args)
            np.testing.assert_allclose(conjugate.outputs['value'],actual.outputs['value'].conjugate(),rtol=3e-13,atol=3e-13)
            real_args=self.inputs(spec)
            complex_real_axis=getattr(self.complex,method)(*real_args)
            real=getattr(self.real,method)(*real_args)
            np.testing.assert_equal(complex_real_axis.outputs['value'].real,real.outputs['value'])
            np.testing.assert_equal(complex_real_axis.outputs['value'].imag,0.)
        self.assertNotIn('values_eval_hermite_array',self.complex._specs)
        self.assertNotIn('values_eval_hermitenorm_array',self.complex._specs)

    def test_normalizations_shifted_families_and_assoc_defaults(self):
        n=np.arange(13,dtype=np.intc);x=np.linspace(-.8,.8,len(n));shift=np.linspace(.1,.9,len(n))
        value=lambda name,*args:getattr(self.real,name+'_array')(*args).outputs['value']
        np.testing.assert_allclose(value('eval_legendre',n,x),value('eval_jacobi',n,np.zeros(len(n)),np.zeros(len(n)),x),rtol=3e-12,atol=3e-13)
        np.testing.assert_allclose(value('eval_legendre',n,x),value('eval_gegenbauer',n,np.full(len(n),.5),x),rtol=3e-12,atol=3e-13)
        np.testing.assert_allclose(value('eval_chebyu',n,x),value('eval_gegenbauer',n,np.ones(len(n)),x),rtol=3e-12,atol=3e-13)
        np.testing.assert_allclose(value('eval_chebyt',n,x),np.cos(n*np.arccos(x)),rtol=3e-12,atol=3e-13)
        np.testing.assert_equal(value('eval_chebyc',n,x),2*value('eval_chebyt',n,x/2))
        np.testing.assert_equal(value('eval_chebys',n,x),value('eval_chebyu',n,x/2))
        for shifted,ordinary in [('eval_sh_legendre','eval_legendre'),('eval_sh_chebyt','eval_chebyt'),('eval_sh_chebyu','eval_chebyu')]:
            np.testing.assert_equal(value(shifted,n,shift),value(ordinary,n,2*shift-1))
        hermite=value('eval_hermite',n,x)
        np.testing.assert_allclose(hermite,2.**(n/2)*value('eval_hermitenorm',n,np.sqrt(2)*x),rtol=3e-12,atol=3e-10)
        for group in [self.real,self.complex]:
            arg=x if group is self.real else x+.2j
            default=group.assoc_laguerre_array(arg,n)
            explicit=group.assoc_laguerre_array(arg,n,0.)
            np.testing.assert_equal(default.outputs['value'],explicit.outputs['value'])
            expected=group.eval_genlaguerre_array(n,np.full(len(n),.6),arg)
            actual=group.assoc_laguerre_array(arg,n,.6)
            np.testing.assert_equal(actual.outputs['value'],expected.outputs['value'])
        for native in ['eval_legendre','eval_hermite','eval_hermitenorm','eval_chebyt','eval_chebyu','eval_chebys']:
            self.assertEqual(getattr(self.real,native)(0,.3).outputs['value'],1.)
        self.assertEqual(self.real.eval_chebyc(0,.3).outputs['value'],2.)

    def test_invalid_degrees_parameters_nonfinite_and_guards(self):
        for group in [self.real,self.complex]:
            for name,spec in group._specs.items():
                if not name.endswith('_array'):continue
                method=getattr(group,name.removeprefix('values_'));args=self.inputs(spec,complex_x=group is self.complex)
                nindex=spec['inputs'].index('n');xindex=spec['inputs'].index('x')
                negative=list(args);negative[nindex]=np.full(5,-1,dtype=np.intc)
                result=method(*negative)
                self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value']).all())
                for bad in [np.nan,np.inf,-np.inf]:
                    badargs=list(args);badargs[xindex]=np.full(5,bad,dtype=complex if group is self.complex else float)
                    result=method(*badargs)
                    self.assertEqual(result.status,0)
                    self.assertTrue(np.isnan(result.outputs['value']).all())
                guarded=list(args);guarded[nindex]=np.full(5,1073741824,dtype=np.intc)
                out=np.full(5,99.,dtype=complex if group is self.complex else float)
                with self.assertRaises(ValueError):method(*guarded,out={'value':out})
                np.testing.assert_equal(out,99.)
                fractional=list(args);fractional[nindex]=np.full(5,1.5)
                with self.assertRaises((TypeError,ValueError)):method(*fractional)
            for method,args in [('eval_jacobi_array',([1],[-1.],[.2],[.3])),
                                ('eval_genlaguerre_array',([1],[-1.],[.3])),
                                ('eval_gegenbauer_array',([1],[-.5],[.3])),
                                ('eval_sh_jacobi_array',([1],[1.],[0.],[.3])),
                                ('eval_sh_jacobi_array',([1],[1.],[2.],[.3]))]:
                result=getattr(group,method)(*args)
                self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value']).all())
            result=group.assoc_laguerre_array([.3],[1],-1.)
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value']).all())

    def test_shapes_empty_arrays_and_supplied_buffers(self):
        for group in [self.real,self.complex]:
            for name,spec in group._specs.items():
                if not spec['dimensions']:continue
                method=getattr(group,name.removeprefix('values_'));args=self.inputs(spec,complex_x=group is self.complex)
                empty=[a if spec['metadata'][param]['rank']==0 else np.empty(0,dtype=np.intc if param=='n' else float)
                       for param,a in zip(spec['inputs'],args)]
                result=method(*empty)
                self.assertEqual(result.status,0)
                self.assertEqual(result.outputs['value'].size,0)
                dtype=complex if group is self.complex else float;out=np.empty(5,dtype=dtype)
                good=method(*args,out={'value':out})
                self.assertEqual(good.status,0)
                self.assertIs(good.outputs['value'],out)
                with self.assertRaises(ValueError):method(*args,out={'value':np.empty(4,dtype=dtype)})
                with self.assertRaises(TypeError):method(*args,out={'value':np.empty(5,dtype=np.float32)})
                wrong=list(args);wrong[spec['inputs'].index('n')]=np.array([1],dtype=np.intc)
                with self.assertRaises(ValueError):method(*wrong)
                out.setflags(write=False)
                with self.assertRaises(ValueError):method(*args,out={'value':out})
                aliased=list(args);i=spec['inputs'].index('x');aliased[i]=np.ones(5,dtype=dtype)
                with self.assertRaises(ValueError):method(*aliased,out={'value':aliased[i]})
        with self.assertRaises(ValueError):self.real.eval_legendre_array(1,[.3,.4])
        with self.assertRaises(ValueError):self.real.assoc_laguerre_array([.3],[1],k=[0.])

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        native=self.folder/'native-polynomial-client.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_polynomial_values_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():self.fail(f'{compiler} required')
            client=self.folder/(compiler.replace('+','p')+'-polynomial.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/polynomial_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))

    def test_existing_native_regressions(self):
        name='test_special_orthogonal_polynomials'
        source=(ROOT/'test'/f'{name}.f90').read_text();lines=source.splitlines(keepends=True)
        starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
        self.assertEqual(len(starts),1);start=finish=starts[0]
        while lines[finish].rstrip().endswith('&'):finish+=1
        source=''.join(lines[:start])+'use scifort_kinds, only: dp\nuse scifort_orthogonal_polynomials\n'+''.join(lines[finish+1:])
        copy=self.folder/(name+'_direct.f90');copy.write_text(source)
        exe=self.folder/(name+'.exe');includes=[x for p in self.includes for x in ('-I',str(p))]
        run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
        run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
