# SPDX-License-Identifier: MIT
"""Legendre and spherical-harmonic C/Python derivative and table contracts."""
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


class LegendreValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_LEGENDRE_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('legendre-checked' if checked else 'legendre-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/bessel_jy.f90','src/special/bessel_order.f90',
                     'src/special/hypergeometric.f90','src/special/associated_legendre.f90']
            groups=['associated_legendre_values','complex_associated_legendre_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'legendre.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_LEGENDRE_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'legendre-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_LEGENDRE_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_legendre_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Associated_legendre_values','Complex_associated_legendre_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.real=module.Associated_legendre_values(cls.library)
        cls.complex=module.Complex_associated_legendre_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_scalar_values_and_derivatives(self):
        for n in (0,1,4,8):
            z=.3
            actual=self.real.legendre_p(n,z)
            self.assertEqual(actual.status,0)
            np.testing.assert_allclose(actual.outputs['value'][0],special.eval_legendre(n,z),rtol=2e-13,atol=2e-14)
            derivatives=self.real.legendre_p_derivatives(n,z,diff_n=3).outputs['values']
            polynomial=np.polynomial.legendre.Legendre.basis(n)
            np.testing.assert_allclose(derivatives,[polynomial.deriv(k)(z) for k in range(4)],rtol=3e-13,atol=2e-13)
            for m in (-2,-1,0,1,2):
                if abs(m)>n:continue
                got=self.real.assoc_legendre_p(n,m,z).outputs['value'][0]
                np.testing.assert_allclose(got,special.lpmv(m,n,z),rtol=3e-13,atol=2e-13)
                for norm in (False,True):
                    values=self.real.assoc_legendre_p_derivatives(n,m,z,diff_n=2,norm=norm).outputs['values']
                    ref=special.assoc_legendre_p(n,m,z,diff_n=2,norm=norm)
                    np.testing.assert_allclose(values,ref,rtol=5e-13,atol=5e-12)
        got=self.real.lpmv(-1,2.5,.2).outputs['value'][0]
        np.testing.assert_allclose(got,special.lpmv(-1,2.5,.2),rtol=4e-13)
        for n in (1,4):
            z=.3+.2j
            got=self.complex.legendre_p(n,[z]).outputs['value'][0]
            np.testing.assert_allclose(got,special.eval_legendre(n,z),rtol=3e-13,atol=2e-14)
            for bc in (2,3):
                a=self.complex.assoc_legendre_p_derivatives(n,1,[z],diff_n=2,branch_cut=bc).outputs['values']
                ref=special.assoc_legendre_p(n,1,z,diff_n=2,branch_cut=bc)
                np.testing.assert_allclose(a,ref,rtol=4e-13,atol=3e-12)

    def test_tables_signed_order_and_derivative_axes(self):
        for api,z in ((self.real,.3),(self.complex,[.3+.2j])):
            table=api.legendre_p_all(5,z,diff_n=2).outputs['values']
            self.assertEqual(table.shape,(3,6))
            for n in range(6):
                np.testing.assert_array_equal(table[:,n],api.legendre_p_derivatives(n,z,diff_n=2).outputs['values'])
            for norm in (False,True):
                table=api.assoc_legendre_p_all(4,3,z,diff_n=2,norm=norm).outputs['values']
                self.assertEqual(table.shape,(3,5,7))
                for n in range(5):
                    for m in range(-3,4):
                        expected=api.assoc_legendre_p_derivatives(n,m,z,diff_n=2,norm=norm).outputs['values']
                        np.testing.assert_allclose(table[:,n,m+3],expected,rtol=3e-14,atol=2e-14)
        table=self.real.sph_legendre_p_all(4,3,.7,diff_n=2).outputs['values']
        for n in range(5):
            for m in range(-3,4):
                expected=self.real.sph_legendre_p_derivatives(n,m,.7,diff_n=2).outputs['values']
                np.testing.assert_allclose(table[:,n,m+3],expected,rtol=2e-14,atol=2e-14)

    def test_harmonics_mixed_derivatives_and_complex_layout(self):
        theta,phi=.7,.4
        table=self.real.sph_harm_y_all(4,3,theta,phi,diff_n=2).outputs['values']
        self.assertEqual(table.shape,(3,3,5,7))
        for n in range(5):
            for m in range(-3,4):
                derivatives=self.real.sph_harm_y_derivatives(n,m,theta,phi,diff_n=2).outputs['values']
                np.testing.assert_allclose(table[:,:,n,m+3],derivatives,rtol=3e-14,atol=3e-14)
                if abs(m)>n:continue
                ref,grad,hess=special.sph_harm_y(n,m,theta,phi,diff_n=2)
                value=self.real.sph_harm_y(n,m,theta,phi).outputs['value'][0]
                np.testing.assert_allclose(value,ref,rtol=3e-13,atol=3e-14)
                np.testing.assert_allclose(derivatives[[0,1,0,2,1,0],[0,0,1,0,1,2]],
                    [ref,grad[0],grad[1],hess[0,0],hess[0,1],hess[1,1]],rtol=4e-13,atol=2e-13)
                self.assertEqual(derivatives[2,1],0)
                np.testing.assert_allclose(self.real.sph_legendre_p(n,m,theta).outputs['value'][0]*np.exp(1j*m*phi),ref,rtol=4e-13,atol=3e-14)
        conjugate=self.real.sph_harm_y_all(4,3,theta,-phi,diff_n=0).outputs['values']
        np.testing.assert_allclose(conjugate[0,0],table[0,0].conj(),rtol=3e-14,atol=3e-14)

    def test_legendre_q_tables(self):
        for api,z,scalar in ((self.real,.3,.3),(self.complex,[.3+.2j],.3+.2j)):
            result=api.lqmn(3,5,z)
            self.assertEqual(result.status,0)
            q,dq=special.lqmn(3,5,scalar)
            np.testing.assert_allclose(result.outputs['qmn'],q,rtol=3e-12,atol=3e-12)
            if isinstance(scalar,complex):
                # SciPy 1.15.3's complex lqmn derivative buffer is unreliable.
                # Differentiate its Q values instead, without using that buffer.
                h=2e-6
                dq=(special.lqmn(3,5,scalar+h)[0]-special.lqmn(3,5,scalar-h)[0])/(2*h)
                np.testing.assert_allclose(result.outputs['qmnd'],dq,rtol=3e-8,atol=3e-8)
            else:
                np.testing.assert_allclose(result.outputs['qmnd'],dq,rtol=3e-12,atol=3e-12)
            sequence=api.lqn(5,z)
            np.testing.assert_array_equal(sequence.outputs['qn'],result.outputs['qmn'][0])
            np.testing.assert_array_equal(sequence.outputs['qnd'],result.outputs['qmnd'][0])

    def test_invalid_requests_native_nan_and_caller_buffers(self):
        for method,args in ((self.real.legendre_p_all,(-1,.3)),(self.real.lqmn,(32767,2,.3)),
                            (self.real.sph_harm_y_all,(2,2,.7,.4))):
            with self.assertRaises(ValueError):method(*args,**({'diff_n':-1} if method==self.real.sph_harm_y_all else {}))
        out=np.full((3,3,5,7),99+0j,order='F')
        result=self.real.sph_harm_y_all(4,3,.7,.4,diff_n=2,out={'values':out})
        self.assertEqual(result.status,0);self.assertIs(result.outputs['values'],out)
        for bad in (np.empty(out.shape,dtype=complex),np.empty(out.shape,order='F'),np.empty((3,3,5,8),dtype=complex,order='F')):
            with self.assertRaises((ValueError,TypeError)):
                self.real.sph_harm_y_all(4,3,.7,.4,diff_n=2,out={'values':bad})
        out.setflags(write=False)
        with self.assertRaises(ValueError):self.real.sph_harm_y_all(4,3,.7,.4,diff_n=2,out={'values':out})
        self.assertEqual(self.complex.legendre_p(2,[.3,.4]).status,1)
        with self.assertRaises(ValueError):self.complex.legendre_p(2,[])
        self.assertTrue(np.isnan(self.real.assoc_legendre_p(2,1,.3,branch_cut=7).outputs['value'][0]))
        self.assertEqual(self.real.assoc_legendre_p_all(2,1,.3,branch_cut=7).status,1)
        self.assertTrue(np.isnan(self.real.legendre_p(2,np.nan).outputs['value'][0]))
        self.assertEqual(self.real.lpmv(1,2**30,.3).status,1)
        self.assertEqual(self.real.legendre_p_derivatives(0,np.inf,diff_n=2).outputs['values'][2],0)
        for z in (-1.,1.):
            np.testing.assert_allclose(self.real.legendre_p(4,z).outputs['value'],1.)

    def test_fortran_c_cpp_clients_and_existing_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        source=ROOT/'test/test_associated_legendre_c_api.f90'
        exe=self.folder/'native-legendre.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,source,*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-legendre.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/associated_legendre_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_associated_legendre','test_special_assoc_legendre_extended',
                     'test_special_legendre_q','test_special_legendre_all'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1);start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+'use scifort_kinds, only: dp\nuse scifort_associated_legendre\n'+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
