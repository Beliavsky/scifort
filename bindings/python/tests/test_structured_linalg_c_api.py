# SPDX-License-Identifier: MIT
"""Toeplitz and selected tridiagonal/banded spectra through generated interfaces."""
import os
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
from test_banded_c_api import pack
import test_quadrature_c_api as fixture

GROUPS=tuple('toeplitz_'+cat+suffix for cat in ('rr','rc','cr','cc') for suffix in ('','_matrix'))+(
    'tridiagonal_eigen','banded_eigen_real','banded_eigen_complex')


class StructuredTests(unittest.TestCase):
    build_label='structured-linalg-interface'
    roots=('src/c_api/generated/quadrature_generated.f90','src/linalg_dense_eigen.f90')+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    def test_toeplitz_rectangular_default_rows_empty_and_layouts(self):
        for n in (0,1,4):
            for cx in (False,True):
                c=np.arange(n,dtype=float)+2
                if cx:c=c+.2j*np.arange(n)
                for column in (c,c.astype(c.dtype.newbyteorder('>')),np.repeat(c,2)[::2]):
                    np.testing.assert_array_equal(self.api.toeplitz(column),linalg.toeplitz(c))
                    for m in (0,1,3,5):
                        for row_cx in (False,True):
                            row=np.arange(m,dtype=float)+9
                            if row_cx:row=row+.1j*np.arange(m)
                            np.testing.assert_array_equal(self.api.toeplitz(column,row),linalg.toeplitz(c,row))

    def test_toeplitz_solutions_all_native_categories_and_fallback(self):
        for column_cx in (False,True):
            for rhs_cx in (False,True):
                for n in (0,1,5):
                    c=np.exp(-np.arange(n,dtype=float))
                    if n:c[0]=4
                    if column_cx:c=c+.1j*np.arange(n)
                    for explicit in (False,True):
                        r=c[::-1].copy()
                        if n:r[0]=99
                        matrix=linalg.toeplitz(c,r) if explicit else linalg.toeplitz(c)
                        for b in (np.arange(n,dtype=float),np.ones((n,2)),np.empty((n,0))):
                            if rhs_cx:b=b+.2j
                            info=self.api.solve_toeplitz((c,r) if explicit else c,b,return_info=True)
                            self.assertIsInstance(info.used_dense,bool)
                            expected=np.linalg.solve(matrix,b)
                            np.testing.assert_allclose(info.x,expected,atol=5e-12,rtol=5e-12)
                            np.testing.assert_array_equal(self.api.solve_toeplitz((c,r) if explicit else c,b),info.x)
                            if n and b.size:
                                np.testing.assert_allclose(info.x,linalg.solve_toeplitz((c,r) if explicit else c,b),
                                                           atol=5e-12,rtol=5e-12)
        for cx in (False,True):
            c=np.array([0.,1.],dtype=complex if cx else float)
            info=self.api.solve_toeplitz(c,[2.,3.],return_info=True)
            self.assertIs(info.used_dense,True);np.testing.assert_array_equal(info.x,[3,2])
            # Failure metadata remains available in the raw result.
            group=self.groups['toeplitz_cc' if cx else 'toeplitz_rr']
            out=group.solve_toeplitz(np.zeros(2,dtype=c.dtype),np.ones(2))
            self.assertNotEqual(out.status,0);self.assertIs(out.outputs['used_dense'],False)
            out=group.solve_toeplitz(np.array([0.,1.,0.],dtype=c.dtype),np.ones(3),
                                     np.zeros(3,dtype=c.dtype))
            self.assertNotEqual(out.status,0);self.assertIs(out.outputs['used_dense'],True)

    @staticmethod
    def assert_eigenpairs(a,w,z):
        np.testing.assert_allclose(a@z,z*w,atol=3e-10,rtol=3e-10)
        np.testing.assert_allclose(z.conj().T@z,np.eye(w.size),atol=4e-10,rtol=4e-10)

    def test_tridiagonal_full_and_selected_eigenvectors(self):
        for n in (0,1,7):
            d=np.arange(n,dtype=float)+2;e=np.full(max(0,n-1),.2)
            a=np.diag(d)+np.diag(e,1)+np.diag(e,-1) if n else np.empty((0,0))
            reference=np.linalg.eigvalsh(a)
            selections=[('a',None,reference)]
            if n:
                lo=n//3;hi=min(n-1,lo+2)
                selections += [('i',(lo,hi),reference[lo:hi+1]),
                               ('v',(-np.inf,2.5),reference[reference<=2.5]),
                               ('v',(-10.,-9.),np.empty(0))]
            for select,limits,expected in selections:
                for method in ('auto','inverse','ql'):
                    w,z=self.api.eigh_tridiagonal(d,e,select=select,select_range=limits,eigenvector_method=method)
                    np.testing.assert_allclose(w,expected,atol=3e-11,rtol=3e-11)
                    self.assert_eigenpairs(a,w,z)
                for operation in (self.api.eigvalsh_tridiagonal,
                                  lambda d,e,**kw:self.api.eigh_tridiagonal(d,e,eigvals_only=True,**kw)):
                    np.testing.assert_allclose(operation(d,e,select=select,select_range=limits),expected,
                                               atol=3e-11,rtol=3e-11)
        d=np.array([2.,2.,2.,3.,4.]);e=np.zeros(4)
        w,z=self.api.eigh_tridiagonal(d,e,select='i',select_range=(0,2))
        self.assert_eigenpairs(np.diag(d),w,z)

    def test_banded_full_and_selected_methods_and_layouts(self):
        for cx in (False,True):
            for n,bw in ((1,0),(6,1),(7,3)):
                a=np.diag(np.arange(n,dtype=float)+3)
                if cx:a=a.astype(complex)
                for k in range(1,bw+1):
                    off=np.full(n-k,.15/k+(.04j if cx else 0))
                    a+=np.diag(off,k)+np.diag(off.conj(),-k)
                reference=np.linalg.eigvalsh(a)
                for lower in (False,True):
                    ab=pack(a,bw,0) if lower else pack(a,0,bw)
                    for data in (ab,ab.astype(ab.dtype.newbyteorder('>'))):
                        selections=[('a',None,reference),('i',(0,min(2,n-1)),reference[:min(3,n)]),
                                    ('v',(-np.inf,3.5),reference[reference<=3.5]),('v',(-5.,-4.),np.empty(0))]
                        for select,limits,expected in selections:
                            for method in ('auto','inverse','bulge','dense'):
                                w,z=self.api.eig_banded(data,lower=lower,select=select,select_range=limits,method=method)
                                np.testing.assert_allclose(w,expected,atol=4e-10,rtol=4e-10)
                                self.assert_eigenpairs(a,w,z)
                                np.testing.assert_allclose(self.api.eig_banded(data,lower=lower,eigvals_only=True,
                                    select=select,select_range=limits,method=method),expected,atol=4e-10,rtol=4e-10)
                            for method in ('auto','sturm','bulge','dense'):
                                np.testing.assert_allclose(self.api.eigvals_banded(data,lower=lower,select=select,
                                    select_range=limits,method=method),expected,atol=4e-10,rtol=4e-10)
                        np.testing.assert_allclose(self.api.eigvals_banded(data,lower=lower),
                                                   linalg.eigvals_banded(ab,lower=lower),atol=4e-10,rtol=4e-10)

    def test_raw_spectrum_capacity_metadata_and_absent_vectors(self):
        for name in ('tridiagonal_eigen','banded_eigen_real','banded_eigen_complex'):
            raw=self.groups[name];tri=name=='tridiagonal_eigen';cx='complex' in name
            args=(np.array([1.,2.,3.,4.]),np.zeros(3)) if tri else (np.array([[1.,2.,3.,4.]],dtype=complex if cx else float),)
            method=raw.eigh_tridiagonal if tri else raw.eig_banded
            w=np.full(1,-71.)
            result=method(*args,subset_by_index=[1,3],k=1,j=1,out={'w':w})
            self.assertNotEqual(result.status,0);self.assertEqual(result.outputs['num_selected'],3)
            self.assertIsNone(result.outputs['z'])
            result=method(*args,subset_by_value=[1.,3.],want_z=0,k=4,j=0)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['num_selected'],2)
            self.assertIsNone(result.outputs['z']);np.testing.assert_array_equal(result.outputs['w'][:2],[2,3])
            # Independent vector capacity can fail after values have been located.
            result=method(*args,subset_by_index=[1,3],k=3,j=1)
            self.assertNotEqual(result.status,0);self.assertEqual(result.outputs['num_selected'],3)

    def test_invalid_inputs_and_finite_semantics(self):
        with self.assertRaises(np.linalg.LinAlgError):self.api.toeplitz([1,2],[np.nan,3])
        with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.solve_toeplitz([1,2],np.ones(3))
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_toeplitz([0,0],np.ones(2))
        with self.assertRaises(np.linalg.LinAlgError):self.api.eigh_tridiagonal([1,2],[])
        with self.assertRaises(TypeError):self.api.eigh_tridiagonal([1+1j],[])
        with self.assertRaises(np.linalg.LinAlgError):self.api.eigh_tridiagonal([np.nan],[])
        for select,limits in (('z',None),('i',(0,2)),('i',(0.,1.)),('v',(2,1)),('v',(np.nan,2))):
            with self.assertRaises((TypeError,ValueError)):
                self.api.eigh_tridiagonal([1,2],[.2],select=select,select_range=limits)
        for kwargs in ({'max_iterations':0},{'tol':-1.},{'tol':np.inf}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.eigh_tridiagonal([1,2],[.2],**kwargs)
        with self.assertRaises(ValueError):self.api.eig_banded([[1,2]],method='sturm')
        with self.assertRaises(ValueError):self.api.eigvals_banded([[1,2]],method='inverse')
        with self.assertRaises(np.linalg.LinAlgError):self.api.eig_banded(np.empty((0,2)))

    def test_empty_banded_spectra(self):
        for cx in (False,True):
            empty=np.empty((1,0),dtype=complex if cx else float)
            for lower in (False,True):
                for method in ('auto','inverse','dense','bulge'):
                    w,z=self.api.eig_banded(empty,lower=lower,method=method)
                    self.assertEqual(w.shape,(0,));self.assertEqual(z.shape,(0,0))
                for method in ('auto','sturm','dense','bulge'):
                    for kwargs in ({},{'select':'v','select_range':(-1.,1.)}):
                        result=self.api.eigvals_banded(empty,lower=lower,method=method,**kwargs)
                        self.assertEqual(result.shape,(0,))

    def test_toeplitz_concurrent_bordered_and_dense_fallback(self):
        barrier=Barrier(4)
        def work(index):
            c=np.array([0.,1.]) if index%2 else np.array([3.,.2,.1])
            if index%3==0:c=c.astype(complex)
            b=np.arange(c.size,dtype=float)+.1j
            barrier.wait(timeout=30)
            result=self.api.solve_toeplitz(c,b,return_info=True)
            np.testing.assert_allclose(result.x,np.linalg.solve(linalg.toeplitz(c),b),atol=3e-13,rtol=3e-13)
            self.assertEqual(result.used_dense,index%2==1)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_original_native_and_dependent_programs(self):
        names=('test_linalg_toeplitz','test_linalg_banded_auto','test_linalg_banded_bulge',
               'test_linalg_banded_eigen','test_linalg_banded_full_inverse','test_linalg_banded_sturm',
               'test_linalg_banded_vectors','test_linalg_tridiagonal_selection','test_linalg_tridiagonal_vectors',
               'test_linalg_dense_eigen')
        for name in names:
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structured_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('16 overloads',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structured_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-structured.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
