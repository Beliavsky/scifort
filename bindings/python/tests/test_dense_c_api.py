# SPDX-License-Identifier: MIT
"""Reusable dense factors, transpose modes and complex scalar determinant transport."""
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
import test_quadrature_c_api as fixture

GROUPS=('dense_real','dense_complex','dense_real_matrix','dense_complex_matrix',
        'det_inv_real','det_inv_complex','lu_real','lu_complex')


class DenseTests(unittest.TestCase):
    build_label='dense-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    @staticmethod
    def matrix(n,complex_state=False,positive=False,seed=7):
        rng=np.random.default_rng(seed+n)
        a=rng.normal(size=(n,n))
        if complex_state:a=a+1j*rng.normal(size=(n,n))
        return a@a.conj().T+np.eye(n) if positive else a+(n+1)*np.eye(n)

    def test_triangular_transpose_unit_diagonal_and_layouts(self):
        for complex_state in (False,True):
            for n in (1,3,7):
                a=self.matrix(n,complex_state)
                for lower in (False,True):
                    for unit in (False,True):
                        data=a.copy()
                        if unit:np.fill_diagonal(data,0)
                        for b in (np.arange(n,dtype=float),np.ones((n,2)),np.empty((n,0)),
                                  np.arange(n,dtype=float)+1j*np.arange(n,dtype=float)):
                            for trans,letter in enumerate('NTC'):
                                expected=(linalg.solve_triangular(data,b,lower=lower,unit_diagonal=unit,trans=trans)
                                          if b.size else np.empty(b.shape,dtype=complex if complex_state else float))
                                for op in (trans,letter,letter.lower()):
                                    value=self.api.solve_triangular(data,b,trans=op,lower=lower,unit_diagonal=unit)
                                    np.testing.assert_allclose(value,expected,atol=3e-12,rtol=3e-12)
                for data in (a[::-1,::-1],a.astype(a.dtype.newbyteorder('>')),np.asfortranarray(a)):
                    b=np.arange(n,dtype=float)
                    ref=np.asarray(data,dtype=data.dtype.newbyteorder('='))
                    np.testing.assert_allclose(self.api.solve_triangular(data,b),linalg.solve_triangular(ref,b),
                                               atol=3e-12,rtol=3e-12)

    def test_lu_factor_reconstruction_pivots_and_reusable_solves(self):
        for complex_state in (False,True):
            for n in (1,3,6):
                a=self.matrix(n,complex_state)
                # Force a nontrivial, unambiguous first row swap.
                a[0,0]=.001;a[-1,0]=n+3
                packed,piv=self.api.lu_factor(a)
                rows=np.arange(n)
                for i,p in enumerate(piv):
                    self.assertTrue(i<=p<n)
                    rows[i],rows[p]=rows[p],rows[i]
                lower=np.tril(packed,-1)+np.eye(n);upper=np.triu(packed)
                np.testing.assert_allclose(lower@upper,a[rows],atol=3e-12,rtol=3e-12)
                for b in (np.arange(n,dtype=float),np.ones((n,2)),np.empty((n,0)),
                          np.arange(n,dtype=float)+1j):
                    for trans in (0,1,2):
                        coefficient=a if trans==0 else a.T if trans==1 else a.conj().T
                        expected=np.linalg.solve(coefficient,b)
                        actual=self.api.lu_solve((packed,piv),b,trans=trans)
                        np.testing.assert_allclose(actual,expected,atol=4e-11,rtol=4e-11)

    def test_cholesky_clean_factors_and_mixed_complex_solves(self):
        for complex_state in (False,True):
            for n in (1,3,6):
                a=self.matrix(n,complex_state,True)
                for lower in (False,True):
                    factor,selected=self.api.cho_factor(a,lower=lower)
                    self.assertEqual(selected,lower)
                    np.testing.assert_array_equal(self.api.cholesky(a,lower=lower),factor)
                    np.testing.assert_array_equal(np.triu(factor,1) if lower else np.tril(factor,-1),0)
                    reconstructed=factor@factor.conj().T if lower else factor.conj().T@factor
                    np.testing.assert_allclose(reconstructed,a,atol=4e-12,rtol=4e-12)
                    np.testing.assert_allclose(factor,linalg.cholesky(a,lower=lower),atol=4e-12,rtol=4e-12)
                    for b in (np.arange(n,dtype=float),np.ones((n,2)),np.empty((n,0)),np.arange(n)+1j):
                        actual=self.api.cho_solve((factor,selected),b)
                        np.testing.assert_allclose(actual,np.linalg.solve(a,b),atol=3e-11,rtol=3e-11)

    def test_determinant_inverse_empty_singular_and_layouts(self):
        for complex_state in (False,True):
            for n in (0,1,3,5):
                a=self.matrix(n,complex_state)
                for data in (a,a[::-1,::-1],np.asfortranarray(a),a.astype(a.dtype.newbyteorder('>'))):
                    expected=np.asarray(data,dtype=data.dtype.newbyteorder('='))
                    determinant=self.api.det(data)
                    self.assertIs(type(determinant),complex if complex_state else float)
                    np.testing.assert_allclose(determinant,np.linalg.det(expected),atol=3e-10,rtol=3e-11)
                    np.testing.assert_allclose(self.api.inv(data),np.linalg.inv(expected),atol=4e-12,rtol=4e-12)
                if n>1:
                    singular=a.copy();singular[-1,:]=singular[0,:]
                    self.assertEqual(self.api.det(singular),0)
                    with self.assertRaises(np.linalg.LinAlgError):self.api.inv(singular)

    def test_complex_scalar_output_buffers_and_native_failure(self):
        raw=self.groups['det_inv_complex'];a=np.diag([2+1j,3-2j])
        out=np.array(-71+4j)
        result=raw.det(a,out={'value':out})
        self.assertEqual(result.status,0)
        self.assertEqual(result.outputs['value'],8-1j);self.assertEqual(out,8-1j)
        bad=a.copy();bad[0,0]=np.nan
        out[()]=-71+4j
        result=raw.det(bad,out={'value':out})
        self.assertNotEqual(result.status,0)
        self.assertEqual(out,-71+4j);self.assertEqual(result.outputs['value'],-71+4j)

    def test_invalid_inputs_and_native_finite_check_semantics(self):
        for a in (np.empty((0,0)),np.ones((2,3)),np.full((2,2),np.nan)):
            for operation in (self.api.lu_factor,self.api.cholesky):
                with self.assertRaises((ValueError,np.linalg.LinAlgError)):operation(a)
        for operation in (self.api.det,self.api.inv):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):operation(np.ones((2,3)))
        with self.assertRaises(np.linalg.LinAlgError):self.api.lu_factor(np.zeros((2,2)))
        with self.assertRaises(np.linalg.LinAlgError):self.api.cholesky(np.diag([-1.,1.]))
        a=np.eye(2);a[1,0]=np.nan
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_triangular(a,[1,2])
        a=np.eye(2);a[0,0]=np.nan
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_triangular(a,[1,2],unit_diagonal=True)
        for trans in (3,'H',True,0.):
            with self.assertRaises((ValueError,TypeError)):self.api.solve_triangular(np.eye(2),[1,2],trans=trans)
        for piv in ([0,0],[0],[0.,1.]):
            with self.assertRaises((ValueError,TypeError)):self.api.lu_solve((np.eye(2),piv),[1,2])

    def test_concurrent_reusable_factors_determinants_and_original_lu(self):
        barrier=Barrier(4)
        def work(index):
            a=self.matrix(12,index%2==0,True,19+index);b=np.arange(12.)
            barrier.wait(timeout=30)
            factor=self.api.lu_factor(a)
            np.testing.assert_allclose(self.api.lu_solve(factor,b),np.linalg.solve(a,b),atol=4e-11,rtol=4e-11)
            chol=self.api.cho_factor(a,lower=index%2==0)
            np.testing.assert_allclose(self.api.cho_solve(chol,b),np.linalg.solve(a,b),atol=4e-11,rtol=4e-11)
            np.testing.assert_allclose(self.api.inv(a),np.linalg.inv(a),atol=4e-11,rtol=4e-11)
            np.testing.assert_allclose(self.api.det(a),np.linalg.det(a),atol=1e-5,rtol=4e-11)
            p,l,u=self.api.lu(a)
            np.testing.assert_allclose(p@l@u,a,atol=4e-11,rtol=4e-11)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_original_native_programs(self):
        for name in ('test_linalg_dense','test_linalg_dense_cholesky','test_linalg_lu_det_inv'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('pass',fixture.run([target],cwd=self.folder,env=self.environment).lower())

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/dense_native.f90';target=self.folder/'dense-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('Dense native/C exact agreement passed for 22 overloads',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/dense_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-dense.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
