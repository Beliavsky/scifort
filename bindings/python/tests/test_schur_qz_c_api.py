# SPDX-License-Identifier: MIT
"""Schur/QZ generated adapters, ordering predicates and copied factor owners."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

GROUPS=('schur_real','schur_real_complex','schur_complex','qz_rr','qz_rc','qz_cr','qz_cc',
        'qz_real','ordqz_rr','ordqz_rc','ordqz_cr','ordqz_cc','ordqz_real',
        'schur_factors_real','schur_factors_complex')


class SchurQZTests(unittest.TestCase):
    build_label='schur-qz-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    def check_schur(self,a,t,z,real=False):
        n=a.shape[0]
        np.testing.assert_allclose(z@t@z.conj().T,a,atol=2e-8,rtol=2e-8)
        np.testing.assert_allclose(z.conj().T@z,np.eye(n),atol=2e-9,rtol=2e-9)
        np.testing.assert_allclose(np.tril(t,-2 if real else -1),0,atol=2e-8)

    def check_qz(self,a,b,aa,bb,q,z,real=False):
        n=a.shape[0]
        np.testing.assert_allclose(q@aa@z.conj().T,a,atol=3e-8,rtol=3e-8)
        np.testing.assert_allclose(q@bb@z.conj().T,b,atol=3e-8,rtol=3e-8)
        for basis in (q,z):
            np.testing.assert_allclose(basis.conj().T@basis,np.eye(n),atol=3e-9,rtol=3e-9)
        np.testing.assert_allclose(np.tril(aa,-2 if real else -1),0,atol=3e-8)
        np.testing.assert_allclose(np.tril(bb,-1),0,atol=3e-8)

    def check_spectrum(self,values,reference):
        # Pair by distance: tiny real roundoff must not reverse conjugate sorting.
        remaining=list(reference)
        self.assertEqual(len(values),len(remaining))
        for value in values:
            index=int(np.argmin(np.abs(np.asarray(remaining)-value)))
            self.assertLess(abs(value-remaining.pop(index)),3e-8)

    def test_schur_real_complex_conversion_layouts_and_empty(self):
        matrices=(np.array([[0.,-1.,.1],[1.,0.,.2],[0.,0.,-2.]]),
                  np.array([[1.,.2],[.1,2.]]),np.empty((0,0)))
        for a in matrices:
            for output in ('real','complex'):
                for data in (a,a.astype('>f8'),a[::-1,::-1]):
                    t,z=self.api.schur(data,output=output)
                    self.check_schur(data,t,z,real=output=='real')
                    if a.size:
                        self.check_spectrum(linalg.eigvals(t),linalg.eigvals(a))
                if output=='real':
                    tc,zc=self.api.rsf2csf(t,z)
                    self.check_schur(a[::-1,::-1],tc,zc)
        a=np.array([[1+.1j,.2],[.1j,-2+.3j]])
        t,z=self.api.schur(a)
        self.check_schur(a,t,z)

    def test_schur_builtin_and_custom_selection(self):
        a=np.diag([-2.,.5,3.])+np.triu(np.ones((3,3)),1)*.02
        for output in ('real','complex'):
            for sort,expected in (('none',0),('lhp',1),('rhp',2),('iuc',1),('ouc',2)):
                t,z,count=self.api.schur(a,output=output,sort=sort)
                self.check_schur(a,t,z,real=output=='real');self.assertEqual(count,expected)
            seen=[]
            def select(value):
                self.assertIs(type(value),complex);seen.append(value);return value.real>1
            t,z,count=self.api.schur(a,output=output,sort=select)
            self.check_schur(a,t,z,real=output=='real');self.assertEqual(count,1)
            self.assertGreater(len(seen),0);self.assertAlmostEqual(t[0,0].real,3.,places=7)

    def test_qz_mixed_categories_methods_and_homogeneous_values(self):
        base=np.array([[-2.,.2],[0.,3.]])
        for ac,bc in ((False,False),(False,True),(True,False),(True,True)):
            a=base.astype(complex)+.1j*np.eye(2) if ac else base
            b=np.diag([1.,2.]).astype(complex)+.03j*np.eye(2) if bc else np.diag([1.,2.])
            for output in ('real','complex'):
                for method in ('auto','iterative','inverse'):
                    if not ac and not bc and output=='real' and method=='inverse':continue
                    info=self.api.qz(a,b,output,method=method,return_info=True)
                    self.check_qz(a,b,info.aa,info.bb,info.q,info.z,real=info.aa.dtype.kind!='c')
                    self.check_spectrum(info.alpha/info.beta,linalg.eigvals(a,b))
        a=np.diag([-1.,2.]);b=np.diag([1.,0.])
        info=self.api.qz(a,b,return_info=True)
        self.check_qz(a,b,info.aa,info.bb,info.q,info.z,real=True)
        self.assertEqual(np.count_nonzero(info.beta==0),1)

    def test_ordered_qz_regions_callbacks_and_real_blocks(self):
        a=np.diag([-2.,.5,3.]);b=np.eye(3)
        for ac,bc in ((False,False),(False,True),(True,False),(True,True)):
            aa=a.astype(complex) if ac else a;bb=b.astype(complex) if bc else b
            for output in ('real','complex'):
                for sort,expected in (('none',0),('lhp',1),('rhp',2),('iuc',1),('ouc',2),
                                      (lambda alpha,beta:(alpha/beta).real>1,1)):
                    info=self.api.ordqz(aa,bb,sort=sort,output=output,return_info=True)
                    self.check_qz(aa,bb,info.aa,info.bb,info.q,info.z,real=info.aa.dtype.kind!='c')
                    self.assertEqual(info.sdim,expected)
        a=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,-2.]])
        info=self.api.ordqz(a,np.eye(3),sort='lhp',return_info=True)
        self.check_qz(a,np.eye(3),info.aa,info.bb,info.q,info.z,real=True)
        self.assertEqual(info.sdim,1)

    def test_factor_reordering_owns_copies_and_real_helpers(self):
        a=np.diag([2.,-3.,.5]);b=np.eye(3)
        for output in ('real','complex'):
            factors=self.api.qz(a,b,output)
            original=[v.copy() for v in factors]
            for sort in ('lhp',lambda alpha,beta:(alpha/beta).real<0):
                ordered=self.api.ordqz_factors(*factors,sort=sort,return_info=True)
                self.check_qz(a,b,ordered.aa,ordered.bb,ordered.q,ordered.z,real=output=='real')
                self.assertEqual(ordered.sdim,1)
                for actual,expected in zip(factors,original):np.testing.assert_array_equal(actual,expected)
            if output=='real':
                self.api.real_qz_check(a,b,*factors)
                alpha,beta=self.api.real_qz_eigenvalues(*factors[:2])
                np.testing.assert_allclose(np.sort_complex(alpha/beta),np.sort_complex(np.diag(a)))
                with self.assertRaises(np.linalg.LinAlgError):self.api.real_qz_check(a+1,b,*factors)

    def test_callback_exceptions_types_and_raw_failure_buffers(self):
        a=np.diag([-1.,2.]);b=np.eye(2)
        class Failure(BaseException):pass
        error=Failure('selector error');calls=[]
        def broken(*values):calls.append(values);raise error
        for invoke in (lambda:self.api.schur(a,sort=broken),
                       lambda:self.api.ordqz(a,b,sort=broken),
                       lambda:self.api.ordqz_factors(a,b,b,b,sort=broken)):
            calls.clear()
            with self.assertRaises(Failure) as caught:invoke()
            self.assertIs(caught.exception,error);self.assertEqual(len(calls),1)
        for bad in (lambda value:1,lambda value:[],lambda value:None):
            with self.assertRaises(TypeError):self.api.schur(a,sort=bad)
        raw=self.groups['schur_real_complex'];out=np.full((2,2),-71+2j,order='F')
        with self.assertRaises(Failure):raw.schur(a,sort='none',selector=broken,out={'t':out})
        np.testing.assert_array_equal(out,-71+2j)

    def test_invalid_shapes_options_nonfinite_limits_and_aliases(self):
        a=np.eye(2)
        with self.assertRaises(ValueError):self.api.schur(a,output='bad')
        with self.assertRaises(ValueError):self.api.schur(a,sort='bad')
        with self.assertRaises(ValueError):self.api.qz(a,a,method='bad')
        with self.assertRaises(ValueError):self.api.qz(a,np.eye(3))
        with self.assertRaises(TypeError):self.api.rsf2csf(a.astype(complex),a)
        for bad in (np.ones((2,3)),np.full((2,2),np.nan),np.eye(41)):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.schur(bad)
        factors=self.api.qz(a,a)
        self.check_qz(a,a,*factors,real=True)
        for output in ('real','complex'):
            factors=self.api.qz(np.empty((0,0)),np.empty((0,0)),output)
            self.assertTrue(all(v.shape==(0,0) for v in factors))

    def test_original_native_programs(self):
        for name in ('test_linalg_schur','test_linalg_real_schur','test_linalg_qz',
                     'test_linalg_real_qz','test_linalg_qz_two_sided','test_linalg_ordqz'):
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                         *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/schur_qz_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('18 methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/schur_qz_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-schur-qz.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
