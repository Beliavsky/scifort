# SPDX-License-Identifier: MIT
"""Real/complex native SVD/QR interfaces, optional outputs and Python conventions."""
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


class SVDQRTests(unittest.TestCase):
    build_label='svd-qr'
    roots=('src/c_api/generated/quadrature_generated.f90','src/c_api/generated/linalg_generated.f90',
           'src/c_api/generated/matrix_helpers_generated.f90',
           'src/c_api/generated/svd_real_generated.f90','src/c_api/generated/svd_complex_generated.f90',
           'src/c_api/generated/qr_real_generated.f90','src/c_api/generated/qr_complex_generated.f90',
           'src/c_api/generated/qr_real_matrix_generated.f90','src/c_api/generated/qr_complex_matrix_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.svd={False:_generated.Svd_real(cls.library),True:_generated.Svd_complex(cls.library)}
        cls.qr={False:_generated.Qr_real(cls.library),True:_generated.Qr_complex(cls.library)}
        cls.qrm={False:_generated.Qr_real_matrix(cls.library),True:_generated.Qr_complex_matrix(cls.library)}
        cls.legacy=_generated.Linalg(cls.library)
        cls.api=LinearAlgebra(cls.legacy,cls.svd[False],cls.svd[True],cls.qr[False],cls.qr[True],cls.qrm[False],cls.qrm[True])

    @staticmethod
    def matrix(m,n,complex_state=False):
        rng=np.random.default_rng(571+m*17+n)
        a=rng.normal(size=(m,n))
        if complex_state:a=a+1j*rng.normal(size=(m,n))
        return a

    def test_svd_full_economy_reference_and_layouts(self):
        for complex_state in (False,True):
            for m,n in ((1,1),(3,2),(2,5),(4,4),(7,3)):
                a=self.matrix(m,n,complex_state);k=min(m,n)
                for data in (a,np.asfortranarray(a),a[::-1,::-1],a.astype(a.dtype.newbyteorder('>'))):
                    for full in (False,True):
                        u,s,vh=self.api.svd(data,full_matrices=full)
                        self.assertEqual(u.shape,(m,m if full else k))
                        self.assertEqual(vh.shape,(n if full else k,n))
                        np.testing.assert_allclose(s,linalg.svdvals(data),rtol=8e-13,atol=2e-14)
                        np.testing.assert_allclose((u[:,:k]*s)@vh[:k,:],data,rtol=2e-12,atol=2e-12)
                        np.testing.assert_allclose(u.conj().T@u,np.eye(u.shape[1]),atol=2e-12,rtol=0)
                        np.testing.assert_allclose(vh@vh.conj().T,np.eye(vh.shape[0]),atol=2e-12,rtol=0)
                    np.testing.assert_allclose(self.api.svd(data,compute_uv=False),linalg.svdvals(data),rtol=8e-13,atol=2e-14)

    def test_pseudoinverse_rank_cutoffs_and_condition(self):
        for complex_state in (False,True):
            for m,n in ((1,1),(5,3),(3,5),(4,4)):
                a=self.matrix(m,n,complex_state)
                if n>1:a[:,-1]=a[:,0]
                for rtol in (None,0.,1e-4):
                    value,rank=self.api.pinv(a,rtol=rtol,return_rank=True)
                    expected,expected_rank=linalg.pinv(a,rtol=rtol,return_rank=True)
                    # A zero cutoff deliberately retains tiny computed singular values;
                    # their exact value is algorithm dependent for rank-deficient data.
                    if rtol!=0:
                        np.testing.assert_allclose(value,expected,rtol=4e-11,atol=4e-12)
                        self.assertEqual(rank,expected_rank)
                        np.testing.assert_allclose(a@value@a,a,rtol=4e-11,atol=4e-12)
                self.assertEqual(self.api.matrix_rank(a),np.linalg.matrix_rank(a))
            diagonal=np.diag([3.,1.,1e-10]).astype(complex if complex_state else float)
            self.assertEqual(self.api.matrix_rank(diagonal,tol=1e-8),2)
            self.assertEqual(self.api.matrix_rank(diagonal,tol=0),3)
            self.assertAlmostEqual(self.api.cond2(diagonal),3e10,delta=.01)
            self.assertTrue(np.isinf(self.api.cond2(np.zeros((2,2),dtype=diagonal.dtype))))

    def test_diagonal_constructor_empty_and_invalid_shapes(self):
        for m,n in ((0,0),(0,3),(3,0),(3,5),(5,3),(1,1)):
            s=np.arange(min(m,n),dtype=float)-2
            expected=np.zeros((m,n));np.fill_diagonal(expected,s)
            np.testing.assert_array_equal(self.api.diagsvd(s,m,n),expected)
        for args in (([1,2],3,3),([np.inf],1,1),([np.nan],1,1)):
            with self.assertRaises(np.linalg.LinAlgError):self.api.diagsvd(*args)
        with self.assertRaises(ValueError):self.api.diagsvd([],0,-1)

    def test_qr_full_economy_pivoting_and_compact_roundtrips(self):
        for complex_state in (False,True):
            for m,n in ((1,1),(6,3),(3,6),(4,4)):
                a=self.matrix(m,n,complex_state)
                a[:,0]*=.01
                for pivoting in (False,True):
                    factor=self.api.qr_factor(a,pivoting=pivoting)
                    self.assertEqual(factor.af.shape,(m,n));self.assertEqual(factor.tau.shape,(min(m,n),))
                    if not pivoting:self.assertIsNone(factor.pivots)
                    else:np.testing.assert_array_equal(np.sort(factor.pivots),np.arange(n))
                    for mode in ('full','economic'):
                        result=self.api.qr(a,mode=mode,pivoting=pivoting);q,r=result[:2]
                        cols=m if mode=='full' else min(m,n)
                        self.assertEqual(q.shape,(m,cols));self.assertEqual(r.shape,(cols,n))
                        target=a[:,result[2]] if pivoting else a
                        np.testing.assert_allclose(q@r,target,atol=3e-12,rtol=3e-12)
                        np.testing.assert_allclose(q.conj().T@q,np.eye(cols),atol=3e-12,rtol=0)
                        qq,rr=self.api.qr_unpack(factor.af,factor.tau,mode=mode)
                        target=a[:,factor.pivots] if pivoting else a
                        np.testing.assert_allclose(qq@rr,target,atol=3e-12,rtol=3e-12)

    def test_least_squares_real_complex_vector_matrix_and_rank_deficiency(self):
        for complex_state in (False,True):
            for m,n in ((6,3),(3,6),(4,4)):
                for deficient in (False,True):
                    a=self.matrix(m,n,complex_state)
                    if deficient:a[:,-1]=a[:,0]
                    for columns in (None,2,0):
                        b=self.matrix(m,1 if columns is None else columns,complex_state)
                        if columns is None:b=b[:,0]
                        expected=np.linalg.lstsq(a,b,rcond=None)[0]
                        for method in ('auto','svd'):
                            result=self.api.lstsq(a,b,method=method)
                            np.testing.assert_allclose(result.x,expected,rtol=3e-10,atol=3e-11)
                            self.assertEqual(result.rank,np.linalg.matrix_rank(a))
                        result=self.api.svd_lstsq(a,b)
                        np.testing.assert_allclose(result.x,expected,rtol=3e-10,atol=3e-11)
                        if not deficient and m>=n:
                            result=self.api.lstsq(a,b,method='qr')
                            np.testing.assert_allclose(result.x,expected,rtol=3e-10,atol=3e-11)

    def test_compact_qr_solve_and_mixed_rhs_category(self):
        for complex_state in (False,True):
            a=self.matrix(7,3,complex_state)
            for pivoting in (False,True):
                factor=self.api.qr_factor(a,pivoting=pivoting)
                for b in (np.arange(7.),self.matrix(7,2,True),np.empty((7,0))):
                    x,rank=self.api.qr_solve(*factor,b,return_rank=True)
                    np.testing.assert_allclose(x,np.linalg.lstsq(a,b,rcond=None)[0],rtol=3e-11,atol=3e-12)
                    self.assertEqual(rank,3)
            factor=self.api.qr_factor(a,pivoting=True)
            for pivots in ([0,0,2],[0,1],[-1,0,1]):
                with self.assertRaises((ValueError,np.linalg.LinAlgError)):
                    self.api.qr_solve(factor.af,factor.tau,pivots,np.ones(7))

    def test_optional_output_buffers_and_native_status_contracts(self):
        for complex_state in (False,True):
            a=self.matrix(4,3,complex_state);raw=self.qr[complex_state]
            sentinel=np.full(3,-71,dtype=np.intc)
            result=raw.qr_factor(a,want_pivots=0,k=3,out={'pivots':sentinel})
            self.assertEqual(result.status,0);self.assertIsNone(result.outputs['pivots'])
            np.testing.assert_array_equal(sentinel,-71)
            result=raw.qr_factor(a,want_pivots=1,k=3,out={'pivots':sentinel})
            self.assertEqual(result.status,0);self.assertIs(result.outputs['pivots'],sentinel)
            np.testing.assert_array_equal(np.sort(sentinel),[1,2,3])
            sentinel[:]=-71
            result=raw.qr_factor(a,want_pivots=1,k=2,out={'pivots':sentinel})
            self.assertEqual(result.status,1);self.assertIsNone(result.outputs['pivots'])
            np.testing.assert_array_equal(sentinel,-71)
            result=self.svd[complex_state].pinv(a,want_rank=0)
            self.assertEqual(result.status,0);self.assertIsNone(result.outputs['rank'])
            self.assertEqual(self.svd[complex_state].pinv(a,want_rank=1).outputs['rank'],3)

    def test_invalid_parameters_nonfinite_and_legacy_helper_access(self):
        for a in (np.empty((0,3)),np.empty((3,0)),np.full((2,2),np.inf),np.full((2,2),np.nan)):
            for operation in (self.api.svd,self.api.svdvals,self.api.pinv,self.api.matrix_rank,self.api.cond2,self.api.qr):
                with self.assertRaises(np.linalg.LinAlgError):operation(a)
        for operation in (lambda:self.api.pinv(np.eye(2),rtol=-1),
                          lambda:self.api.matrix_rank(np.eye(2),tol=-1),
                          lambda:self.api.svd(np.eye(2),max_sweeps=0)):
            with self.assertRaises(np.linalg.LinAlgError):operation()
        with self.assertRaises(ValueError):self.api.lstsq(np.eye(2),[1,2],method='unknown')
        with self.assertRaises(ValueError):self.api.qr(np.eye(2),mode='raw')
        with self.assertRaises(ValueError):self.api.svd(np.ones(3))
        old=self.api.solve_lower(np.eye(2),[1,2])
        self.assertEqual(old.status,0);np.testing.assert_array_equal(old.outputs['x'],[1,2])
        self.assertIn('solve_lower',dir(self.api))

    def test_concurrent_optional_modes_and_independent_results(self):
        barrier=Barrier(4)
        def work(index):
            a=self.matrix(60,12,index%2==0);b=np.arange(60.)
            barrier.wait(timeout=30)
            u,s,vh=self.api.svd(a,full_matrices=index%3==0)
            np.testing.assert_allclose((u[:,:12]*s)@vh[:12],a,atol=3e-12,rtol=3e-12)
            factor=self.api.qr_factor(a,pivoting=index%3==1)
            value=self.api.qr_solve(*factor,b)
            np.testing.assert_allclose(value,np.linalg.lstsq(a,b,rcond=None)[0],atol=3e-11,rtol=3e-11)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_original_native_programs(self):
        for name in ('test_linalg_svd','test_linalg_svd_full','test_linalg_svd_condition','test_linalg_qr'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('passed',fixture.run([target],cwd=self.folder,env=self.environment).lower())

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/svd_qr_native.f90'
        target=self.folder/'svd-qr-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('SVD/QR native/C exact agreement passed for 27 overloads',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/svd_qr_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-svd-qr.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
