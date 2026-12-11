# SPDX-License-Identifier: MIT
"""Balancing, alignment, rank-dependent bases and analytic matrix callbacks."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

GROUPS=('balance_real','balance_complex','procrustes_rr','procrustes_rc','procrustes_cr','procrustes_cc',
        'subspaces_real','subspaces_complex','subspace_angles_rr','subspace_angles_rc',
        'subspace_angles_cr','subspace_angles_cc','funm_real_complex','funm_complex','funm_real')


class AnalyticLinalgTests(unittest.TestCase):
    build_label='analytic-linalg-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    def test_balancing_similarity_separate_outputs_and_layout(self):
        for cx in (False,True):
            a=np.array([[1.,1e8,0.],[1e-8,2.,0.],[0.,0.,3.]])
            if cx:a=a.astype(complex)+1j*np.diag([.1,.2,.3])
            for permute in (False,True):
                for scale in (False,True):
                    for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1,::-1]):
                        b,t=self.api.matrix_balance(data,permute,scale)
                        np.testing.assert_allclose(data@t,t@b,atol=3e-8,rtol=3e-12)
                        bs,(factors,perm)=self.api.matrix_balance(data,permute,scale,separate=True)
                        np.testing.assert_array_equal(bs,b)
                        expected=np.eye(3)[:,perm]*factors
                        np.testing.assert_allclose(t,expected,atol=0,rtol=0)
                        self.assertTrue(np.all(factors>0))
                        np.testing.assert_array_equal(np.sort(perm),np.arange(3))
            b,t=self.api.matrix_balance(np.empty((0,0),dtype=complex if cx else float))
            self.assertEqual(b.shape,(0,0));self.assertEqual(t.shape,(0,0))

    def test_procrustes_mixed_categories_reference_and_empty(self):
        rng=np.random.default_rng(792)
        for ac,bc in ((False,False),(False,True),(True,False),(True,True)):
            a=rng.normal(size=(5,3));b=rng.normal(size=(5,3))
            if ac:a=a+1j*rng.normal(size=a.shape)
            if bc:b=b+1j*rng.normal(size=b.shape)
            r,scale=self.api.orthogonal_procrustes(a,b)
            reference,reference_scale=linalg.orthogonal_procrustes(a,b)
            np.testing.assert_allclose(r,reference,atol=4e-10,rtol=4e-10)
            np.testing.assert_allclose(scale,reference_scale,atol=4e-10,rtol=4e-10)
            np.testing.assert_allclose(r.conj().T@r,np.eye(3),atol=4e-10)
        r,scale=self.api.orthogonal_procrustes(np.empty((0,3)),np.empty((0,3)))
        np.testing.assert_array_equal(r,np.eye(3));self.assertEqual(scale,0)
        a=np.eye(3);r,scale=self.api.orthogonal_procrustes(a,a)
        np.testing.assert_allclose(r,a,atol=1e-13);self.assertAlmostEqual(scale,3.)

    def test_subspace_bases_rank_deficiency_wide_empty_and_cutoffs(self):
        rng=np.random.default_rng(72)
        cases=[rng.normal(size=(5,3)),rng.normal(size=(3,5)),
               np.array([[1.,2.,0.],[2.,4.,0.],[0.,0.,0.]]),np.zeros((3,4)),
               np.empty((0,4)),np.empty((4,0))]
        for cx in (False,True):
            for original in cases:
                a=original.astype(complex)*(1+.2j) if cx else original
                rank=np.linalg.matrix_rank(a) if min(a.shape)>0 else 0
                q=self.api.orth(a,return_info=True);z=self.api.null_space(a,return_info=True)
                self.assertEqual(q.dimension,rank);self.assertEqual(z.dimension,a.shape[1]-rank)
                np.testing.assert_allclose(q.basis.conj().T@q.basis,np.eye(rank),atol=3e-10)
                np.testing.assert_allclose(z.basis.conj().T@z.basis,np.eye(z.dimension),atol=3e-10)
                np.testing.assert_allclose(a@z.basis,0,atol=3e-10)
                for actual,reference in ((q.basis,linalg.orth(a)),(z.basis,linalg.null_space(a))):
                    np.testing.assert_allclose(actual@actual.conj().T,reference@reference.conj().T,atol=3e-10)
                self.assertTrue(q.basis.flags.owndata);self.assertTrue(z.basis.flags.owndata)
        a=np.diag([1.,.02,.0001])
        self.assertEqual(self.api.orth(a,rcond=.01).shape,(3,2))
        self.assertEqual(self.api.null_space(a,rcond=.01).shape,(3,1))

    def test_angles_mixed_categories_reference_and_empty(self):
        rng=np.random.default_rng(712)
        for ac,bc in ((False,False),(False,True),(True,False),(True,True)):
            a=rng.normal(size=(5,3));b=rng.normal(size=(5,2))
            if ac:a=a+1j*rng.normal(size=a.shape)
            if bc:b=b+1j*rng.normal(size=b.shape)
            np.testing.assert_allclose(self.api.subspace_angles(a,b),linalg.subspace_angles(a,b),atol=5e-8)
        a=np.eye(3)
        np.testing.assert_allclose(self.api.subspace_angles(a,a),0,atol=3e-10)
        self.assertEqual(self.api.subspace_angles(np.zeros((3,2)),np.ones((3,1))).shape,(0,))
        self.assertEqual(self.api.subspace_angles(np.empty((0,2)),np.empty((0,3))).shape,(0,))

    def test_capacity_queries_padding_and_raw_native_dimensions(self):
        a=np.diag([1.,2.,0.])
        for category in ('real','complex'):
            raw=self.groups['subspaces_'+category]
            data=a.astype(complex) if category=='complex' else a
            r=raw.orth_bounded(data,k=0)
            self.assertEqual(r.status,9);self.assertEqual(r.outputs['count'],2)
            self.assertEqual(r.outputs['q'].shape,(3,0))
            r=raw.orth_bounded(data,k=4)
            self.assertEqual(r.status,0);self.assertEqual(r.outputs['count'],2)
            np.testing.assert_array_equal(r.outputs['q'][:,2:],0)
            r=raw.null_space_bounded(data,k=0)
            self.assertEqual(r.status,9);self.assertEqual(r.outputs['count'],1)
        raw=self.groups['subspace_angles_rr']
        r=raw.subspace_angles_bounded(a,np.eye(3),k=0)
        self.assertEqual(r.status,9);self.assertEqual(r.outputs['count'],2)

    def test_analytic_functions_reference_complex_results_and_zero(self):
        for cx in (False,True):
            a=np.array([[.3,.02],[0.,.7]])
            if cx:a=a+1j*np.diag([.03,.01])
            for func,expected in ((np.exp,linalg.expm(a)),(np.log,linalg.logm(a)),
                                  (lambda z:z*z+1,a@a+np.eye(2))):
                info=self.api.funm(a,func,return_info=True)
                np.testing.assert_allclose(info.x,expected,atol=2e-9,rtol=2e-9)
                self.assertEqual(info.x.dtype,np.complex128)
                self.assertLess(info.commutator_residual,1e-8)
                if not cx:np.testing.assert_allclose(self.api.funm_real(a,func),expected,atol=2e-9)
            np.testing.assert_array_equal(self.api.funm(a,lambda z:1j),1j*np.eye(2))
        calls=[]
        value=self.api.funm(np.zeros((3,3)),lambda z:calls.append(z) or 2j)
        np.testing.assert_array_equal(value,2j*np.eye(3));self.assertEqual(calls,[0j])
        with self.assertRaises(np.linalg.LinAlgError):self.api.funm_real(np.eye(2),lambda z:1j)

    def test_repeated_spectrum_derivatives_and_absence(self):
        a=np.eye(3)+np.diag([.1,.1],1)
        calls=[]
        def derivative(z,order):
            self.assertIs(type(z),complex);self.assertIs(type(order),int)
            calls.append(order);return np.exp(z)
        result=self.api.funm(a,np.exp,derivative=derivative)
        np.testing.assert_allclose(result,linalg.expm(a),atol=2e-9)
        self.assertTrue(calls);self.assertTrue(all(k>=1 for k in calls))
        distinct=np.diag([1.,2.])
        np.testing.assert_array_equal(self.api.funm(distinct,np.exp),
                                      self.api.funm(distinct,np.exp,derivative=None))

    def test_mixed_schur_clusters_checked_taylor_temporary(self):
        a=np.diag([.4,1.3,.4,1.3,.4,1.3,.4])
        for i,j,value in ((0,1,.2),(0,2,.1),(0,6,.17),(1,3,-.3),
                          (2,4,.3),(3,4,-.12),(4,5,.14),(5,6,-.09)):
            a[i,j]=value
        def derivative(z,order):return 2*z if order==1 else 2. if order==2 else 0.
        for data in (a,a.astype(complex)+.01j*np.eye(7)):
            value=self.api.funm(data,lambda z:z*z,derivative=derivative)
            np.testing.assert_allclose(value,data@data,atol=2e-11,rtol=2e-11)
        np.testing.assert_allclose(self.api.funm_real(a,lambda z:z*z,derivative=derivative),
                                   a@a,atol=2e-11,rtol=2e-11)

    def test_invalid_options_shapes_and_callback_failure_buffers(self):
        a=np.eye(2)
        for name in ('orth','null_space'):
            for options in ({'rcond':-1.},{'rcond':np.nan},{'max_sweeps':0}):
                with self.assertRaises(np.linalg.LinAlgError):getattr(self.api,name)(a,**options)
        with self.assertRaises(ValueError):self.api.subspace_angles(a,np.eye(3))
        with self.assertRaises(ValueError):self.api.orthogonal_procrustes(a,np.eye(3))
        with self.assertRaises(TypeError):self.api.funm_real(a.astype(complex),np.exp)
        for bad in (np.empty((0,0)),np.eye(41),np.full((2,2),np.nan)):
            with self.assertRaises(np.linalg.LinAlgError):self.api.funm(bad,np.exp)
        for options in ({'separation_tol':0.},{'separation_tol':.1},{'taylor_max_order':0},
                        {'taylor_max_order':129}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.funm(a,np.exp,**options)
        class Failure(BaseException):pass
        error=Failure('analytic callback');events=[]
        def broken(z):events.append(z);raise error
        out=np.full((2,2),-71+2j,order='F')
        with self.assertRaises(Failure) as caught:
            self.groups['funm_real_complex'].funm(a,broken,out={'x':out})
        self.assertIs(caught.exception,error);self.assertEqual(len(events),1)
        np.testing.assert_array_equal(out,-71+2j)
        with self.assertRaises(TypeError):self.api.funm(a,lambda z:[])

    def test_original_native_programs(self):
        for name in ('test_linalg_balance','test_linalg_procrustes','test_linalg_subspaces','test_linalg_funm'):
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                         *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/analytic_linalg_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('17 methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/analytic_linalg_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-analytic.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
