# SPDX-License-Identifier: MIT
"""Native rectangular LU and ordinary/generalized eigenvalue interfaces."""
import itertools
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scipy.optimize import linear_sum_assignment
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


GROUPS=('lu_real','lu_complex','eig_real','eig_complex','generalized_eig_rr',
        'generalized_eig_rc','generalized_eig_cr','generalized_eig_cc')


class LUEigenTests(unittest.TestCase):
    build_label='lu-eigen'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={name:getattr(_generated,name[0].upper()+name[1:])(cls.library) for name in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    def assert_spectrum(self,actual,expected):
        self.assertEqual(actual.shape,expected.shape)
        if not actual.size:return
        rows,cols=linear_sum_assignment(abs(actual[:,None]-expected[None,:]))
        np.testing.assert_allclose(actual[rows],expected[cols],atol=2e-9,rtol=2e-9)

    def test_rectangular_lu_modes_layouts_empty_and_singular(self):
        for complex_state in (False,True):
            for m,n in ((0,0),(0,3),(3,0),(1,1),(5,3),(3,5),(4,4)):
                rng=np.random.default_rng(13+m+n)
                a=rng.normal(size=(m,n))
                if complex_state:a=a+1j*rng.normal(size=(m,n))
                if m and n>1:a[:,-1]=a[:,0]
                for data in (a,np.asfortranarray(a),a[::-1,::-1],a.astype(a.dtype.newbyteorder('>'))):
                    p,l,u=self.api.lu(data)
                    self.assertEqual(p.shape,(m,m));self.assertEqual(l.shape,(m,min(m,n)))
                    self.assertEqual(u.shape,(min(m,n),n))
                    np.testing.assert_allclose(p@l@u,data,atol=2e-12,rtol=2e-12)
                    indices,l,u=self.api.lu(data,p_indices=True)
                    np.testing.assert_array_equal(np.sort(indices),np.arange(m))
                    np.testing.assert_allclose(l[indices]@u,data,atol=2e-12,rtol=2e-12)
                    pl,u=self.api.lu(data,permute_l=True,p_indices=True)
                    np.testing.assert_allclose(pl@u,data,atol=2e-12,rtol=2e-12)
                    if m and n:
                        # SciPy 1.15's LU Cython path needs native byte order.
                        reference=data.astype(data.dtype.newbyteorder('='),copy=False)
                        ep,el,eu=linalg.lu(reference)
                        # Singular/tied pivots can give different valid factors.
                        np.testing.assert_allclose(p@l@u,ep@el@eu,atol=2e-12,rtol=2e-12)
                        np.testing.assert_allclose(np.diag(l),np.ones(min(m,n)),atol=0,rtol=0)
                        np.testing.assert_array_equal(np.tril(u,-1),0)

    def test_ordinary_spectrum_left_right_selection_and_residuals(self):
        for complex_state in (False,True):
            for a in (np.empty((0,0)),np.array([[2.]]),np.array([[1.,-2.,0.],[2.,1.,0.],[.3,.4,4.]])):
                if complex_state:a=a.astype(complex)+np.eye(a.shape[0])*.2j
                expected=linalg.eigvals(a)
                self.assert_spectrum(self.api.eigvals(a),expected)
                for left,right in itertools.product((False,True),repeat=2):
                    result=self.api.eig(a,left=left,right=right)
                    w=result[0] if left or right else result
                    self.assert_spectrum(w,expected)
                    if left:
                        vl=result[1]
                        np.testing.assert_allclose(a.conj().T@vl,vl*w.conj(),atol=2e-8,rtol=2e-8)
                        np.testing.assert_allclose(np.linalg.norm(vl,axis=0),np.ones(w.size),atol=2e-12)
                    if right:
                        vr=result[-1]
                        np.testing.assert_allclose(a@vr,vr*w,atol=2e-8,rtol=2e-8)
                        np.testing.assert_allclose(np.linalg.norm(vr,axis=0),np.ones(w.size),atol=2e-12)
                homogeneous=self.api.eigvals(a,homogeneous_eigvals=True)
                self.assertEqual(homogeneous.shape,(2,a.shape[0]))
                np.testing.assert_array_equal(homogeneous[1],1)

    def test_generalized_all_input_categories_and_optional_outputs(self):
        for categories in ('rr','rc','cr','cc'):
            a=np.array([[1.,.2,0.],[0.,3.,.4],[0.,0.,5.]])
            b=np.diag([2.,1.,4.])
            if categories[0]=='c':a=a+np.eye(3)*.1j
            if categories[1]=='c':b=b+np.eye(3)*.2j
            raw=self.groups['generalized_eig_'+categories]
            for flags in itertools.product((0,1),repeat=4):
                options=dict(zip(('want_vr','want_vl','want_alpha','want_beta'),flags))
                result=raw.eig(a,b,**options)
                self.assertEqual(result.status,0)
                self.assert_spectrum(result.outputs['w'],linalg.eigvals(a,b))
                for arg,flag in zip(('vr','vl','alpha','beta'),flags):
                    self.assertEqual(result.outputs[arg] is None,not flag)
            for method in ('auto','iterative','inverse'):
                w,vl,vr=self.api.eig(a,b,left=True,homogeneous_eigvals=True,method=method)
                np.testing.assert_allclose((a@vr)*w[1],(b@vr)*w[0],atol=2e-10,rtol=2e-10)
                np.testing.assert_allclose((a.conj().T@vl)*w[1].conj(),
                                           (b.conj().T@vl)*w[0].conj(),atol=2e-10,rtol=2e-10)
                self.assert_spectrum(w[0]/w[1],linalg.eigvals(a,b))
                self.assert_spectrum(self.api.eigvals(a,b,method=method),linalg.eigvals(a,b))

    def test_generalized_nontriangular_qz_and_infinite_eigenvalues(self):
        a=np.array([[1.,-2.],[2.,1.]])
        b=np.diag([2.,1.])
        for method in ('auto','iterative','inverse'):
            w,vr=self.api.eig(a,b,method=method)
            self.assert_spectrum(w,linalg.eigvals(a,b))
            np.testing.assert_allclose(a@vr,(b@vr)*w,atol=2e-8,rtol=2e-8)
        a=np.diag([2.,3.]);b=np.diag([1.,0.])
        w,vr=self.api.eig(a,b,homogeneous_eigvals=True)
        self.assertEqual(np.count_nonzero(w[1]==0),1)
        np.testing.assert_allclose((a@vr)*w[1],(b@vr)*w[0],atol=1e-12)
        self.assertTrue(np.isinf(self.api.eigvals(a,b)).any())
        for categories in ('rr','rc','cr','cc'):
            aa=np.empty((0,0),complex if categories[0]=='c' else float)
            bb=np.empty((0,0),complex if categories[1]=='c' else float)
            self.assertEqual(self.api.eigvals(aa,bb).shape,(0,))

    def test_invalid_geometry_nonfinite_and_optional_output_canaries(self):
        for data in (np.ones((2,3)),np.eye(41),np.full((2,2),np.inf),np.full((2,2),np.nan)):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.eig(data)
        for categories in ('rr','rc','cr','cc'):
            raw=self.groups['generalized_eig_'+categories]
            a=np.eye(2,dtype=complex if categories[0]=='c' else float)
            b=np.zeros((2,2),dtype=complex if categories[1]=='c' else float)
            a[1,1]=0
            sentinel=np.full((2,2),-71+3j,order='F')
            result=raw.eig(a,b,want_vr=1,out={'vr':sentinel})
            self.assertNotEqual(result.status,0);self.assertIsNone(result.outputs['vr'])
            np.testing.assert_array_equal(sentinel,-71+3j)
        with self.assertRaises(ValueError):self.api.eig(np.eye(2),np.eye(2),method='unknown')
        with self.assertRaises(ValueError):self.api.eig(np.eye(2),method='inverse')
        for cat in ('real','complex'):
            raw=self.groups['eig_'+cat]
            sentinel=np.full((2,2),-71+3j,order='F')
            result=raw.eig(np.eye(2),want_vr=0,out={'vr':sentinel})
            self.assertEqual(result.status,0);self.assertIsNone(result.outputs['vr'])
            np.testing.assert_array_equal(sentinel,-71+3j)

    def test_original_native_programs(self):
        for name in ('test_linalg_general_eigen','test_linalg_generalized_eigen'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('passed',fixture.run([target],cwd=self.folder,env=self.environment).lower())

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/lu_eigen_native.f90'
        target=self.folder/'lu-eigen-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('LU/eigen native/C exact agreement passed for 18 overloads',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_native_lu_determinant_inverse_program(self):
        obj=self.folder/'native-det-inv.o'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,'-c',
                     ROOT/'src/linalg_det_inv.f90','-o',obj],cwd=self.folder,staging=self.folder)
        target=self.folder/'test_linalg_lu_det_inv.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,
                     ROOT/'test/test_linalg_lu_det_inv.f90',*self.objects,obj,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS LU/det/inv native cases:',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/lu_eigen_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-lu-eigen.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
