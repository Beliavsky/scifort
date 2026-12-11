# SPDX-License-Identifier: MIT
"""Native symmetric/Hermitian spectrum selections and generalized definite problems."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class HermitianTests(unittest.TestCase):
    build_label='hermitian'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/hermitian_real_generated.f90',
           'src/c_api/generated/hermitian_complex_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.real=_generated.Hermitian_real(cls.library)
        cls.complex=_generated.Hermitian_complex(cls.library)
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,
            decompositions=dict(hermitian_real=cls.real,hermitian_complex=cls.complex))

    @staticmethod
    def matrix(n,complex_state=False,positive=False,seed=12):
        rng=np.random.default_rng(seed+n)
        a=rng.normal(size=(n,n))
        if complex_state:a=a+1j*rng.normal(size=(n,n))
        return a@a.conj().T+np.eye(n) if positive else (a+a.conj().T)/2

    def assert_eigenpairs(self,a,b,w,z,problem_type=1):
        mass=np.eye(a.shape[0]) if b is None else b
        left=a@z if problem_type==1 else a@(mass@z) if problem_type==2 else mass@(a@z)
        right=(mass@z)*w if problem_type==1 else z*w
        np.testing.assert_allclose(left,right,atol=3e-10,rtol=3e-10)
        metric=np.linalg.inv(mass) if problem_type==3 else mass
        np.testing.assert_allclose(z.conj().T@metric@z,np.eye(w.size),atol=3e-11,rtol=3e-11)

    def test_standard_real_complex_full_index_and_layouts(self):
        for complex_state in (False,True):
            for n in (0,1,2,5):
                a=self.matrix(n,complex_state)
                for data in (a,np.asfortranarray(a),a[::-1,::-1],a.astype(a.dtype.newbyteorder('>'))):
                    reference=np.asarray(data,dtype=data.dtype.newbyteorder('='))
                    for lower in (False,True):
                        w,z=self.api.eigh(data,lower=lower)
                        np.testing.assert_allclose(w,linalg.eigvalsh(reference,lower=lower),atol=2e-11,rtol=2e-11)
                        self.assert_eigenpairs(reference,None,w,z)
                        np.testing.assert_allclose(self.api.eigh(data,lower=lower,eigvals_only=True),w,atol=2e-11)
                        np.testing.assert_allclose(self.api.eigvalsh(data,lower=lower),w,atol=2e-11)
                        if n:
                            subset=[n//2,n-1]
                            selected,vectors=self.api.eigh(data,lower=lower,subset_by_index=subset)
                            np.testing.assert_allclose(selected,w[subset[0]:],atol=2e-11)
                            self.assert_eigenpairs(reference,None,selected,vectors)

    def test_generalized_all_input_categories_types_and_selections(self):
        for ac,bc in ((False,False),(False,True),(True,False),(True,True)):
            a=self.matrix(4,ac);b=self.matrix(4,bc,True,43)
            for problem_type in (1,2,3):
                for lower in (False,True):
                    for options in ({},{'subset_by_index':[1,2]},{'subset_by_value':(-.5,.75)}):
                        w,z=self.api.eigh(a,b,type=problem_type,lower=lower,**options)
                        expected=linalg.eigvalsh(a,b,type=problem_type,lower=lower,**options)
                        np.testing.assert_allclose(w,expected,atol=5e-10,rtol=5e-10)
                        self.assert_eigenpairs(a,b,w,z,problem_type)
                        np.testing.assert_allclose(self.api.eigvalsh(a,b,type=problem_type,lower=lower,**options),
                                                   w,atol=5e-10,rtol=5e-10)

    def test_value_interval_endpoints_duplicates_empty_and_infinities(self):
        for dtype in (float,complex):
            a=np.diag([-2.,0.,0.,3.,5.]).astype(dtype)
            for interval,expected in (((-2.,3.),[0,0,3]),((0.,3.),[3]),((5.,np.inf),[]),
                                      ((-np.inf,np.inf),[-2,0,0,3,5]),((-3.,-2.),[-2])):
                w,z=self.api.eigh(a,subset_by_value=interval)
                np.testing.assert_array_equal(w,expected)
                self.assertEqual(z.shape,(5,len(expected)))
                self.assertTrue(z.flags.f_contiguous)
                self.assert_eigenpairs(a,None,w,z)
            empty=np.empty((0,0),dtype=dtype)
            for b in (None,empty):
                for problem_type in (1,2,3):
                    w,z=self.api.eigh(empty,b,type=problem_type,subset_by_value=(-np.inf,np.inf))
                    self.assertEqual(w.shape,(0,));self.assertEqual(z.shape,(0,0))

    def test_selected_triangle_only_and_native_iteration_default(self):
        for complex_state in (False,True):
            a=self.matrix(4,complex_state);b=self.matrix(4,complex_state,True,43)
            for lower in (False,True):
                unused=np.triu_indices(4,1) if lower else np.tril_indices(4,-1)
                selected_a=a.copy();selected_b=b.copy()
                selected_a[unused]=np.nan;selected_b[unused]=np.nan
                w,z=self.api.eigh(selected_a,selected_b,lower=lower)
                np.testing.assert_allclose(w,linalg.eigvalsh(a,b,lower=lower),atol=2e-11,rtol=2e-11)
                self.assert_eigenpairs(a,b,w,z)
                with self.assertRaises(np.linalg.LinAlgError):self.api.eigh(a,max_iterations=0)

    def test_raw_capacity_metadata_and_independent_vector_capacity(self):
        for raw,dtype in ((self.real,float),(self.complex,complex)):
            a=np.diag([1.,2.,3.]).astype(dtype)
            z=np.full((3,1),-71,dtype=dtype,order='F');w=np.full(1,-72.)
            result=raw.eigh(a,subset_by_value=[0.,3.],k=1,j=1,out={'w':w,'z':z})
            self.assertEqual(result.status,1)
            self.assertEqual(result.outputs['num_selected'],3)
            self.assertIsNone(result.outputs['z']);np.testing.assert_array_equal(z,-71)
            np.testing.assert_array_equal(w,0.)
            result=raw.eigvalsh(a,subset_by_value=[0.,3.],k=1)
            self.assertEqual(result.status,1);self.assertEqual(result.outputs['num_selected'],3)
            result=raw.eigh(a,subset_by_value=[0.,2.],k=4,j=5)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['num_selected'],2)
            np.testing.assert_array_equal(result.outputs['w'],[1.,2.,0.,0.])
            np.testing.assert_array_equal(result.outputs['z'][:,2:],0.)
            z=np.full((3,3),-71,dtype=dtype,order='F')
            result=raw.eigh(a,want_z=0,k=3,j=3,out={'z':z})
            self.assertEqual(result.status,0);self.assertIsNone(result.outputs['z'])
            np.testing.assert_array_equal(z,-71)

    def test_invalid_inputs_selectors_and_generalized_mass(self):
        for data in (np.ones((2,3)),np.full((2,2),np.nan),np.full((2,2),np.inf)):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.eigh(data)
        for options in ({'subset_by_index':[0,1],'subset_by_value':[0,2]},
                        {'subset_by_index':[-1,1]},{'subset_by_index':[1,0]},
                        {'subset_by_index':[0,2]},{'subset_by_index':[0]},
                        {'subset_by_index':[0.,1.]},{'subset_by_value':[0,0]},
                        {'subset_by_value':[np.nan,1]},{'subset_by_value':[0,1,2]},
                        {'subset_by_value':[0j,1j]},{'type':4},{'type':True}):
            with self.assertRaises((ValueError,TypeError)):self.api.eigh(np.eye(2),**options)
        for b in (np.zeros((2,2)),np.diag([-1.,1.])):
            with self.assertRaises(np.linalg.LinAlgError):self.api.eigh(np.eye(2),b)
        for raw in (self.real,self.complex):
            with self.assertRaises(ValueError):raw.eigvalsh(np.eye(2),subset_by_index=[1],k=2)
            with self.assertRaises(ValueError):raw.eigvalsh(np.eye(2),subset_by_value=[0,1,2],k=2)
            result=raw.eigvalsh(np.eye(2),subset_by_index=[1,2],subset_by_value=[0,2],k=2)
            self.assertEqual(result.status,1);self.assertEqual(result.outputs['num_selected'],0)

    def test_original_native_programs(self):
        for name in ('test_linalg_dense_eigen','test_linalg_eigen_by_value'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('pass',fixture.run([target],cwd=self.folder,env=self.environment).lower())

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/hermitian_native.f90'
        target=self.folder/'hermitian-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('Hermitian native/C exact agreement passed',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/hermitian_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-hermitian.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
