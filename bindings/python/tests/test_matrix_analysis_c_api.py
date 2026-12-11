# SPDX-License-Identifier: MIT
"""Principal matrix functions and compiled native limits through generated adapters."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
from test_matrix_methods_c_api import MANIFESTS as PREVIOUS
import test_quadrature_c_api as fixture

MANIFESTS=('matrix_functions_real','matrix_functions_complex','logarithm_real','logarithm_complex',
           'expm_condition_real','expm_condition_complex','polar_limits','frechet_limits',
           'matrix_function_limits','logarithm_limits')
GROUPS=('matrix_analysis_real','matrix_analysis_complex','matrix_methods_real','matrix_methods_complex')


class MatrixAnalysisTests(unittest.TestCase):
    build_label='matrix-analysis-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/matrix_equation_limits_generated.f90',
           'src/c_api/generated/riccati_limits_generated.f90')+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in (*MANIFESTS,*(g for g in PREVIOUS if not g.endswith('_batch'))))
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.limits=_generated.Matrix_limits(cls.library)

    @staticmethod
    def matrix(n,cx=False):
        rng=np.random.default_rng(41+n)
        a=rng.normal(size=(n,n))
        if cx:a=a+1j*rng.normal(size=(n,n))
        return a/5+np.eye(n)*2

    def test_square_root_reference_branch_and_real_only(self):
        for cx in (False,True):
            for n in (1,3,5):
                a=self.matrix(n,cx)
                for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1,::-1]):
                    info=self.api.sqrtm(data,return_info=True)
                    np.testing.assert_allclose(info.x@info.x,data,atol=3e-8,rtol=3e-8)
                    reference=linalg.sqrtm(np.asarray(data,dtype=a.dtype.newbyteorder('=')))
                    np.testing.assert_allclose(info.x,reference,atol=3e-8,rtol=3e-8)
                    self.assertLess(info.residual,1e-8)
                if not cx:
                    real=self.api.sqrtm_real(a,return_info=True)
                    np.testing.assert_allclose(real.x,info.x[::-1,::-1],atol=3e-8,rtol=3e-8)
                    self.assertEqual(real.x.dtype,np.float64)
        np.testing.assert_allclose(self.api.sqrtm(-np.eye(2)),1j*np.eye(2),atol=1e-12)
        with self.assertRaises(np.linalg.LinAlgError):self.api.sqrtm_real(-np.eye(2))
        np.testing.assert_array_equal(self.api.sqrtm(np.zeros((2,2))),0)

    def test_logarithm_reference_reconstruction_and_real_only(self):
        for cx in (False,True):
            for n in (1,3):
                a=self.matrix(n,cx)
                info=self.api.logm(a,return_info=True)
                np.testing.assert_allclose(info.x,linalg.logm(a),atol=4e-8,rtol=4e-8)
                np.testing.assert_allclose(self.api.expm(info.x),a,atol=4e-8,rtol=4e-8)
                self.assertLess(info.residual,1e-8)
                self.assertGreaterEqual(info.square_roots,0);self.assertGreater(info.terms,0)
                if not cx:
                    real=self.api.logm_real(a,return_info=True)
                    np.testing.assert_allclose(real.x,info.x,atol=4e-8,rtol=4e-8)
                    self.assertEqual(real.x.dtype,np.float64)
        np.testing.assert_allclose(self.api.logm(-np.eye(2)),1j*np.pi*np.eye(2),atol=2e-9)
        with self.assertRaises(np.linalg.LinAlgError):self.api.logm_real(-np.eye(2))
        with self.assertRaises(np.linalg.LinAlgError):self.api.logm(np.zeros((2,2)))

    def test_fractional_integer_negative_and_zero_powers(self):
        for cx in (False,True):
            a=self.matrix(3,cx)
            for t in (-2.,-1.,0.,.25,.5,1.,2.,3.):
                value=self.api.fractional_matrix_power(a,t)
                np.testing.assert_allclose(value,linalg.fractional_matrix_power(a,t),atol=7e-8,rtol=7e-8)
                if not cx:
                    np.testing.assert_allclose(self.api.fractional_matrix_power_real(a,t),value,atol=7e-8,rtol=7e-8)
        np.testing.assert_allclose(self.api.fractional_matrix_power(-np.eye(2),.5),1j*np.eye(2),atol=1e-12)
        with self.assertRaises(np.linalg.LinAlgError):self.api.fractional_matrix_power_real(-np.eye(2),.5)
        np.testing.assert_array_equal(self.api.fractional_matrix_power(np.zeros((2,2)),0.),np.eye(2))

    def test_sign_involution_commutation_and_native_diagnostics(self):
        for cx in (False,True):
            s=np.array([[1.,.2,.1],[0.,1.,.3],[0.,0.,1.]],dtype=complex if cx else float)
            values=np.array([-2.,1.,3.],dtype=complex if cx else float)
            if cx:values+=.2j
            a=s@np.diag(values)@np.linalg.inv(s)
            info=self.api.signm(a,return_info=True)
            np.testing.assert_allclose(info.x,linalg.signm(a),atol=3e-8,rtol=3e-8)
            np.testing.assert_allclose(info.x@info.x,np.eye(3),atol=3e-8,rtol=3e-8)
            np.testing.assert_allclose(info.x@a,a@info.x,atol=3e-8,rtol=3e-8)
            self.assertGreater(info.iterations,0);self.assertLess(info.residual,1e-8)
        zero=self.api.signm(np.zeros((2,2)),return_info=True)
        np.testing.assert_array_equal(zero.x,0);self.assertEqual(zero.iterations,0);self.assertEqual(zero.residual,0)
        with self.assertRaises(np.linalg.LinAlgError):self.api.signm(np.array([[0.,-1.],[1.,0.]]))

    def test_condition_estimates_and_limits(self):
        self.assertEqual(self.limits.matrix_function_max_order(),40)
        self.assertEqual(self.limits.logm_max_order(),40)
        self.assertEqual(self.limits.expm_frechet_max_order(),48)
        self.assertEqual(self.limits.polar_max_min_dimension(),64)
        self.assertEqual(self.limits.polar_max_max_dimension(),256)
        for cx in (False,True):
            for a in (np.array([[.2]]),np.diag([-.2,.1,.3]),np.array([[.2,.1],[-.1,.3]])):
                if cx:a=a.astype(complex)+.05j*np.eye(a.shape[0])
                info=self.api.expm_cond(a,return_info=True)
                np.testing.assert_allclose(info.value,linalg.expm_cond(a),atol=2e-8,rtol=2e-7)
                self.assertGreaterEqual(info.iterations,0)
        self.assertEqual(self.api.expm_cond(np.zeros((2,2))),0)
        for method in (self.api.sqrtm,self.api.logm,self.api.signm):
            with self.assertRaises(np.linalg.LinAlgError):method(np.eye(self.limits.matrix_function_max_order()+1))
        with self.assertRaises(np.linalg.LinAlgError):self.api.expm_cond(np.eye(self.limits.expm_frechet_max_order()+1))

    def test_public_dense_helpers(self):
        for n in (1,3,5):
            a=self.matrix(n,True)
            inverse=self.api.dense_inverse(a)
            np.testing.assert_allclose(inverse@a,np.eye(n),atol=3e-11,rtol=3e-11)
            t,z=self.api.dense_complex_schur(a)
            np.testing.assert_allclose(z@t@z.conj().T,a,atol=3e-8,rtol=3e-8)
            np.testing.assert_allclose(z.conj().T@z,np.eye(n),atol=3e-10,rtol=3e-10)
            np.testing.assert_allclose(np.tril(t,-1),0,atol=3e-8)
        t,z=self.api.dense_complex_schur(np.empty((0,0)))
        self.assertEqual(t.shape,(0,0));self.assertEqual(z.shape,(0,0))
        with self.assertRaises(np.linalg.LinAlgError):self.api.dense_inverse(np.zeros((2,2)))

    def test_raw_failure_metadata_and_complex_canaries(self):
        raw=self.groups['matrix_analysis_real'];complex_raw=self.groups['matrix_analysis_complex']
        a=np.array([[2.,.1],[0.,3.]])
        result=raw.logm(a,max_terms=1)
        self.assertNotEqual(result.status,0);self.assertGreaterEqual(result.outputs['terms'],0)
        self.assertGreaterEqual(result.outputs['square_roots'],0)
        out=np.full((2,2),-71+2j,order='F')
        result=raw.sqrtm(np.full((2,2),np.nan),out={'x':out})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(out,-71+2j)
        result=complex_raw.sqrtm(-np.eye(2,dtype=complex),real_input=True)
        self.assertEqual(result.status,0);np.testing.assert_allclose(result.outputs['x'],1j*np.eye(2),atol=1e-12)
        with self.assertRaises(TypeError):complex_raw.sqrtm(a,real_input=2)

    def test_invalid_shapes_parameters_and_real_only_types(self):
        for method in (self.api.sqrtm,self.api.logm,self.api.signm,self.api.expm_cond):
            for a in (np.empty((0,0)),np.ones((2,3)),np.full((2,2),np.nan)):
                with self.assertRaises((ValueError,np.linalg.LinAlgError)):method(a)
        for method in (self.api.sqrtm_real,self.api.logm_real):
            with self.assertRaises(TypeError):method(np.eye(2,dtype=complex))
        for kwargs in ({'tol':0.},{'max_sqrt':-1},{'max_sqrt':51},{'max_terms':0}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.logm(np.eye(2),**kwargs)
        for kwargs in ({'tol':-1.},{'max_iter':0}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.signm(np.eye(2),**kwargs)
        with self.assertRaises(np.linalg.LinAlgError):self.api.fractional_matrix_power(np.eye(2),np.nan)
        with self.assertRaises(TypeError):self.api.fractional_matrix_power_real(np.eye(2,dtype=complex),.5)

    def test_original_native_programs(self):
        for name in ('test_linalg_matrix_functions','test_linalg_logarithm','test_linalg_expm_condition'):
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                         *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_analysis_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('15 overloads and 5 constants',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_analysis_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-analysis.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
