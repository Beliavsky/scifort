# SPDX-License-Identifier: MIT
"""Generated matrix trigonometric, equation and Riccati interfaces."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

MANIFESTS=('trigonometric_real','trigonometric_complex','matrix_equations_real',
           'matrix_equations_complex','riccati_real','riccati_complex',
           'matrix_equation_limits','riccati_limits','polar_limits','frechet_limits',
           'matrix_function_limits','logarithm_limits')
GROUPS=('matrix_trig_real','matrix_trig_complex','matrix_solvers_real','matrix_solvers_complex')


class MatrixSolversTests(unittest.TestCase):
    build_label='matrix-solvers-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in MANIFESTS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.limits=_generated.Matrix_limits(cls.library)

    def test_trigonometric_reference_and_layouts(self):
        for cx in (False,True):
            for n in (1,3,5):
                rng=np.random.default_rng(72+n)
                a=rng.normal(size=(n,n))*.08
                if cx:a=a+1j*rng.normal(size=(n,n))*.03
                for name in ('sinm','cosm','tanm','sinhm','coshm','tanhm'):
                    for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1,::-1]):
                        reference=getattr(linalg,name)(np.asarray(data,dtype=a.dtype.newbyteorder('=')))
                        np.testing.assert_allclose(getattr(self.api,name)(data),reference,atol=3e-12,rtol=3e-12)
                s=self.api.sinm(a);c=self.api.cosm(a)
                np.testing.assert_allclose(s@s+c@c,np.eye(n),atol=3e-12)
                s=self.api.sinhm(a);c=self.api.coshm(a)
                np.testing.assert_allclose(c@c-s@s,np.eye(n),atol=3e-12)
        for name in ('sinm','tanm','sinhm','tanhm'):
            np.testing.assert_array_equal(getattr(self.api,name)(np.zeros((2,2))),0)

    def test_sylvester_rectangular_methods_mixed_types_and_aliases(self):
        for cx in (False,True):
            a=np.array([[2.,.1],[0.,3.]])
            b=np.array([[4.,.2,0.],[0.,5.,.1],[0.,0.,6.]])
            q=np.arange(6.).reshape(2,3)
            if cx:q=q+.1j
            for method in ('auto','direct','schur'):
                x=self.api.solve_sylvester(a,b,q,method=method)
                np.testing.assert_allclose(a@x+x@b,q,atol=2e-11)
                np.testing.assert_allclose(x,linalg.solve_sylvester(a,b,q),atol=2e-11)
        a=np.eye(2)
        np.testing.assert_allclose(self.api.solve_sylvester(a,a,a),a/2,atol=1e-13)

    def test_lyapunov_methods_and_complex_equations(self):
        for cx in (False,True):
            a=np.array([[-1.,.1],[0.,-2.]])
            if cx:a=a+np.diag([.1j,.2j])
            q=np.array([[2.,.1],[.1,1.]])
            for method in ('auto','direct','schur'):
                x=self.api.solve_continuous_lyapunov(a,q,method=method)
                np.testing.assert_allclose(a@x+x@a.conj().T,q,atol=2e-11)
                np.testing.assert_allclose(x,linalg.solve_continuous_lyapunov(a,q),atol=2e-11)
                d=a/5
                x=self.api.solve_discrete_lyapunov(d,q,method=method)
                np.testing.assert_allclose(x-d@x@d.conj().T,q,atol=2e-11)
                np.testing.assert_allclose(x,linalg.solve_discrete_lyapunov(d,q),atol=2e-11)
            np.testing.assert_allclose(self.api.solve_discrete_lyapunov(a/5,q),
                                       self.api.solve_discrete_lyapunov(a/5,q,method='auto'))

    def test_riccati_reference_descriptor_cross_cost_and_diagnostics(self):
        for cx in (False,True):
            for discrete in (False,True):
                a=np.array([[-1.,.1],[0.,-2.]])*(.2 if discrete else 1)
                b=np.array([[1.],[.5]])
                if cx:a=a+np.diag([.03j,.02j]);b=b+.01j
                q=np.eye(2);r=np.eye(1)
                name='solve_discrete_are' if discrete else 'solve_continuous_are'
                for generalized in (False,True):
                    e=np.diag([1.1,.9]) if generalized else None
                    s=np.full((2,1),.01) if generalized else None
                    info=getattr(self.api,name)(a,b,q,r,e,s,return_info=True)
                    reference=getattr(linalg,name)(a,b,q,r,e=e,s=s,balanced=False)
                    np.testing.assert_allclose(info.x,reference,atol=4e-9,rtol=4e-9)
                    x=info.x;ee=np.eye(2) if e is None else e;ss=np.zeros((2,1)) if s is None else s
                    if discrete:
                        h=a.conj().T@x@b+ss
                        residual=a.conj().T@x@a-ee.conj().T@x@ee-h@np.linalg.solve(
                            r+b.conj().T@x@b,h.conj().T)+q
                    else:
                        h=ee.conj().T@x@b+ss
                        residual=ee.conj().T@x@a+a.conj().T@x@ee-h@np.linalg.solve(r,h.conj().T)+q
                    np.testing.assert_allclose(residual,0,atol=4e-9)
                    np.testing.assert_allclose(x,x.conj().T,atol=2e-12)
                    self.assertGreaterEqual(info.iterations,0);self.assertLess(info.residual,1e-8)
                default=getattr(self.api,name)(a,b,q,r)
                explicit=getattr(self.api,name)(a,b,q,r,np.eye(2),np.zeros((2,1)),max_iter=100,tol=1e-11)
                np.testing.assert_array_equal(default,explicit)

    def test_complex_optional_inputs_select_complex_backend(self):
        a=np.diag([-1.,-2.]);b=np.ones((2,1));q=np.eye(2);r=np.eye(1)
        for name in ('solve_continuous_are','solve_discrete_are'):
            aa=a/5 if name=='solve_discrete_are' else a
            for e,s in ((np.diag([1.1+.01j,.9+.02j]),None),
                        (None,np.full((2,1),.01+.002j))):
                value=getattr(self.api,name)(aa,b,q,r,e,s)
                self.assertEqual(value.dtype,np.complex128)
                np.testing.assert_allclose(value,getattr(linalg,name)(aa,b,q,r,e=e,s=s,balanced=False),
                                           atol=4e-9,rtol=4e-9)

    def test_limits_auto_schur_transition_and_native_rejections(self):
        self.assertEqual(self.limits.matrix_equation_max_unknowns(),400)
        self.assertEqual(self.limits.matrix_equation_schur_max_order(),40)
        self.assertEqual(self.limits.riccati_max_states(),20)
        a=-np.eye(21);q=np.eye(21)
        np.testing.assert_allclose(self.api.solve_continuous_lyapunov(a,q),-q/2,atol=2e-12)
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_continuous_lyapunov(a,q,method='direct')
        with self.assertRaises(np.linalg.LinAlgError):self.api.sinm(np.eye(41))
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_continuous_lyapunov(-np.eye(41),np.eye(41))
        with self.assertRaises(np.linalg.LinAlgError):
            self.api.solve_continuous_are(a,np.ones((21,1)),q,np.eye(1))

    def test_failures_shapes_options_and_raw_output_preservation(self):
        for method in (self.api.sinm,self.api.cosm,self.api.tanm,self.api.sinhm,self.api.coshm,self.api.tanhm):
            for a in (np.empty((0,0)),np.ones((2,3)),np.full((2,2),np.nan)):
                with self.assertRaises((ValueError,np.linalg.LinAlgError)):method(a)
        a=-np.eye(2);b=np.ones((2,1));q=np.eye(2);r=np.eye(1)
        for name in ('solve_continuous_are','solve_discrete_are'):
            for opts in ({'tol':0.},{'max_iter':0},{'e':np.zeros((2,2))}):
                with self.assertRaises(np.linalg.LinAlgError):getattr(self.api,name)(a,b,q,r,**opts)
            with self.assertRaises(np.linalg.LinAlgError):getattr(self.api,name)(a,b,q,-r)
            with self.assertRaises(ValueError):getattr(self.api,name)(a,b,np.eye(3),r)
        with self.assertRaises(ValueError):self.api.solve_sylvester(a,a,q,method='bilinear')
        with self.assertRaises(ValueError):self.api.solve_sylvester(a,a,np.ones((2,3)))
        with self.assertRaises(TypeError):self.api.sinm([['bad']])
        raw=self.groups['matrix_solvers_complex'];out=np.full((2,2),-71+2j,order='F')
        result=raw.solve_continuous_are(a.astype(complex),b,q,r,max_iter=0,out={'x':out})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(out,-71+2j)
        self.assertEqual(result.outputs['iterations'],0);self.assertTrue(np.isfinite(result.outputs['residual']))

    def test_original_native_programs(self):
        for name in ('test_linalg_trigonometric','test_linalg_matrix_equations',
                     'test_linalg_matrix_equations_schur','test_linalg_riccati'):
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                         *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_solvers_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('22 overloads and 3 constants',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_solvers_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-solvers.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
