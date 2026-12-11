# SPDX-License-Identifier: MIT
"""Real/complex boundary-value transport and owned native solver results."""
import copy
import os
import pickle
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate
from scifort import _generated
from scifort.integrate import Integration
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


def linear(x,y):return np.array([y[0],-y[1]])


def linear_bc(a,b):
    return np.array([a[0]+b[1]-1-2/np.e,b[0]+2*a[1]-np.e-4])


def linear_jac(x,y):
    out=np.zeros((2,2,x.size));out[0,0]=1;out[1,1]=-1
    return out


def linear_bc_jac(a,b):return np.array([[1,0],[0,2]]),np.array([[0,1],[1,0]])


class BVPTests(unittest.TestCase):
    build_label='bvp'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/bvp_generated.f90','src/c_api/generated/complex_bvp_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.real=_generated.Bvp(cls.library);cls.complex=_generated.Complex_bvp(cls.library)
        cls.api=Integration(cls.raw,bvp=cls.real,complex_bvp=cls.complex)

    def test_real_adaptive_reference_analytic_jacobians_and_dense_derivatives(self):
        x=np.linspace(0,1,5);query=np.linspace(0,1,101)
        for analytic in (False,True):
            options=dict(fun_jac=linear_jac,bc_jac=linear_bc_jac) if analytic else {}
            expected=integrate.solve_bvp(linear,linear_bc,x,np.zeros((2,5)),tol=1e-8,**options)
            with self.api.solve_bvp(linear,linear_bc,x,np.zeros((2,5)),tol=1e-8,**options) as result:
                self.assertTrue(result.success,result.message)
                self.assertEqual(result.status,0);self.assertIsNone(result.p)
                self.assertGreater(result.x.size,x.size);self.assertGreater(result.niter,1)
                self.assertGreater(result.nfev,0);self.assertGreater(result.njev,0)
                np.testing.assert_allclose(result.sol(query),expected.sol(query),rtol=3e-8,atol=3e-9)
                np.testing.assert_allclose(result.sol(query)[0],np.exp(query),rtol=2e-8)
                np.testing.assert_allclose(result.sol(query)[1],2*np.exp(-query),rtol=2e-8)
                self.assertLessEqual(np.max(result.rms_residuals),result.tol)
                self.assertLess(np.max(np.abs(result.bc_residuals)),1e-10)
                for nu,tolerance in ((1,3e-7),(2,4e-4),(3,.03)):
                    np.testing.assert_allclose(result.sol(.3,nu=nu)[0],np.exp(.3),atol=tolerance,rtol=0)
                np.testing.assert_array_equal(result.sol(.3,nu=4),0)
                self.assertEqual(result.sol([]).shape,(2,0))
                np.testing.assert_allclose(result.sol([.8,.1])[0],np.exp([.8,.1]),rtol=2e-8)
                self.assertTrue(np.isfinite(result.sol(-.01)).all())
                for args in ((np.nan,0,True),(.5,-1,True),(-.1,0,False)):
                    with self.assertRaises(ValueError):result.sol(args[0],nu=args[1],extrapolate=args[2])
                result.y[:]=0
                self.assertGreater(result.sol(.3)[0],1)

    def test_bratu_two_branches_and_parameters(self):
        x=np.linspace(0,1,5);query=np.linspace(0,1,61)
        def fun(x,y):return np.array([y[1],-np.exp(y[0])])
        def bc(a,b):return np.array([a[0],b[0]])
        for guess in (0,3):
            y=np.zeros((2,5));y[0]=guess
            expected=integrate.solve_bvp(fun,bc,x,y,tol=1e-7)
            with self.api.solve_bvp(fun,bc,x,y,tol=1e-7) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.sol(query),expected.sol(query),atol=3e-7,rtol=3e-7)
        def eigen(x,y,p):return np.array([y[1],-p[0]**2*y[0]])
        def eigen_bc(a,b,p):return np.array([a[0],b[0],a[1]-p[0]])
        def jac(x,y,p):
            a=np.zeros((2,2,x.size));b=np.zeros((2,1,x.size))
            a[0,1]=1;a[1,0]=-p[0]**2;b[1,0]=-2*p[0]*y[0]
            return a,b
        def bcjac(a,b,p):
            return np.array([[1,0],[0,0],[0,1]]),np.array([[0,0],[1,0],[0,0]]),np.array([[0],[0],[-1]])
        y=np.array([np.sin(np.pi*x),np.pi*np.cos(np.pi*x)])
        for options in ({},{'fun_jac':jac,'bc_jac':bcjac}):
            with self.api.solve_bvp(eigen,eigen_bc,x,y,p=[3.],tol=1e-8,**options) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.p,np.pi,atol=2e-8,rtol=0)
                np.testing.assert_allclose(result.sol(query)[0],np.sin(np.pi*query),atol=3e-8,rtol=0)

    def test_complex_parameters_analytic_derivatives_and_empty_parameter_presence(self):
        x=np.linspace(0,1,5);query=np.linspace(0,1,61)
        def fun(x,y,p):return p[0]*y
        def bc(a,b,p):return np.array([a[0]-1,b[0]-np.exp(1j)])
        def jac(x,y,p):return np.full((1,1,x.size),p[0]),y[:,None,:]
        def bcjac(a,b,p):return np.array([[1],[0]]),np.array([[0],[1]]),np.zeros((2,1),complex)
        for options in ({},{'fun_jac':jac,'bc_jac':bcjac}):
            with self.api.solve_bvp(fun,bc,x,np.ones((1,5),complex),p=[.2+.9j],tol=1e-7,**options) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.p,1j,atol=3e-7,rtol=0)
                np.testing.assert_allclose(result.sol(query)[0],np.exp(1j*query),atol=3e-7,rtol=0)
                self.assertEqual(result.y.dtype,np.complex128)
        retained=[]
        def no_parameter_fun(x,y,p):retained.append(p);return y
        def no_parameter_bc(a,b,p):return a-1
        with self.api.solve_bvp(no_parameter_fun,no_parameter_bc,x,np.ones((1,5)),p=[],tol=1e-6) as result:
            self.assertTrue(result.success);self.assertEqual(result.p.shape,(0,))
        self.assertTrue(retained);self.assertTrue(all(p.size==0 and not p.flags.writeable for p in retained))

    def test_singular_term_real_and_complex(self):
        x=np.linspace(0,1,5);query=np.linspace(.001,1,61)
        def fun(x,y):return np.array([y[1],-y[0]])
        def bc(a,b):return np.array([a[1],b[0]-np.sin(1)])
        singular=np.diag([0.,-2.])
        for complex_state in (False,True):
            initial=np.array([np.ones(5),np.zeros(5)],dtype=complex if complex_state else float)
            with self.api.solve_bvp(fun,bc,x,initial,S=singular,tol=1e-7) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.sol(query)[0],np.sin(query)/query,atol=3e-7,rtol=0)
                self.assertLess(abs(result.y[1,0]),1e-12)

    def test_invalid_problems_and_native_failure_diagnostics(self):
        x=np.linspace(0,1,5);y=np.zeros((2,5))
        cases=[dict(tol=0),dict(tol=np.nan),dict(bc_tol=np.inf),dict(max_nodes=4),dict(p=[np.nan]),
               dict(S=np.zeros((1,1)))]
        for options in cases:
            with self.api.solve_bvp(lambda x,y,*p:linear(x,y),lambda a,b,*p:linear_bc(a,b),x,y,**options) as result:
                self.assertFalse(result.success);self.assertEqual(result.status,-1);self.assertIsNone(result.sol)
        for mesh,guess in (([0,0,1],np.zeros((2,3))),([0,np.inf],np.zeros((2,2))),
                           (x,np.ones((2,4))),(x,np.full((2,5),np.inf)),([],np.empty((0,0)))):
            with self.api.solve_bvp(linear,linear_bc,mesh,guess) as result:self.assertEqual(result.status,-1)
        with self.api.solve_bvp(linear,linear_bc,x,y,max_nodes=5,tol=1e-10) as result:
            self.assertEqual(result.status,1);self.assertTrue(result.rms_residuals.size)
            self.assertIsNotNone(result.sol)
            self.assertTrue(np.isfinite(result.sol(.5)).all())
        with self.api.solve_bvp(linear,lambda a,b:np.zeros(2),x,y) as result:self.assertEqual(result.status,2)
        with self.api.solve_bvp(lambda x,y:np.full_like(y,np.nan),linear_bc,x,y) as result:
            self.assertEqual(result.status,-2)

    def test_raw_query_shapes_and_native_call_statuses(self):
        x=np.linspace(0,1,5)
        for raw,complex_state in ((self.real,False),(self.complex,True)):
            initial=np.zeros((2,5),dtype=complex if complex_state else float)
            with self.api.solve_bvp(linear,linear_bc,x,initial) as result:
                owner=result._handle
                info=raw.info(owner).outputs
                dimensions={k:info[k] for k in ('n','m','k','d','r','b')}
                self.assertEqual(raw.arrays(owner,**dict(dimensions,n=info['n']+1)).status,1)
                self.assertEqual(raw.message(owner,l=info['l']+1).status,1)
                self.assertEqual(raw.dense(owner,[.5],0,2,n=info['n']).status,2)
                self.assertEqual(raw.dense(owner,[.5],-1,1,n=info['n']).status,-1)
                self.assertEqual(raw.dense(owner,[.5],0,1,n=info['n']+1).status,-1)
                copied=raw.arrays(owner,**dimensions)
                self.assertEqual(copied.status,0)
                np.testing.assert_array_equal(copied.outputs['y'],result.y)
            with self.assertRaises(ValueError):raw.info(owner)

    def test_callback_errors_readonly_copies_and_owner_lifetime(self):
        x=np.linspace(0,1,5);y=np.zeros((2,5));error=KeyboardInterrupt('BVP')
        def broken(*args):raise error
        for complex_state in (False,True):
            initial=y.astype(complex if complex_state else float)
            for name in ('fun','bc','fun_jac','bc_jac'):
                options=dict(fun=linear,bc=linear_bc,fun_jac=linear_jac,bc_jac=linear_bc_jac)
                options[name]=broken
                with self.assertRaises(KeyboardInterrupt) as caught:self.api.solve_bvp(x=x,y=initial,**options)
                self.assertIs(caught.exception,error)
        saved=[]
        def record(x,y):saved.extend((x,y));return linear(x,y)
        result=self.api.solve_bvp(record,linear_bc,x,y,tol=1e-7)
        self.assertTrue(result.success);dense=result.sol;copied=result.x.copy()
        self.assertTrue(all(not v.flags.writeable for v in saved))
        for operation in (copy.copy,copy.deepcopy,pickle.dumps):
            with self.assertRaises(TypeError):operation(result)
        result.close();result.close();self.assertTrue(result.closed)
        np.testing.assert_array_equal(result.x,copied)
        with self.assertRaises(ValueError):dense(.5)
        np.testing.assert_array_equal(saved[1],y)
        for options in (dict(fun=3),dict(bc=3),dict(fun_jac=3),dict(bc_jac=3),dict(verbose=1)):
            args=dict(fun=linear,bc=linear_bc,x=x,y=y);args.update(options)
            with self.assertRaises((TypeError,ValueError)):self.api.solve_bvp(**args)
        for options in (dict(fun=lambda x,y:np.zeros(7)),dict(fun_jac=lambda x,y:np.zeros((2,2,1))),
                        dict(bc_jac=lambda a,b:(np.zeros((2,2)),np.zeros((9,2))))):
            args=dict(fun=linear,bc=linear_bc,x=x,y=y);args.update(options)
            with self.assertRaises(ValueError):self.api.solve_bvp(**args)

    def test_nested_and_concurrent_singular_term_contexts(self):
        x=np.linspace(0,1,5);entered=[]
        def inner(complex_state=False):
            y=np.array([np.ones(5),np.zeros(5)],dtype=complex if complex_state else float)
            with self.api.solve_bvp(lambda x,y:np.array([y[1],-y[0]]),
                    lambda a,b:np.array([a[1],b[0]-np.sin(1)]),x,y,S=np.diag([0.,-2.]),tol=1e-6) as result:
                self.assertTrue(result.success,result.message)
                return result.sol(.5)[0]
        def fun(x,y):
            if not entered:entered.append(True);inner(True)
            return linear(x,y)
        with self.api.solve_bvp(fun,linear_bc,x,np.zeros((2,5))) as result:self.assertTrue(result.success)
        with ThreadPoolExecutor(max_workers=4) as pool:
            values=list(pool.map(lambda i:inner(i%2==0),range(12)))
        np.testing.assert_allclose(values,np.sin(.5)/.5,atol=2e-6,rtol=0)

    def test_original_native_programs(self):
        qr_object=self.folder/'native-test-qr.o'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,'-c',
                     ROOT/'src/linalg_qr.f90','-o',qr_object],cwd=self.folder,staging=self.folder)
        names=('test_integrate_bvp','test_linalg_svd','test_linalg_svd_full','test_linalg_svd_condition')
        for name in names:
            source=(ROOT/'test'/(name+'.f90')).read_text()
            if name=='test_integrate_bvp':
                source=source.replace('use scifort_integrate, only : dp,',
                    'use scifort_kinds, only : dp\n    use scifort_integrate_bvp, only :')
            copied=self.folder/(name+'.f90');copied.write_text(source)
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,copied,*self.objects,qr_object,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('passed',fixture.run([target],cwd=self.folder,env=self.environment).lower())

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/bvp_native.f90'
        target=self.folder/'bvp-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('BVP native/C exact agreement passed',
                      fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/bvp_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-bvp.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
