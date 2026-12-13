# SPDX-License-Identifier: MIT
"""Complex ODE transport, native result ownership and Python solver conventions."""
import unittest
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate, sparse
from scifort import _generated
from scifort.integrate import Integration
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class ComplexODETests(unittest.TestCase):
    build_label='complex-ode'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/ode_generated.f90','src/c_api/generated/complex_ode_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.complex_raw=_generated.Complex_ode(cls.library)
        cls.api=Integration(cls.raw,ode=_generated.Ode(cls.library),complex_ode=cls.complex_raw)

    def test_four_methods_reference_dense_results_and_lifetime(self):
        times=np.linspace(0,1,11)
        initial=np.array([1+2j,3-1j])
        rate=-.5+2j
        for method in ('RK23','RK45','DOP853','BDF'):
            with self.api.solve_ivp(lambda t,y:rate*y,(0,1),initial,method=method,
                    t_eval=times,dense_output=True,rtol=1e-8,atol=1e-11) as result:
                self.assertTrue(result.success,(method,result.message))
                self.assertEqual(result.status,0)
                self.assertEqual(result.y.dtype,np.complex128)
                np.testing.assert_array_equal(result.t,times)
                expected=initial[:,None]*np.exp(rate*times)
                np.testing.assert_allclose(result.y,expected,rtol=4e-7,atol=1e-9)
                np.testing.assert_allclose(result.sol(.35),initial*np.exp(rate*.35),rtol=4e-7)
                self.assertEqual(result.sol([]).shape,(2,0))
                self.assertGreater(result.nfev,0)
                self.assertIsNone(result.t_events)
                self.assertEqual(result.diagnostics['hu'].size,0)
                with self.assertRaises(ValueError):result.sol(2)
            self.assertTrue(result.closed)
            np.testing.assert_allclose(result.y[:,-1],initial*np.exp(rate),rtol=4e-7)
            with self.assertRaises(ValueError):result.sol(.5)

    def test_real_events_and_native_group_queries(self):
        def crossing(t,y):return y[0].real
        crossing.direction=-1
        crossing.terminal=True
        with self.api.solve_ivp(lambda t,y:1j*y,(0,8),[1+0j],events=crossing,
                dense_output=True,rtol=1e-9,atol=1e-12,max_step=.1) as result:
            self.assertTrue(result.success,result.message)
            self.assertEqual(result.status,1)
            np.testing.assert_allclose(result.t_events[0],[np.pi/2],atol=2e-8)
            np.testing.assert_allclose(result.y_events[0],[[1j]],atol=2e-8)
            np.testing.assert_array_equal(result.event_times_for(0),result.t_events[0])
            np.testing.assert_array_equal(result.event_states_for(0),result.y_events[0])
            self.assertEqual(result.event_times_for(-1).size,0)
            self.assertEqual(result.event_states_for(99).shape,(0,1))
        crossing.direction=0
        crossing.terminal=2
        def other(t,y):return y[0].imag
        with self.api.solve_ivp(lambda t,y:1j*y,(0,8),[1+0j],events=[crossing,other],
                max_step=.1,rtol=1e-9,atol=1e-12) as result:
            self.assertTrue(result.success,result.message)
            self.assertEqual(result.status,1)
            np.testing.assert_allclose(result.t_events[0],[np.pi/2,3*np.pi/2],atol=3e-8)
            self.assertEqual(result.event_counts[0],2)
            for i in range(2):
                np.testing.assert_array_equal(result.event_times_for(i),result.t_events[i])
                np.testing.assert_array_equal(result.event_states_for(i),result.y_events[i])

    def test_event_callback_reentry_preserves_real_and_complex_contexts(self):
        for initial in (1.,1.+.25j):
            for grouped in (False,True):
                calls=[]
                def crossing(t,y):
                    if not calls:
                        calls.append(True)
                        with self.api.solve_ivp(lambda t,z:-2*z,(0,.1),[2j],
                                rtol=1e-9,atol=1e-12) as inner:
                            self.assertTrue(inner.success,inner.message)
                            np.testing.assert_allclose(inner.y[0,-1],2j*np.exp(-.2),rtol=1e-8)
                    return y[0].real-.5
                crossing.terminal=True
                crossing.direction=-1
                events=[crossing] if grouped else crossing
                with self.api.solve_ivp(lambda t,y:-y,(0,2),[initial],events=events,
                        rtol=1e-9,atol=1e-12,max_step=.1) as result:
                    self.assertTrue(calls)
                    self.assertTrue(result.success,result.message)
                    self.assertEqual(result.status,1)
                    np.testing.assert_allclose(result.t_events[0],[np.log(2)],atol=2e-8)
                    np.testing.assert_allclose(result.y_events[0],[[initial/2]],atol=2e-8)

    def test_complex_bdf_jacobians_csc_pattern_and_vectorized_rhs(self):
        matrix=np.array([[-1+2j,.2j],[.1,-3-.5j]])
        initial=np.array([1+2j,3-1j])
        times=np.linspace(0,1,7)
        expected=integrate.solve_ivp(lambda t,y:matrix@y,(0,1),initial,method='BDF',
            t_eval=times,rtol=1e-9,atol=1e-12,jac=matrix)
        for jac,pattern,vectorized in ((None,None,False),(matrix,None,False),
                (lambda t,y:matrix,None,False),(sparse.csc_matrix(matrix),None,False),
                (None,matrix!=0,True)):
            with self.api.solve_ivp(lambda t,y:matrix@y,(0,1),initial,method='BDF',
                    t_eval=times,rtol=1e-9,atol=1e-12,jac=jac,jac_sparsity=pattern,
                    vectorized=vectorized) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y,expected.y,rtol=3e-8,atol=2e-9)
                self.assertGreater(result.nlu,0)

    def test_directions_presence_tolerances_invalid_options_and_real_regression(self):
        for evaluation in (None,[],[1,.5,0]):
            with self.api.solve_ivp(lambda t,y:1j*y,(1,0),[1+2j],t_eval=evaluation,
                    rtol=[1e-9],atol=1e-12,first_step=.01) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y[0],(1+2j)*np.exp(1j*(result.t-1)),rtol=2e-8)
                if evaluation==[]:self.assertEqual(result.y.shape,(1,0))
        with self.api.solve_ivp(lambda t,y:1j*y,(0,0),[1+2j],dense_output=True) as result:
            self.assertTrue(result.success)
            np.testing.assert_array_equal(result.sol(0),[1+2j])
        for options in (dict(method='Radau'),dict(method='LSODA'),dict(lband=0),dict(tcrit=[])):
            with self.assertRaises(ValueError):self.api.solve_ivp(lambda t,y:1j*y,(0,1),[1j],**options)
        with self.api.solve_ivp(lambda t,y:1j*y,(0,1),[1j],max_step=-1) as result:
            self.assertFalse(result.success)
            self.assertEqual(result.status,-2)
        with self.api.solve_ivp(lambda t,y:-y,(0,1),[1.]) as result:
            self.assertTrue(result.success)
            self.assertEqual(result.y.dtype,np.float64)
        only_complex=Integration(self.raw,complex_ode=self.complex_raw)
        with only_complex.solve_ivp(lambda t,y:1j*y,(0,.1),[1j]) as result:
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.y[0,-1],1j*np.exp(.1j),rtol=1e-5)

    def test_deferred_callback_exceptions_preserve_identity(self):
        error=KeyboardInterrupt('complex ODE callback')
        def broken(*args):raise error
        for fun,options in ((broken,{}),(lambda t,y:1j*y,dict(events=broken)),
                (lambda t,y:1j*y,dict(method='BDF',jac=broken)),(broken,dict(method='BDF',vectorized=True))):
            for _ in range(3):
                with self.assertRaises(KeyboardInterrupt) as caught:
                    self.api.solve_ivp(fun,(0,1),[1+2j],**options)
                self.assertIs(caught.exception,error)
        with self.assertRaises(TypeError):
            self.api.solve_ivp(lambda t,y:['bad'],(0,1),[1j])

    def test_nested_and_independent_concurrent_solver_contexts(self):
        called=[]
        def nested(t,y):
            if not called:
                called.append(True)
                with self.api.solve_ivp(lambda t,y:1j*y,(0,.05),[1j],method='BDF') as inner:
                    self.assertTrue(inner.success,inner.message)
            return 1j*y
        with self.api.solve_ivp(nested,(0,.1),[1j],method='BDF') as result:
            self.assertTrue(result.success,result.message)
        def work(item):
            method=('RK23','RK45','DOP853','BDF')[item%4]
            with self.api.solve_ivp(lambda t,y:1j*y,(0,.2),[complex(item,1)],method=method,
                    rtol=1e-8,atol=1e-11) as result:
                self.assertTrue(result.success,result.message)
                return result.y[0,-1]
        with ThreadPoolExecutor(max_workers=4) as pool:
            actual=list(pool.map(work,range(12)))
        np.testing.assert_allclose(actual,(np.arange(12)+1j)*np.exp(.2j),rtol=1e-7)

    def test_concurrent_sparse_jacobian_paths(self):
        def work(item):
            use_complex=item%3==0
            rates=-np.linspace(1,30,32)
            if use_complex:rates=rates+1j*np.linspace(.3,2,32)
            initial=np.full(32,complex(item,1) if use_complex else float(item+1))
            matrix=sparse.diags(rates,format='csc')
            def rhs(t,y):return rates[:,None]*y if y.ndim==2 else rates*y
            options=(dict(jac=matrix) if item%2==0 else
                     dict(jac_sparsity=np.eye(32,dtype=bool),vectorized=True))
            method='BDF' if item%3!=2 else 'Radau'
            with self.api.solve_ivp(rhs,(0,.05),initial,method=method,
                    **options,rtol=1e-8,atol=1e-11,max_step=.02) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y[:,-1],initial*np.exp(.05*rates),rtol=3e-7)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work,range(18)))

    def test_exact_native_c_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/complex_ode_native.f90'
        target=self.folder/'complex-ode-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        result=fixture.run([target],cwd=self.folder,env=self.environment)
        self.assertIn('exact agreement passed for four methods',result)

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/complex_ode_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-complex-ode.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_original_complex_solver_program(self):
        source=(ROOT/'test/test_integrate_ivp_complex.f90').read_text()
        old=('    use scifort_integrate, only : dp, ivp_complex_event_set, &\n'
             '        ivp_complex_sparse_matrix, ivp_csc_matrix, ivp_status_event, &\n'
             '        ivp_status_invalid_argument, ivp_status_success, solve_ivp, &\n'
             '        solve_ivp_complex_result')
        new=('    use scifort_kinds, only : dp\n'
             '    use scifort_integrate_ivp_complex, only : ivp_complex_event_set, &\n'
             '        ivp_status_event, ivp_status_invalid_argument, ivp_status_success, &\n'
             '        solve_ivp => solve_ivp_complex, solve_ivp_complex_result\n'
             '    use scifort_integrate_sparse_jacobian, only : ivp_complex_sparse_matrix, ivp_csc_matrix')
        self.assertEqual(source.count(old),1)
        copied=self.folder/'test_integrate_ivp_complex.f90'
        copied.write_text(source.replace(old,new))
        target=self.folder/'test_integrate_ivp_complex.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,copied,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))
        source=ROOT/'test/test_integrate_sparse_lu.f90'
        target=self.folder/'test_integrate_sparse_lu.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))
