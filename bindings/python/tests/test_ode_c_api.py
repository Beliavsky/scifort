# SPDX-License-Identifier: MIT
"""Generated real ODE solver/results: native contracts and Python conventions."""
import copy
import gc
import pickle
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate, sparse
from build_library import ROOT, run_compiler
from scifort import _generated
from scifort.integrate import Integration
import test_quadrature_c_api as fixture


class ODETests(unittest.TestCase):
    build_label = 'real-ode'
    roots = ('src/c_api/generated/quadrature_generated.f90','src/c_api/generated/ode_generated.f90')
    setup_fixture = staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.ode = _generated.Ode(cls.library)
        cls.api = Integration(cls.raw,ode=cls.ode)

    def test_all_methods_reference_values_dense_and_layout(self):
        times = np.linspace(0,1,11)
        for method in ('RK23','RK45','DOP853','Radau','BDF','LSODA'):
            with self.api.solve_ivp(lambda t,y:-2*y,(0,1),[1.],method=method,
                    rtol=1e-8,atol=1e-11,t_eval=times,dense_output=True) as result:
                self.assertTrue(result.success,(method,result.message))
                self.assertEqual(result.status,0)
                np.testing.assert_array_equal(result.t,times)
                np.testing.assert_allclose(result.y[0],np.exp(-2*times),rtol=4e-7,atol=2e-10)
                np.testing.assert_allclose(result.sol(.35),[np.exp(-.7)],rtol=4e-7)
                self.assertEqual(result.sol([]).shape,(1,0))
                self.assertGreater(result.nfev,0)
                self.assertIsNone(result.t_events)
                with self.assertRaises(ValueError):
                    result.sol(2.)
            self.assertTrue(result.closed)
            np.testing.assert_allclose(result.y[0,-1],np.exp(-2),rtol=4e-7)

    def test_vector_states_directions_tolerances_and_empty_output_presence(self):
        def fun(t,y):
            return np.array([y[1],-y[0]])
        times = np.linspace(0,2,21)
        with self.api.solve_ivp(fun,(0,2),[0.,1.],t_eval=times,rtol=[1e-8,2e-8],atol=1e-11) as result:
            expected = integrate.solve_ivp(fun,(0,2),[0.,1.],t_eval=times,rtol=[1e-8,2e-8],atol=1e-11)
            np.testing.assert_allclose(result.y,expected.y,rtol=2e-8,atol=3e-10)
        for evaluation in (None,[],[1.,.5,0.]):
            with self.api.solve_ivp(lambda t,y:-y,(1,0),[1.],t_eval=evaluation) as result:
                self.assertTrue(result.success,result.message)
                if evaluation == []:
                    self.assertEqual(result.y.shape,(1,0))
                else:
                    np.testing.assert_allclose(result.y[0],np.exp(1-result.t),rtol=.003)
        with self.api.solve_ivp(lambda t,y:-y,(0,0),[2.],dense_output=True) as result:
            self.assertTrue(result.success)
            np.testing.assert_array_equal(result.sol(0),[2.])

    def test_events_scalar_vector_grouping_and_occurrence_limits(self):
        def stop(t,y):
            return y[0]-.5
        stop.terminal = True
        stop.direction = -1
        with self.api.solve_ivp(lambda t,y:-y,(0,2),[1.],events=stop,
                rtol=1e-9,atol=1e-12,dense_output=True) as result:
            self.assertEqual(result.status,1)
            np.testing.assert_allclose(result.t_events[0],[np.log(2)],rtol=3e-9)
            np.testing.assert_allclose(result.y_events[0],[[.5]],atol=2e-13)
            np.testing.assert_array_equal(result.event_times_for(0),result.t_events[0])
            np.testing.assert_array_equal(result.event_states_for(0),result.y_events[0])
            self.assertEqual(result.event_times_for(-1).size,0)
        early = lambda t,y:y[0]-.8
        with self.api.solve_ivp(lambda t,y:-y,(0,2),[1.],events=[early,stop],
                rtol=1e-9,atol=1e-12) as result:
            self.assertEqual(result.status,1)
            np.testing.assert_array_equal(result.event_counts,[1,1])
            np.testing.assert_allclose([x[0] for x in result.t_events],[-np.log(.8),np.log(2)],rtol=4e-9)
        def periodic(t,y):
            return np.sin(4*np.pi*t)
        periodic.terminal = 2
        with self.api.solve_ivp(lambda t,y:np.ones_like(y),(0,2),[0.],events=[periodic],
                max_step=.03) as result:
            self.assertEqual(result.status,1)
            np.testing.assert_array_equal(result.event_counts,[2])

    def test_jacobians_constant_dense_csc_patterns_and_vectorized_rhs(self):
        matrix = np.diag([-2.,-40.])
        for method in ('BDF','Radau'):
            for jac in (matrix,sparse.csc_matrix(matrix),lambda t,y:matrix):
                with self.api.solve_ivp(lambda t,y:matrix@y,(0,1),[1.,1.],method=method,
                        jac=jac,rtol=1e-8,atol=1e-11) as result:
                    self.assertTrue(result.success,result.message)
                    np.testing.assert_allclose(result.y[:,-1],np.exp([-2.,-40.]),rtol=8e-7,atol=4e-11)
            shapes = []
            def vectorized(t,y):
                shapes.append(y.shape)
                self.assertEqual(y.ndim,2)
                return matrix@y
            with self.api.solve_ivp(vectorized,(0,.3),[1.,1.],method=method,vectorized=True,
                    rtol=1e-7,atol=1e-10) as result:
                self.assertTrue(result.success,result.message)
            self.assertGreater(max(x[1] for x in shapes),1)
            with self.api.solve_ivp(lambda t,y:matrix@y,(0,.3),[1.,1.],method=method,
                    jac_sparsity=np.eye(2,dtype=bool)) as result:
                self.assertTrue(result.success,result.message)

    def test_odeint_argument_order_jacobians_and_diagnostic_outputs(self):
        times = [0,.2,.2,.5,1.]
        for tfirst in (False,True):
            fun = (lambda t,y,a:-a*y) if tfirst else (lambda y,t,a:-a*y)
            with self.api.odeint_result(fun,[1.],times,args=(2.,),tfirst=tfirst,
                    full_output=True,rtol=1e-8,atol=1e-11) as result:
                self.assertTrue(result.success,result.message)
                self.assertEqual(result.y.shape,(5,1))
                np.testing.assert_allclose(result.y[:,0],np.exp(-2*np.array(times)),rtol=4e-7)
                self.assertGreater(result.lenrw,0)
                self.assertEqual(result.diagnostics['hu'].shape,(4,))
                self.assertIsNone(result.sol)
        matrix = np.diag([-1000.,-2.])
        fun = lambda y,t:matrix@y
        for col_deriv in (False,True):
            jac = (lambda y,t:np.array([[-1000.,-2.]]).T) if col_deriv else (
                   lambda y,t:np.array([[-1000.,-2.]]))
            actual,info = self.api.odeint(fun,[1.,1.],[0,.1,.5,1.],Dfun=jac,
                col_deriv=col_deriv,ml=0,mu=0,full_output=True,rtol=1e-7,atol=1e-10)
            np.testing.assert_allclose(actual[-1],[0.,np.exp(-2)],rtol=5e-6,atol=3e-9)
            self.assertTrue(info['message'])
        actual = self.api.odeint(lambda y,t:-y,[1.],[1.,.5,.5,0.])
        np.testing.assert_allclose(actual[:,0],np.exp(1-np.array([1.,.5,.5,0.])),rtol=8e-7)

    def test_lsoda_specific_controls_packed_jacobian_and_diagnostics(self):
        matrix = np.diag([-1000.,-2.])
        called = []
        def jac(t,y):
            called.append(t)
            return np.array([[-1000.,-2.]])
        with self.api.solve_ivp(lambda t,y:matrix@y,(0,1),[1.,1.],method='LSODA',
                t_eval=[0,.2,.5,1.],jac=jac,lband=0,uband=0,rtol=1e-7,atol=1e-10,
                first_step=1e-5,max_step=.1,min_step=1e-12,max_order_adams=8,
                max_order_bdf=3,print_switches=False,max_hnil=0,tcrit=[.4],
                output_limit=10000,collect_output=True) as result:
            self.assertTrue(result.success,result.message)
            self.assertTrue(called)
            np.testing.assert_allclose(result.y[:,-1],[0.,np.exp(-2)],rtol=1e-5,atol=1e-9)
            self.assertEqual(result.diagnostics['hu'].shape,(3,))
            self.assertTrue(np.all(np.isin(result.diagnostics['mused'],[1,2])))
        with self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],tcrit=[]) as result:
            self.assertFalse(result.success)
            self.assertEqual(result.status,-2)

    def test_invalid_inputs_numeric_failures_and_ownership(self):
        for kwargs in (dict(rtol=-1),dict(atol=-1),dict(first_step=0),dict(max_step=0),
                       dict(max_steps=0),dict(t_eval=[2]),dict(max_order_adams=12)):
            with self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],**kwargs) as result:
                self.assertFalse(result.success)
                self.assertEqual(result.status,-2)
                self.assertTrue(result.message)
        for call in (lambda:self.api.solve_ivp(lambda t,y:y,(0,1),[1+1j]),
                     lambda:self.api.solve_ivp(lambda t,y:y,(0,1,2),[1.]),
                     lambda:self.api.solve_ivp(lambda t,y:y,(0,1),[1.],method='unknown')):
            with self.assertRaises((TypeError,ValueError)):
                call()
        result = self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],dense_output=True)
        for call in (lambda:copy.copy(result._handle),lambda:pickle.dumps(result._handle),
                     lambda:copy.copy(result),lambda:pickle.dumps(result)):
            with self.assertRaises(TypeError):
                call()
        result.close()
        result.close()
        with self.assertRaises(ValueError):
            result.sol(.5)
        with self.assertRaises(ValueError):
            self.ode.info(result._handle)
        with self.assertRaises(TypeError):
            self.ode.info(None)

    def test_callback_exceptions_recovery_and_retained_state_copies(self):
        error = KeyboardInterrupt('ODE callback error')
        def broken(*args):
            raise error
        def vectorized(t,y):
            if y.shape[1]>1:
                raise error
            return -y
        calls = [lambda:self.api.solve_ivp(broken,(0,1),[1.]),
                 lambda:self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],method='BDF',jac=broken),
                 lambda:self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],events=broken),
                 lambda:self.api.solve_ivp(vectorized,(0,1),[1.,2.],method='BDF',vectorized=True),
                 lambda:self.api.odeint_result(broken,[1.],[0,1])]
        for call in calls:
            with self.assertRaises(KeyboardInterrupt) as caught:
                call()
            self.assertIs(caught.exception,error)
        saved = []
        def rhs(t,y):
            self.assertFalse(y.flags.writeable)
            saved.append(y)
            return -y
        with self.api.solve_ivp(rhs,(0,1),[1.]) as result:
            self.assertTrue(result.success,result.message)
        np.testing.assert_array_equal(saved[0],[1.])
        gc.collect()

    def test_reentry_and_concurrent_independent_results(self):
        def nested(t,y):
            with self.api.solve_ivp(lambda x,z:-z,(0,.05),[1.],method='BDF') as inside:
                self.assertTrue(inside.success,inside.message)
            return -y
        with self.api.solve_ivp(nested,(0,.05),[1.],method='BDF') as result:
            self.assertTrue(result.success,result.message)
        methods = ['RK23','RK45','DOP853','Radau','BDF','LSODA']*2
        def work(method):
            with self.api.solve_ivp(lambda t,y:-y,(0,.1),[1.],method=method) as result:
                self.assertTrue(result.success,(method,result.message))
                return result.y[0,-1]
        with ThreadPoolExecutor(max_workers=4) as pool:
            np.testing.assert_allclose(list(pool.map(work,methods)),np.exp(-.1),rtol=.003)

    def test_original_real_solver_programs(self):
        names = ['test_integrate_ivp','test_integrate_odeint','test_integrate_lsoda_rejections',
                 'test_integrate_lsoda_stiff_switch','test_integrate_lsoda_transfer','test_integrate_lsoda_work_counts']
        replacements = {
            'test_integrate_ivp': (
                '    use scifort_integrate, only : dp, ivp_csc_matrix, ivp_event_set, ivp_sparse_matrix, &\n'
                '        ivp_status_event, ivp_status_invalid_argument, ivp_status_success, solve_ivp, &\n'
                '        solve_ivp_result',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_ivp\n'
                '    use scifort_integrate_sparse_jacobian, only : ivp_csc_matrix, ivp_sparse_matrix'),
            'test_integrate_odeint': (
                '    use scifort_integrate, only : dp, ivp_status_invalid_argument, ivp_status_max_steps, &\n'
                '        odeint, odeint_result, odeint_tfirst',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_ivp, only : ivp_status_invalid_argument, ivp_status_max_steps\n'
                '    use scifort_integrate_odeint')}
        for name in names:
            source = (ROOT/'test'/(name+'.f90')).read_text()
            if name in replacements:
                old,new = replacements[name]
                self.assertEqual(source.count(old),1)
                source = source.replace(old,new)
            copied = self.folder/(name+'.f90')
            copied.write_text(source)
            target = self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,copied,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_exact_native_c_comparison(self):
        source = ROOT/'bindings/cabi_config/tests/fixtures/ode_native.f90'
        target = self.folder/'ode-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source = ROOT/'bindings/cabi_config/tests/fixtures/ode_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool = shutil.which(compiler)
            if not tool:
                continue
            target = self.folder/(compiler+'-ode.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
