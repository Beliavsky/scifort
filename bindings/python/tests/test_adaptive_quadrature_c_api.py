# SPDX-License-Identifier: MIT
"""Adaptive quadrature: explicit dependency build, native agreement and callback safety."""
import ctypes as C
from pathlib import Path
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate
from build_library import ROOT
from scifort import _generated
from scifort.integrate import Integration
import test_quadrature_c_api as original


class AdaptiveQuadratureTests(unittest.TestCase):
    build_label='adaptive-quadrature'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/adaptive_quadrature_generated.f90')
    setup_fixture=staticmethod(original.QuadratureTests.setUpClass.__func__)
    assert_result=original.QuadratureTests.assert_result

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.adaptive=_generated.Adaptive_quadrature(cls.library)
        cls.api=Integration(cls.raw,cls.adaptive)

    def test_finite_infinite_reversed_and_breakpoint_integrals(self):
        for func,a,b in ((lambda x:x*x,0.,1.),(np.exp,1.,-1.),
                         (lambda x:np.exp(-x*x),-np.inf,np.inf),
                         (lambda x:np.exp(x),-np.inf,0.),
                         (lambda x:np.exp(-x),0.,np.inf)):
            result=self.api.quad(func,a,b)
            wanted,error=integrate.quad(func,a,b)
            self.assert_result(result,wanted,rtol=2e-10,atol=1e-11)
            self.assertGreaterEqual(result.outputs['abserr'],0.)
            self.assertGreater(result.outputs['neval'],0)
        for points in ([],[.3],[.8,.3,.3,0.,1.],np.array([.3,.8],dtype='>f8')):
            func=lambda x:abs(x-.3)
            result=self.api.quad(func,0,1,points=points)
            wanted=integrate.quad(func,0,1,points=points)[0]
            self.assert_result(result,wanted,rtol=1e-10,atol=1e-11)
        self.assert_result(self.api.quad(lambda x:1,1,1),0.)
        self.assertEqual(self.api.quad(np.exp,-np.inf,0,points=[]).status,6)

    def test_all_weight_modes_and_fourier_half_lines(self):
        for weight,wvar,func in (('cos',2.3,np.exp),('sin',2.3,np.exp),
            ('alg',(.2,.4),lambda x:1.),('alg-loga',(.2,.4),lambda x:1.),
            ('alg-logb',(.2,.4),lambda x:1.),('alg-log',(.2,.4),lambda x:1.),
            ('cauchy',.4,lambda x:x*x)):
            actual=self.api.quad(func,0,1,weight=weight,wvar=wvar)
            wanted=integrate.quad(func,0,1,weight=weight,wvar=wvar)[0]
            self.assert_result(actual,wanted,rtol=3e-10,atol=3e-11)
        for weight in ('cos','sin'):
            for a,b,func in ((0.,np.inf,lambda x:np.exp(-x)),
                             (-np.inf,0.,lambda x:np.exp(x))):
                actual=self.api.quad(func,a,b,weight=weight,wvar=2.3)
                wanted=integrate.quad(func,a,b,weight=weight,wvar=2.3)[0]
                self.assert_result(actual,wanted,rtol=3e-10,atol=3e-11)
        self.assertEqual(self.api.quad(np.exp,0,1,weight='cos').status,6)
        self.assertEqual(self.api.quad(np.exp,0,1,weight='cos',wvar=1,points=[]).status,6)
        with self.assertRaises(ValueError):self.api.quad(np.exp,0,1,weight='unknown')
        with self.assertRaises(ValueError):self.api.quad(np.exp,0,1,weight='alg',wvar=2)

    def test_vector_components_norms_and_native_strategy(self):
        for norm in ('2','max'):
            for a,b in ((0,1),(1,0)):
                func=lambda x:np.array([x*x,np.exp(x),np.sin(x)])
                actual=self.api.quad_vec(func,a,b,n_components=3,norm=norm,epsabs=1e-11)
                wanted=integrate.quad_vec(func,a,b,norm=norm,epsabs=1e-11)[0]
                self.assert_result(actual,wanted,field='values',rtol=3e-10,atol=2e-11)
                self.assertGreaterEqual(actual.outputs['abserr'],0.)
                self.assertGreaterEqual(actual.outputs['neval'],3*21)
        func=lambda x:[np.exp(-x),x*np.exp(-x)]
        self.assert_result(self.api.quad_vec(func,0,np.inf,n_components=2,epsabs=1e-10),
                           [1.,1.],field='values',rtol=3e-10)
        self.assert_result(self.api.quad_vec(lambda x:[abs(x-.3),x*x],0,1,n_components=2,
                                           points=[.3],epsabs=1e-10),[.29,1/3],field='values')
        self.assertEqual(self.api.quad_vec(lambda x:[],0,1,n_components=0).status,6)
        with self.assertRaises(ValueError):self.api.quad_vec(func,0,1,n_components=2,norm='bad')
        for n in (-1,True,1.5,2**31):
            with self.assertRaises((TypeError,ValueError)):
                self.api.quad_vec(func,0,1,n_components=n)

    def test_invalid_options_workspace_and_error_statuses(self):
        calls=[]
        def func(x):calls.append(x);return x*x
        for kwargs in (dict(limit=0),dict(limit=2**31-1),dict(epsabs=0,epsrel=0),
                       dict(points=[2.]),dict(points=[np.nan]),dict(weight='alg',wvar=(-1,0)),
                       dict(weight='cos',wvar=1,maxp1=0)):
            self.assertEqual(self.api.quad(func,0,1,**kwargs).status,6)
        self.assertEqual(calls,[])
        self.assertEqual(self.adaptive.quad(func,0,1,[],has_points=2).status,6)
        self.assertEqual(self.adaptive.quad_vec(lambda x:[x],0,1,[],norm=3).status,6)
        # A valid transport can return a native nonconvergence/subdivision status.
        result=self.api.quad(lambda x:np.sin(100*x),0,1,limit=1,epsabs=1e-14,epsrel=1e-14)
        self.assertNotEqual(result.status,0);self.assertNotIn(result.status,(8,9))
        result=self.api.quad(lambda x:np.nan,0,1,limit=10)
        self.assertNotEqual(result.status,0)

    def test_callback_failures_outputs_and_recovery(self):
        error=KeyboardInterrupt('adaptive callback failure');calls=[]
        def broken(x):
            calls.append(x)
            if len(calls)==5:raise error
            return [x,x*x]
        out=np.full(2,-99.)
        with self.assertRaises(KeyboardInterrupt) as caught:
            self.api.quad_vec(broken,0,1,n_components=2,out={'values':out},limit=10)
        self.assertIs(caught.exception,error);self.assertEqual(len(calls),5)
        np.testing.assert_array_equal(out,-99.)
        for result in (1,[1],[1j,2j],['bad','bad']):
            with self.assertRaises(TypeError):
                self.api.quad_vec(lambda x:result,0,1,n_components=2,out={'values':out},limit=10)
            np.testing.assert_array_equal(out,-99.)
        def scalar_failure(x):raise error
        with self.assertRaises(KeyboardInterrupt) as caught:self.api.quad(scalar_failure,0,1,limit=10)
        self.assertIs(caught.exception,error)
        self.assert_result(self.api.quad_vec(lambda x:[x,x*x],0,1,n_components=2),[.5,1/3],field='values')
        out=np.zeros(2)
        result=self.api.quad_vec(lambda x:[x,x*x],0,1,n_components=2,out={'values':out})
        self.assertTrue(np.shares_memory(out,result.outputs['values']))
        with self.assertRaises(ValueError):
            self.api.quad_vec(lambda x:[x,x*x],0,1,n_components=2,out={'values':np.empty(3)})

    def test_nested_and_independent_concurrent_calls(self):
        def nested(x):return self.api.quad(lambda y:x*y,0,1).outputs['value']
        self.assert_result(self.api.quad(nested,0,1),.25)
        def vector(x):
            inner=self.api.quad_vec(lambda y:[x*y,x*y*y],0,1,n_components=2)
            return inner.outputs['values']
        self.assert_result(self.api.quad_vec(vector,0,1,n_components=2),[.25,1/6],field='values')
        with ThreadPoolExecutor(max_workers=4) as pool:
            results=list(pool.map(lambda k:self.api.quad(lambda x:k*x*x,0,1).outputs['value'],range(12)))
        np.testing.assert_allclose(results,np.arange(12)/3,rtol=3e-13,atol=1e-13)

    def test_native_and_c_cpp_clients(self):
        from build_library import run_compiler
        target=self.folder/'test_adaptive_quadrature_c_api.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test/test_adaptive_quadrature_c_api.f90',
                     *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',original.run([target],cwd=self.folder,env=self.environment))
        source=ROOT/'bindings/cabi_config/tests/fixtures/adaptive_quadrature_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:raise unittest.SkipTest(compiler+' required')
            target=self.folder/(compiler+'-adaptive.exe')
            original.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                          self.path,'-o',target],cwd=self.folder)
            original.run([target],cwd=self.folder,env=self.environment)

    def test_existing_native_quadrature_and_weighted_programs(self):
        from build_library import run_compiler
        for name in ('test_integrate_quadrature','test_integrate_quadpack_modes'):
            source=(ROOT/'test'/(name+'.f90')).read_text()
            if name=='test_integrate_quadrature':
                old=('    use scifort_integrate, only : cumulative_simpson, cumulative_trapezoid, dp, fixed_quad, &\n'
                     '        integrate_status_invalid_argument, newton_cotes, quad, quad_status_invalid_argument, &\n'
                     '        quad_status_success, romb, simpson, trapezoid')
                replacement=('    use scifort_kinds, only : dp\n'
                     '    use scifort_integrate_quadrature, only : cumulative_simpson, cumulative_trapezoid, &\n'
                     '        fixed_quad, integrate_status_invalid_argument, newton_cotes, romb, simpson, trapezoid\n'
                     '    use scifort_integrate_quadpack, only : quad, quad_status_invalid_argument, quad_status_success')
            else:
                old='    use scifort_integrate, only : dp, quad, quad_status_invalid_argument, quad_status_success'
                replacement=('    use scifort_kinds, only : dp\n'
                     '    use scifort_integrate_quadpack, only : quad, quad_status_invalid_argument, quad_status_success')
            self.assertEqual(source.count(old),1)
            copy=self.folder/(name+'.f90');copy.write_text(source.replace(old,replacement))
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,copy,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            output=original.run([target],cwd=self.folder,env=self.environment)
            self.assertIn('pass',output.lower())
