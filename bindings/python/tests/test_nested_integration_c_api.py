# SPDX-License-Identifier: MIT
"""Generated nested integration and native Lebedev rule interfaces."""
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate
from build_library import ROOT, run_compiler
from scifort import _generated
from scifort.integrate import Integration
import test_quadrature_c_api as fixture


class NestedIntegrationTests(unittest.TestCase):
    build_label = 'nested-integration'
    roots = ('src/c_api/generated/quadrature_generated.f90',
             'src/c_api/generated/nested_integration_generated.f90')
    setup_fixture = staticmethod(fixture.QuadratureTests.setUpClass.__func__)
    assert_result = fixture.QuadratureTests.assert_result

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.nested = _generated.Nested_integration(cls.library)
        cls.api = Integration(cls.raw,nested=cls.nested)

    def test_double_and_triple_references_and_argument_order(self):
        f = lambda y,x: x+2*y
        self.assert_result(self.api.dblquad(f,0,1,lambda x:x,lambda x:2*x),
                           integrate.dblquad(f,0,1,lambda x:x,lambda x:2*x)[0])
        f = lambda z,y,x: x+2*y+3*z
        bounds = (0,1,0,lambda x:x,lambda x,y:x+y,lambda x,y:2*x+y)
        self.assert_result(self.api.tplquad(f,*bounds),integrate.tplquad(f,*bounds)[0])
        self.assert_result(self.api.dblquad(lambda y,x:x*y,1,0,0,1),-.25)
        self.assert_result(self.api.dblquad(lambda y,x:np.exp(-x-y),0,np.inf,0,np.inf),1.,
                           rtol=2e-8,atol=2e-10)

    def test_nquad_variable_bounds_and_dimensions(self):
        ranges = [lambda y,x:(x+y,x+2*y),lambda x:(0,x),(0,1)]
        f = lambda z,y,x:x+2*y+3*z
        self.assert_result(self.api.nquad(f,ranges),integrate.nquad(f,ranges)[0])
        for d in (1,2,3):
            self.assert_result(self.api.nquad(lambda *x:np.prod(x),[(0,1)]*d),.5**d)
        seen = []
        def bounds(axis,x):
            self.assertFalse(x.flags.writeable)
            seen.append((axis,x.copy()))
            return (0,1)
        self.assert_result(self.nested.nquad(lambda x:np.prod(x),2,bounds),.25)
        self.assertEqual({axis for axis,x in seen},{1,2})
        self.assertTrue(all(x.shape==(2,) for axis,x in seen))

    def test_invalid_options_and_deferred_exceptions(self):
        calls = []
        for kwargs in (dict(limit=0),dict(limit=2**31-1),dict(epsabs=-1,epsrel=0)):
            self.assertEqual(self.api.dblquad(lambda y,x:calls.append(x) or 1,0,1,0,1,
                                             **kwargs).status,6)
        self.assertEqual(calls,[])
        self.assertEqual(self.api.nquad(lambda *x:1,[]).status,6)
        error = KeyboardInterrupt('nested callback')
        def broken(*args):
            raise error
        attempts = [lambda:self.api.dblquad(broken,0,1,0,1),
                    lambda:self.api.dblquad(lambda y,x:1,0,1,broken,1),
                    lambda:self.api.tplquad(broken,0,1,0,1,0,1),
                    lambda:self.api.tplquad(lambda z,y,x:1,0,1,0,1,broken,1),
                    lambda:self.api.nquad(broken,[(0,1)]),
                    lambda:self.api.nquad(lambda x:1,[broken])]
        for attempt in attempts:
            with self.assertRaises(KeyboardInterrupt) as caught:
                attempt()
            self.assertIs(caught.exception,error)
        with self.assertRaises(TypeError):
            self.api.nquad(lambda x:1,[(0,)])
        with self.assertRaises(TypeError):
            self.api.tplquad(lambda z,y,x:1,0,1,0,1,0,[1])
        self.assert_result(self.api.dblquad(lambda y,x:1,0,1,0,1),1.)

    def test_reentry_and_independent_concurrent_contexts(self):
        def inner(y,x):
            return self.api.dblquad(lambda v,u:x+y,0,1,0,1).outputs['value']
        self.assert_result(self.api.dblquad(inner,0,1,0,1),1.)
        def work(k):
            return self.api.nquad(lambda y,x:k*(x+y),[(0,1),(0,1)]).outputs['value']
        with ThreadPoolExecutor(max_workers=4) as pool:
            np.testing.assert_allclose(list(pool.map(work,range(1,9))),np.arange(1,9),rtol=2e-14)

    def test_lebedev_all_orders_shapes_moments_and_buffers(self):
        orders = list(range(3,32,2))+list(range(35,132,6))
        for order in orders:
            result = self.api.lebedev_rule(order)
            self.assertEqual(result.status,0)
            x,w = result.outputs['points'],result.outputs['weights']
            self.assertEqual(x.shape,(3,w.size))
            self.assertEqual(result.outputs['n_used'],w.size)
            np.testing.assert_allclose(np.sum(x*x,axis=0),1,rtol=0,atol=5e-16)
            np.testing.assert_allclose(w.sum(),4*np.pi,rtol=2e-14)
            np.testing.assert_allclose(x@w,0,atol=2e-15)
            np.testing.assert_allclose((x*x)@w,4*np.pi/3,rtol=3e-14)
        self.assertEqual(w.size,5810)
        out = dict(points=np.empty((3,6),order='F'),weights=np.empty(6))
        result = self.api.lebedev_rule(3,out=out)
        self.assertEqual(result.status,0)
        self.assertIs(result.outputs['points'],out['points'])
        for order in (0,4,132):
            result = self.api.lebedev_rule(order)
            self.assertEqual(result.status,2)
            self.assertEqual(result.outputs['points'].shape,(3,0))
        self.assertEqual(self.nested.lebedev_rule(3,r=2,m=6).status,1)
        self.assertEqual(self.nested.lebedev_rule(3,r=3,m=5).status,1)

    def test_native_regressions(self):
        replacements = {
            'test_integrate_nested': (
                '    use scifort_integrate, only : dblquad, dp, nquad, quad_status_invalid_argument, &\n'
                '        quad_status_success, tplquad',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_nested, only : dblquad, nquad, tplquad\n'
                '    use scifort_integrate_quadpack, only : quad_status_invalid_argument, quad_status_success'),
            'test_integrate_lebedev': (
                '    use scifort_integrate, only : dp,lebedev_rule,integrate_status_success, &\n'
                '        integrate_status_invalid_argument',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_lebedev, only : lebedev_rule\n'
                '    use scifort_integrate_quadrature, only : integrate_status_success, &\n'
                '        integrate_status_invalid_argument')}
        for name,(old,new) in replacements.items():
            source = (ROOT/'test'/(name+'.f90')).read_text()
            self.assertEqual(source.count(old),1)
            copy = self.folder/(name+'.f90')
            copy.write_text(source.replace(old,new))
            target = self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,copy,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            output = fixture.run([target],cwd=self.folder,env=self.environment)
            self.assertTrue('PASS' in output or 'passed' in output)

    def test_strict_c_cpp_clients(self):
        source = ROOT/'bindings/cabi_config/tests/fixtures/nested_integration_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool = shutil.which(compiler)
            if not tool:
                continue
            target = self.folder/(compiler+'-nested.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_exact_native_c_agreement(self):
        source = ROOT/'bindings/cabi_config/tests/fixtures/nested_integration_native.f90'
        target = self.folder/'native-c.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))
