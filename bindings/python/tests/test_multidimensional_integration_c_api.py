# SPDX-License-Identifier: MIT
"""Tanh-sinh, explicit-state QMC and multidimensional scalar/vector cubature."""
from pathlib import Path
from types import SimpleNamespace
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate
from scipy.stats import qmc
from build_library import ROOT,run_compiler
from scifort import _generated
from scifort.integrate import Integration
from scifort.random import RandomState
import test_quadrature_c_api as fixture


class MultidimensionalIntegrationTests(unittest.TestCase):
    build_label='multidimensional-integration'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/adaptive_quadrature_generated.f90',
           'src/c_api/generated/multidimensional_integration_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)
    assert_result=fixture.QuadratureTests.assert_result

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.multidimensional=_generated.Multidimensional_integration(cls.library)
        cls.api=Integration(cls.raw,_generated.Adaptive_quadrature(cls.library),cls.multidimensional)
        cls.owner=SimpleNamespace(_library=cls.library)

    def rng(self,seed=17):return RandomState(self.owner,seed)

    def test_tanhsinh_reference_endpoints_and_statuses(self):
        for func,a,b in ((lambda x:x*x,0.,1.),(lambda x:1/np.sqrt(x),0.,1.),
                         (lambda x:np.exp(-x),0.,np.inf),
                         (lambda x:np.exp(-x*x),-np.inf,np.inf),
                         (lambda x:np.exp(-x*x),np.inf,-np.inf)):
            result=self.api.tanhsinh(func,a,b)
            expected=integrate.tanhsinh(func,a,b).integral
            self.assert_result(result,expected,rtol=2e-11,atol=2e-12)
            self.assertGreater(result.outputs['neval'],0)
            self.assertGreaterEqual(result.outputs['abserr'],0.)
        self.assert_result(self.api.tanhsinh(lambda x:1,1,1),0.)
        calls=[]
        for kwargs in (dict(maxlevel=-1),dict(maxlevel=2**31-1),dict(maxlevel=27),
                       dict(minlevel=11),dict(atol=-1),dict(rtol=np.nan)):
            self.assertEqual(self.api.tanhsinh(lambda x:calls.append(x) or x,0,1,**kwargs).status,2)
        self.assertEqual(calls,[])
        self.assertEqual(self.api.tanhsinh(lambda x:np.nan,0,1).status,3)
        self.assertEqual(self.api.tanhsinh(lambda x:np.exp(x),0,1,maxlevel=0,minlevel=0).status,4)

    def test_qmc_exact_replay_constant_integrals_and_references(self):
        first=self.rng(20261210);second=self.rng(20261210)
        before=first.state
        f=lambda x:np.prod(x)
        a=[0.,0.];b=[1.,1.]
        actual=self.api.qmc_quad(f,a,b,first,n_estimates=4,n_points=256)
        repeat=self.api.qmc_quad(f,a,b,second,n_estimates=4,n_points=256)
        self.assertEqual(actual.status,0);self.assertEqual(actual.outputs,repeat.outputs)
        np.testing.assert_array_equal(first.state,second.state)
        self.assertFalse(np.array_equal(first.state,before))
        self.assertEqual(actual.outputs['neval'],1024)
        self.assertLess(abs(actual.outputs['value']-.25),.01)
        self.assertGreaterEqual(actual.outputs['standard_error'],0.)
        reference=integrate.qmc_quad(lambda x:np.prod(x,axis=0),a,b,n_estimates=4,n_points=256,
                                    qrng=qmc.Halton(2,scramble=True,seed=20261210))
        self.assertLess(abs(reference.integral-.25),.01)
        for n in (1,4):
            result=self.api.qmc_quad(lambda x:1.,[1.,0.],[0.,2.],self.rng(),n_estimates=n,n_points=16)
            self.assert_result(result,-2.)
            if n==1:self.assertTrue(np.isnan(result.outputs['standard_error']))
            else:self.assertEqual(result.outputs['standard_error'],0.)
        state=self.rng();before=state.state
        self.assert_result(self.api.qmc_quad(lambda x:1,[0.,0.],[0.,1.],state),0.)
        np.testing.assert_array_equal(state.state,before)
        for kwargs in (dict(n_estimates=0),dict(n_points=0),dict(n_estimates=50000),dict(n_estimates=1,n_points=2**31-1),
                       dict(n_estimates=2**31-1,n_points=2)):
            result=self.api.qmc_quad(f,a,b,state,**kwargs)
            self.assertEqual(result.status,2);np.testing.assert_array_equal(state.state,before)
        self.assertEqual(self.api.qmc_quad(f,[0.],[np.inf],state).status,2)
        self.assertEqual(self.api.qmc_quad(f,[],[],state).status,1)

    def test_cubature_scalar_rules_points_and_infinite_limits(self):
        for rule in ('gk21','gk15','genz-malik'):
            actual=self.api.cubature(lambda x:np.prod(x),[0.,0.],[1.,1.],rule=rule)
            reference=integrate.cubature(lambda x:np.prod(x,axis=1),[0.,0.],[1.,1.],rule=rule)
            self.assert_result(actual,reference.estimate,rtol=2e-12,atol=2e-13)
            self.assertEqual(actual.outputs['subdivisions'],0)
        a=[0.,0.];b=[1.,1.]
        self.assertEqual(self.api.cubature(np.prod,a,b,rule='gauss-kronrod').outputs,
                         self.api.cubature(np.prod,a,b,rule='gk21').outputs)
        self.assert_result(self.api.cubature(np.prod,[1.,0.],[0.,1.],rule='genz-malik'),-.25)
        points=np.array([[.25,.75],[.5,.5],[.8,.1]],dtype='>f8')
        cusp=lambda x:abs(x[0]-.25)+abs(x[1]-.75)
        for p in (points,points[::-1],np.empty((0,2))):
            self.assert_result(self.api.cubature(cusp,a,b,points=p,rule='genz-malik'),.625,
                               rtol=2e-9,atol=2e-10)
        self.assert_result(self.api.cubature(lambda x:np.exp(-x[0]*x[0]),[-np.inf],[np.inf],
                                           rule='gk15',rtol=1e-9),np.sqrt(np.pi),rtol=2e-9)
        self.assertEqual(self.api.cubature(np.prod,a,b,max_subdivisions=-1).status,2)
        self.assertEqual(self.api.cubature(np.prod,[],[]).status,1)
        self.assertEqual(self.api.cubature(np.prod,[0.],[1.],rule='genz-malik').status,2)
        with self.assertRaises(ValueError):self.api.cubature(np.prod,a,b,points=[.5,.5])
        with self.assertRaises(ValueError):self.api.cubature(np.prod,a,b,rule='bad')

    def test_cubature_vectors_shapes_and_buffers(self):
        f=lambda x:np.array([np.prod(x),sum(x),1.])
        for rule in ('gk21','gk15','genz-malik'):
            result=self.api.cubature_vec(f,[0.,0.],[1.,1.],n_components=3,rule=rule)
            self.assert_result(result,[.25,1.,1.],field='values')
            self.assertTrue(np.all(result.outputs['errors']>=0))
        out=np.full(3,-99.);errors=np.full(3,-99.)
        result=self.api.cubature_vec(f,[0.,0.],[1.,1.],n_components=3,rule='genz-malik',
                                     out={'values':out,'errors':errors})
        self.assertTrue(np.shares_memory(result.outputs['values'],out))
        self.assert_result(result,[.25,1.,1.],field='values')
        with self.assertRaises(ValueError):
            self.api.cubature_vec(f,[0.,0.],[1.,1.],n_components=3,out={'values':out,'errors':out})
        self.assertEqual(self.api.cubature_vec(lambda x:[],[0.],[1.],n_components=0).status,1)
        for n in (-1,True,1.5,2**31):
            with self.assertRaises((TypeError,ValueError)):
                self.api.cubature_vec(f,[0.,0.],[1.,1.],n_components=n)
        limited=self.api.cubature(lambda x:sum(np.cos(x)),[0.,0.,0.],[1.,1.,1.],
                                  rule='genz-malik',rtol=1e-15,max_subdivisions=0)
        self.assertEqual(limited.status,4)

    def test_owned_callback_inputs_and_exception_state_rollback(self):
        saved=[]
        def record(x):
            self.assertFalse(x.flags.writeable);saved.append(x);return np.prod(x)
        state=self.rng();before=state.state
        self.api.qmc_quad(record,[0.,0.],[1.,1.],state,n_estimates=1,n_points=8)
        self.assertEqual(len(saved),8);self.assertTrue(saved[0].flags.owndata)
        retained=saved[0].copy()
        self.api.qmc_quad(np.prod,[0.,0.],[1.,1.],self.rng(),n_estimates=1,n_points=8)
        np.testing.assert_array_equal(saved[0],retained)
        state=self.rng();before=state.state;error=KeyboardInterrupt('QMC integrand failure');calls=[]
        def broken(x):
            calls.append(x)
            if len(calls)==3:raise error
            return np.prod(x)
        with self.assertRaises(KeyboardInterrupt) as caught:
            self.api.qmc_quad(broken,[0.,0.],[1.,1.],state,n_estimates=2,n_points=8)
        self.assertIs(caught.exception,error);self.assertEqual(len(calls),3)
        np.testing.assert_array_equal(state.state,before)
        numerical=self.api.qmc_quad(lambda x:np.nan,[0.],[1.],state,n_estimates=1,n_points=8)
        self.assertEqual(numerical.status,3)
        self.assertFalse(np.array_equal(state.state,before))
        def mutate(x):x[0]=0;return 1.
        with self.assertRaises(ValueError):
            self.api.qmc_quad(mutate,[0.],[1.],self.rng(),n_estimates=1,n_points=8)

    def test_vector_callback_error_canaries_and_recovery(self):
        out=np.full(2,-99.);errors=np.full(2,-99.);error=KeyboardInterrupt('cubature callback')
        calls=[]
        def broken(x):
            calls.append(x)
            if len(calls)==3:raise error
            return [np.prod(x),sum(x)]
        with self.assertRaises(KeyboardInterrupt) as caught:
            self.api.cubature_vec(broken,[0.,0.],[1.,1.],n_components=2,rule='genz-malik',
                                   out={'values':out,'errors':errors})
        self.assertIs(caught.exception,error)
        for array in (out,errors):np.testing.assert_array_equal(array,-99.)
        for value in (1.,[1],[1j,2j],['a','b']):
            with self.assertRaises(TypeError):
                self.api.cubature_vec(lambda x:value,[0.,0.],[1.,1.],n_components=2,
                    rule='genz-malik',out={'values':out,'errors':errors})
            np.testing.assert_array_equal(out,-99.);np.testing.assert_array_equal(errors,-99.)
        self.assert_result(self.api.cubature_vec(lambda x:[np.prod(x),sum(x)],
            [0.,0.],[1.,1.],n_components=2,rule='genz-malik'),[.25,1.],field='values')

    def test_nested_and_concurrent_independent_contexts(self):
        def nested_scalar(x):return self.api.tanhsinh(lambda t:x*t,0,1).outputs['value']
        self.assert_result(self.api.tanhsinh(nested_scalar,0,1),.25,atol=1e-12)
        def nested_vector(x):
            value=self.api.cubature(np.prod,[0.,0.],[1.,1.],rule='genz-malik').outputs['value']
            return [value*np.prod(x)]
        self.assert_result(self.api.cubature_vec(nested_vector,[0.,0.],[1.,1.],
            n_components=1,rule='genz-malik'),[.0625],field='values')
        def independent_nested_state(x):
            return self.api.qmc_quad(lambda y:2.,[0.],[1.],self.rng(100),
                                     n_estimates=1,n_points=2).outputs['value']
        self.assert_result(self.api.qmc_quad(independent_nested_state,[0.],[1.],self.rng(101),
                                            n_estimates=1,n_points=2),2.)
        state=self.rng();before=state.state
        def same_state(x):return self.api.qmc_quad(np.prod,[0.],[1.],state,n_estimates=1,n_points=4).outputs['value']
        with self.assertRaises(RuntimeError):
            self.api.qmc_quad(same_state,[0.],[1.],state,n_estimates=1,n_points=4)
        np.testing.assert_array_equal(state.state,before)
        for repeat in range(4):
            with ThreadPoolExecutor(max_workers=8) as pool:
                results=list(pool.map(lambda k:self.api.qmc_quad(lambda x:float(k),[0.,0.],[1.,1.],
                    self.rng(k+1+repeat*8),n_estimates=2,n_points=64).outputs['value'],range(16)))
            np.testing.assert_array_equal(results,np.arange(16))

    def test_native_c_and_cpp_clients(self):
        target=self.folder/'test_multidimensional_integration_c_api.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,
            ROOT/'test/test_multidimensional_integration_c_api.f90',*self.objects,'-o',target],
            cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))
        source=ROOT/'bindings/cabi_config/tests/fixtures/multidimensional_integration_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:raise unittest.SkipTest(compiler+' required')
            target=self.folder/(compiler+'-multidimensional.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                         self.path,'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_existing_native_advanced_and_cubature_programs(self):
        replacements={
            'test_integrate_advanced':(
                '    use scifort_integrate, only : dp, integrate_status_success, qmc_quad, quad_status_success, &\n'
                '        quad_vec, tanhsinh, tanhsinh_status_maxlevel',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_quadrature, only : integrate_status_success\n'
                '    use scifort_integrate_quadpack, only : quad_status_success\n'
                '    use scifort_integrate_quad_vec, only : quad_vec\n'
                '    use scifort_integrate_qmc_quad, only : qmc_quad\n'
                '    use scifort_integrate_tanhsinh, only : tanhsinh, tanhsinh_status_maxlevel'),
            'test_integrate_cubature':(
                '    use scifort_integrate, only : cubature, cubature_status_max_subdivisions, dp, &\n'
                '        integrate_status_success',
                '    use scifort_kinds, only : dp\n'
                '    use scifort_integrate_quadrature, only : integrate_status_success\n'
                '    use scifort_integrate_cubature, only : cubature, cubature_status_max_subdivisions')}
        for name,(old,new) in replacements.items():
            source=(ROOT/'test'/(name+'.f90')).read_text();self.assertEqual(source.count(old),1)
            copy=self.folder/(name+'.f90');copy.write_text(source.replace(old,new))
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,copy,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('passed',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_rng_program(self):
        import re
        source=(ROOT/'test/test_random.f90').read_text()
        needed=set(re.findall(r'\b([a-z][a-z0-9_]*_ppf)\(',source))
        imports=[]
        for line in (ROOT/'src/random_variates.f90').read_text().splitlines():
            if any(re.search(r'\b'+name+r'\b',line) for name in needed) and line.lstrip().startswith('use '):
                imports.append(line)
        self.assertTrue(needed)
        self.assertEqual(set(re.findall(r'\b([a-z][a-z0-9_]*_ppf)\b','\n'.join(imports))),needed)
        copy=self.folder/'test_random.f90'
        copy.write_text(source.replace('    use scifort_stats',
            '    use scifort_random_variates\n'+'\n'.join(imports),1))
        target=self.folder/'test_random.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,copy,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_qmc_program(self):
        import re
        objects=[]
        for name in ('src/stats/sensitivity_analysis.f90','test/qmc_reference.f90'):
            obj=self.folder/(Path(name).stem+'.o')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,'-c',ROOT/name,'-o',obj],
                         cwd=self.folder,staging=self.folder)
            objects.append(obj)
        source=(ROOT/'test/test_qmc.f90').read_text()
        source,count=re.subn(r'    use scifort_stats, only :.*?sobol_status_invalid_parameter',
            '    use scifort_qmc\n    use scifort_sensitivity_analysis',source,count=1,flags=re.S)
        self.assertEqual(count,1)
        copy=self.folder/'test_qmc.f90';copy.write_text(source)
        target=self.folder/'test_qmc.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,copy,*objects,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',fixture.run([target],cwd=self.folder,env=self.environment))
