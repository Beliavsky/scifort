# SPDX-License-Identifier: MIT
"""Generated quadrature: focused native/C/Python agreement and SciPy references."""
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import integrate
from build_library import PLAN, ROOT, run_compiler
from scifort import _generated
from scifort.integrate import Integration


def run(command, **kwargs):
    result = subprocess.run([str(v) for v in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise RuntimeError(result.stdout+result.stderr)
    return result.stdout


class QuadratureTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)
    build_label='quadrature'
    @classmethod
    def setUpClass(cls):
        cls.compiler=shutil.which(os.environ.get('FC','gfortran'))
        if not cls.compiler:raise unittest.SkipTest('gfortran required')
        checked=os.environ.get('SCIFORT_QUADRATURE_CHECKED','1')!='0'
        cls.folder=ROOT/'build'/(cls.build_label+('-checked' if checked else '-optimized'))
        cls.folder.mkdir(exist_ok=True)
        cls.flags=(['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3'])
        cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface','-frecursive']
        needed=set()
        def visit(source):
            if source in needed:return
            needed.add(source)
            for dep in PLAN['dependencies'][source]:visit(dep)
        for source in cls.roots:visit(source)
        sources=[s for s in PLAN['sources'] if s in needed]
        cls.objects=[]
        version=run([cls.compiler,'--version'])
        key=cls.compiler+version+repr(cls.flags)
        cache=cls.folder/'objects.json'
        previous=json.loads(cache.read_text()) if cache.exists() else {}
        fingerprints={};changed=False
        for source in sources:
            options=PLAN.get('source_flags',{}).get(source,[])
            digest=hashlib.sha256((key+repr(options)).encode()+(ROOT/source).read_bytes())
            for name,expected in PLAN.get('extra_input_sha256',{}).items():
                if Path(name).parent==Path(source).parent:
                    text=(ROOT/name).read_text(encoding='utf-8').encode('utf-8')
                    actual=hashlib.sha256(text).hexdigest()
                    if actual!=expected:raise RuntimeError('external include hash mismatch: '+name)
                    digest.update(actual.encode())
            for dep in PLAN['dependencies'][source]:digest.update(fingerprints[dep].encode())
            fingerprint=digest.hexdigest();fingerprints[source]=fingerprint
            obj=cls.folder/(hashlib.sha256(source.encode()).hexdigest()[:16]+'.o')
            modules=[name for name,provider in PLAN['modules'].items() if provider==source]
            if (previous.get(source)!=fingerprint or not obj.exists() or
                any(not (cls.folder/(name.lower()+'.mod')).exists() for name in modules)):
                run([cls.compiler,*cls.flags,*options,'-fPIC','-I',cls.folder,'-J',cls.folder,
                     '-c',ROOT/source,'-o',obj],cwd=cls.folder)
                changed=True
            cls.objects.append(obj)
        cls.path=cls.folder/('quadrature.dll' if os.name=='nt' else 'libquadrature.so')
        if changed or not cls.path.exists():
            run_compiler(cls.compiler,['-shared',*cls.objects,'-o',cls.path],
                         cwd=cls.folder,staging=cls.folder)
        cache.write_text(json.dumps(fingerprints,indent=2)+'\n')
        (cls.folder/'build.json').write_text(json.dumps(dict(compiler=version,flags=cls.flags,
            sources=sources),indent=2)+'\n')
        cls.environment=dict(os.environ,PATH=str(cls.folder)+os.pathsep+
                             str(Path(cls.compiler).parent)+os.pathsep+os.environ['PATH'])
        if os.name=='nt':
            handles=[os.add_dll_directory(str(p)) for p in (cls.folder,Path(cls.compiler).parent)]
            cls.addClassCleanup(lambda:[h.close() for h in handles])
        cls.library=C.CDLL(str(cls.path));cls.raw=_generated.Quadrature(cls.library)
        cls.api=Integration(cls.raw)

    def assert_result(self, actual, expected, field='value', rtol=2e-13, atol=3e-14):
        self.assertEqual(actual.status,0)
        np.testing.assert_allclose(actual.outputs[field],expected,rtol=rtol,atol=atol)

    def test_sampled_integrals_reference_and_layouts(self):
        for n in range(1,12):
            x=np.linspace(0,2,n)**1.3;y=np.exp(-x)
            for yy in (y,y.astype('>f8'),np.repeat(y,2)[::2]):
                for name in ('trapezoid','simpson'):
                    method=getattr(self.api,name);reference=getattr(integrate,name)
                    self.assert_result(method(yy,dx=.3),reference(y,dx=.3))
                    self.assert_result(method(yy,x,dx=99),reference(y,x=x))
                    self.assert_result(method(yy[::-1],x[::-1]),reference(y[::-1],x=x[::-1]))
        self.assert_result(self.api.trapezoid([]),0.)
        self.assertEqual(self.api.simpson([]).status,1)
        for name in ('trapezoid','simpson'):
            self.assertEqual(getattr(self.api,name)([1,2,3],[0,1]).status,1)
        self.assert_result(self.api.simpson([1,2,4,8],[0,1,1,2]),
                           integrate.simpson([1,2,4,8],x=[0,1,1,2]))

    def test_cumulative_initials_coordinates_and_empty(self):
        for name in ('cumulative_trapezoid','cumulative_simpson'):
            method=getattr(self.api,name);reference=getattr(integrate,name)
            for n in range(1,11):
                x=np.linspace(0,2,n)**1.4;y=np.cos(x)
                initials=(None,0.) if name.endswith('trapezoid') else (None,0.,2.5)
                for initial in initials:
                    self.assert_result(method(y,dx=.2,initial=initial),
                        reference(y,dx=.2,initial=initial),field='values')
                    self.assert_result(method(y,x,initial=initial),
                        reference(y,x=x,initial=initial),field='values')
            self.assertEqual(method([]).status,1)
            self.assertEqual(method([1,2],[0]).status,1)
        self.assertEqual(self.api.cumulative_trapezoid([1,2],initial=1).status,2)
        self.assertEqual(self.api.cumulative_simpson([1,2,3],[0,1,1]).status,2)
        self.assert_result(self.api.cumulative_simpson([1,2,3],dx=0,initial=3),[3,3,3],field='values')
        self.assert_result(self.api.cumulative_trapezoid([3,2,1],[3,2,0]),
                           integrate.cumulative_trapezoid([3,2,1],x=[3,2,0]),field='values')
        self.assertEqual(self.raw.cumulative_simpson([1,2],[],m=9).status,1)
        self.assertEqual(self.raw.cumulative_simpson([1,2],[],has_initial=3,m=1).status,2)

    def test_romb_and_nonfinite_values(self):
        for k in range(0,7):
            x=np.linspace(0,1,2**k+1);y=np.exp(x)
            self.assert_result(self.api.romb(y,dx=x[1]-x[0]),integrate.romb(y,dx=x[1]-x[0]))
        for n in (0,1,4,6):self.assertEqual(self.api.romb(np.ones(n)).status,1)
        for name in ('trapezoid','simpson','romb'):
            for value in (np.nan,np.inf,-np.inf):
                result=getattr(self.api,name)([1,value,2])
                self.assertEqual(result.status,0)
                self.assertFalse(np.isfinite(result.outputs['value']))

    def test_newton_cotes_orders_and_arbitrary_nodes(self):
        for n in range(1,15):
            wanted,error=integrate.newton_cotes(n)
            result=self.api.newton_cotes(n)
            self.assert_result(result,wanted,field='weights')
            self.assertAlmostEqual(result.outputs['error_coeff'],error,places=13)
            self.assert_result(self.api.newton_cotes(np.arange(n+1.)),wanted,field='weights')
        for nodes in ([0,.4,1.5,3],[0,.2,1.1,2.7,4]):
            wanted,error=integrate.newton_cotes(np.asarray(nodes))
            result=self.api.newton_cotes(nodes)
            self.assert_result(result,wanted,field='weights',rtol=2e-12)
            np.testing.assert_allclose(result.outputs['error_coeff'],error,rtol=3e-12,atol=1e-14)
            # Native equal=True selects the equal-spacing table, despite interior positions.
            self.assert_result(self.api.newton_cotes(nodes,equal=True),
                               integrate.newton_cotes(len(nodes)-1)[0],field='weights')
        for nodes in ([],[0],[1,2],[0,.5,3]):
            self.assertEqual(self.api.newton_cotes(nodes).status,2)
        singular=self.api.newton_cotes([0.,0.,2.])
        self.assertEqual(singular.status,3)
        self.assertTrue(np.isnan(singular.outputs['weights']).all())
        self.assertTrue(np.isnan(singular.outputs['error_coeff']))
        self.assertEqual(self.api.newton_cotes(0).status,2)
        self.assertEqual(self.raw.newton_cotes_nodes([0,1],equal=2).status,2)
        for bad in (True,2.5):
            with self.assertRaises(TypeError):self.api.newton_cotes(bad)
        with self.assertRaises(ValueError):self.api.newton_cotes(2**31-1)

    def test_fixed_quadrature_callback_semantics(self):
        for n in (1,2,5,12):
            self.assert_result(self.api.fixed_quad(lambda x:x**(2*n-2),0,1,n=n),1/(2*n-1))
        for a,b in ((-2,3),(3,-2),(1,1)):
            self.assert_result(self.api.fixed_quad(np.exp,a,b,n=20),np.exp(b)-np.exp(a))
        calls=[]
        for a,b,n in ((0,1,0),(np.inf,1,5),(0,np.nan,5)):
            result=self.api.fixed_quad(lambda x:calls.append(x) or x,a,b,n=n)
            self.assertEqual(result.status,2)
        self.assertEqual(calls,[])
        self.assertTrue(np.isnan(self.api.fixed_quad(lambda x:np.nan,0,1).outputs['value']))
        error=KeyboardInterrupt('quantile callback failure')
        def fail(x):raise error
        with self.assertRaises(KeyboardInterrupt) as caught:self.api.fixed_quad(fail,0,1)
        self.assertIs(caught.exception,error)
        for result in ([1],1j,'bad'):
            with self.assertRaises(TypeError):self.api.fixed_quad(lambda x:result,0,1)
        self.assert_result(self.api.fixed_quad(lambda x:x*x,0,1),1/3)
        def nested(x):return self.api.fixed_quad(lambda y:x*y,0,1).outputs['value']
        self.assert_result(self.api.fixed_quad(nested,0,1),.25)
        with ThreadPoolExecutor(max_workers=4) as pool:
            values=list(pool.map(lambda a:self.api.fixed_quad(lambda x:a*x*x,0,1).outputs['value'],range(8)))
        np.testing.assert_allclose(values,np.arange(8)/3,rtol=2e-14,atol=2e-14)

    def test_concurrent_legendre_dependency_and_original_root_program(self):
        # Exercise the eigensolver long enough for checked concurrent calls to overlap.
        def work(index):
            result=self.api.fixed_quad(lambda x:x*x,0,1,n=20+index%3)
            self.assert_result(result,1/3,rtol=3e-13,atol=3e-14)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work,range(24)))
        source=(ROOT/'test/test_special_orthogonal_roots.f90').read_text()
        old='    use scifort_special, only : dp, orthogonal_roots_status_invalid_argument, &'
        new=('    use scifort_kinds, only : dp\n'
             '    use scifort_orthogonal_roots, only : orthogonal_roots_status_invalid_argument, &')
        self.assertEqual(source.count(old),1)
        copied=self.folder/'test_special_orthogonal_roots.f90'
        copied.write_text(source.replace(old,new))
        target=self.folder/'test_special_orthogonal_roots.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,copied,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        output=run([target],cwd=self.folder,env=self.environment)
        self.assertTrue('PASS' in output or 'passed' in output)

    def test_output_buffers_and_input_validation(self):
        y=np.arange(5.)**2
        out=np.full(5,-99.)
        result=self.api.cumulative_simpson(y,initial=0,out={'values':out})
        self.assertTrue(np.shares_memory(result.outputs['values'],out))
        np.testing.assert_allclose(out,integrate.cumulative_simpson(y,initial=0))
        with self.assertRaises(ValueError):
            self.api.cumulative_simpson(y,initial=0,out={'values':y})
        for method in (self.api.trapezoid,self.api.cumulative_simpson):
            with self.assertRaises(ValueError):method(np.ones((2,3)))
        with self.assertRaises(TypeError):self.api.fixed_quad(3,0,1)

    def test_native_program_and_c_cpp_clients(self):
        program=ROOT/'test/test_quadrature_c_api.f90'
        target=self.folder/'test_quadrature_c_api.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,program,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('PASS',run([target],cwd=self.folder,env=self.environment))
        source=ROOT/'bindings/cabi_config/tests/fixtures/quadrature_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:raise unittest.SkipTest(compiler+' required')
            target=self.folder/(compiler+'-quadrature.exe')
            run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                 self.path,'-o',target],cwd=self.folder)
            run([target],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
