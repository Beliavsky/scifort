# SPDX-License-Identifier: MIT
"""Polynomial coefficients and quadrature transport contracts."""
import ctypes as C
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import types
import unittest

import numpy as np
from scipy import special

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'bindings/python'))
from build_library import build
from scifort import _generated


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class OrthogonalConstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_ORTHOGONAL_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('orthogonal-checked' if checked else 'orthogonal-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/orthogonal_polynomials.f90',
                     'src/special/orthogonal_constructors.f90','src/special/orthogonal_roots.f90']
            groups=['polynomial_coefficients','polynomial_quadrature']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'orthogonal.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_ORTHOGONAL_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'orthogonal-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_ORTHOGONAL_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_orthogonal_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Polynomial_coefficients','Polynomial_quadrature']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.coefficients=module.Polynomial_coefficients(cls.library)
        cls.quadrature=module.Polynomial_quadrature(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    families = ('legendre', 'jacobi', 'gegenbauer', 'laguerre', 'genlaguerre',
                'hermite', 'hermitenorm', 'chebyt', 'chebyu', 'chebyc', 'chebys',
                'sh_legendre', 'sh_jacobi', 'sh_chebyt', 'sh_chebyu')
    parameters = {'jacobi': (.2, .4), 'gegenbauer': (.7,),
                  'genlaguerre': (.7,), 'sh_jacobi': (1.5, .8)}

    def test_all_coefficient_families_and_monic_normalizations(self):
        for family in self.families:
            for n in (0, 1, 4, 8):
                for monic in (0, 1):
                    with self.subTest(family=family, n=n, monic=monic):
                        args=(n, *self.parameters.get(family, ()))
                        result=getattr(self.coefficients, family)(*args, monic=monic)
                        self.assertEqual(result.status, 0)
                        actual=result.outputs['coefficients']
                        expected=getattr(special, family)(*args, monic=bool(monic)).coeffs
                        self.assertEqual(actual.shape, (n+1,))
                        np.testing.assert_allclose(actual, expected, rtol=3e-12,
                                                   atol=3e-12*max(1., np.max(abs(expected))))
                        if monic: self.assertEqual(actual[0], 1.)
        for n in (1, 2, 5, 8):
            zero=self.coefficients.gegenbauer(n, 0.).outputs['coefficients']
            np.testing.assert_array_equal(zero, np.zeros(n+1))
            limiting=self.coefficients.gegenbauer(n, 0., monic=1).outputs['coefficients']
            expected=special.chebyt(n, monic=True).coeffs
            np.testing.assert_allclose(limiting, expected, rtol=3e-14, atol=3e-14)

    def test_quadrature_all_families_and_single_node(self):
        for family in self.families:
            name='roots_'+family
            for n in (1, 5, 12):
                with self.subTest(family=family, n=n):
                    args=(n, *self.parameters.get(family, ()))
                    result=getattr(self.quadrature, name)(*args)
                    self.assertEqual(result.status, 0)
                    x, w, mu=(result.outputs[k] for k in ('nodes', 'weights', 'mu'))
                    rx, rw, rmu=getattr(special, name)(*args, mu=True)
                    np.testing.assert_allclose(x, rx, rtol=2e-11, atol=2e-12)
                    np.testing.assert_allclose(w, rw, rtol=2e-10, atol=3e-12*abs(rmu))
                    np.testing.assert_allclose(mu, rmu, rtol=4e-13, atol=4e-14)
                    np.testing.assert_allclose(w.sum(), mu, rtol=4e-14, atol=4e-14)
                    self.assertTrue(np.all(np.diff(x)>0))
                    self.assertTrue(np.all(w>0))

    def test_polynomial_exactness_and_root_residuals(self):
        import math
        for family in self.families:
            args=(5, *self.parameters.get(family, ()))
            coefficients=getattr(self.coefficients, family)(*args).outputs['coefficients']
            roots=getattr(self.quadrature, 'roots_'+family)(*args).outputs['nodes']
            scale=np.polyval(abs(coefficients), abs(roots))
            self.assertTrue(np.all(abs(np.polyval(coefficients, roots)) <= 3e-12*np.maximum(scale,1)))
        for name, params, moment in (
            ('legendre', (), lambda k: 0. if k%2 else 2./(k+1)),
            ('laguerre', (), lambda k: float(math.factorial(k))),
            ('hermite', (), lambda k: 0. if k%2 else special.gamma((k+1)/2)),
            ('sh_jacobi', (1.5,.8), lambda k: special.beta(k+.8,1.7))):
            result=getattr(self.quadrature,'roots_'+name)(5,*params)
            x,w=(result.outputs[k] for k in ('nodes','weights'))
            for k in range(10):
                expected=moment(k)
                np.testing.assert_allclose(np.dot(w,x**k),expected,
                                           rtol=2e-11,atol=2e-11*max(1.,abs(expected)),
                                           err_msg=f'{name} moment {k}')

    def test_parameter_boundaries_and_invalid_requests(self):
        for family, params in (('jacobi',(-1.,.4)),('jacobi',(.2,np.nan)),
                               ('gegenbauer',(-.5,)),('gegenbauer',(np.inf,)),
                               ('genlaguerre',(-1.,)),('genlaguerre',(np.nan,)),
                               ('sh_jacobi',(1.,0.)),('sh_jacobi',(-2.,1.))):
            for group, name, outputs in ((self.coefficients,family,('coefficients',)),
                                         (self.quadrature,'roots_'+family,('nodes','weights'))):
                out={key:np.full(4 if key!='coefficients' else 5,91.) for key in outputs}
                result=getattr(group,name)(4,*params,out=out)
                self.assertEqual(result.status,1)
                for key in outputs:np.testing.assert_array_equal(out[key],91.)
        for family, params in (('jacobi',(-.99,-.99)),('gegenbauer',(-.49,)),
                               ('genlaguerre',(-.99,)),('sh_jacobi',(-.3,.2))):
            args=(4,*params)
            got=getattr(self.quadrature,'roots_'+family)(*args)
            self.assertEqual(got.status,0)
            rx,rw=getattr(special,'roots_'+family)(*args)
            np.testing.assert_allclose(got.outputs['nodes'],rx,rtol=2e-11,atol=2e-12)
            np.testing.assert_allclose(got.outputs['weights'],rw,rtol=2e-10,atol=2e-11)
        for group,name,bad in ((self.coefficients,'legendre',-1),
                               (self.quadrature,'roots_legendre',0),
                               (self.coefficients,'legendre',2**31-1),
                               (self.quadrature,'roots_chebyt',2**31-1)):
            with self.assertRaises(ValueError):getattr(group,name)(bad)
        with self.assertRaises(ValueError):self.coefficients.legendre(2,monic=2)
        with self.assertRaises(TypeError):self.coefficients.legendre(True)

    def test_caller_owned_outputs_and_validation(self):
        out={'coefficients':np.empty(5)}
        result=self.coefficients.legendre(4,out=out)
        self.assertIs(result.outputs['coefficients'],out['coefficients'])
        qout={'nodes':np.empty(4),'weights':np.empty(4)}
        result=self.quadrature.roots_legendre(4,out=qout)
        for key in qout:self.assertIs(result.outputs[key],qout[key])
        self.assertEqual(result.outputs['mu'],2.)
        with self.assertRaises(ValueError):
            self.quadrature.roots_legendre(4,out={'mu':np.empty(())})
        for bad in (np.empty(3),np.empty(5,dtype=np.float32)):
            with self.assertRaises((ValueError,TypeError)):
                self.coefficients.legendre(4,out={'coefficients':bad})
        out['coefficients'].setflags(write=False)
        with self.assertRaises(ValueError):self.coefficients.legendre(4,out=out)
        shared=np.empty(4)
        with self.assertRaises(ValueError):
            self.quadrature.roots_legendre(4,out={'nodes':shared,'weights':shared})

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-orthogonal.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_orthogonal_construction_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-orthogonal.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/orthogonal_construction_c_client.c',
                 self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_orthogonal_constructors','test_special_orthogonal_roots',
                     'test_special_orthogonal_aliases'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            start=next(i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line))
            finish=start
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+('use scifort_kinds, only: dp\n'
                   'use scifort_orthogonal_constructors\nuse scifort_orthogonal_roots\n'
                   'use scifort_orthogonal_polynomials\n')+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
