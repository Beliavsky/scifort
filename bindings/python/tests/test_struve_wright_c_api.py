# SPDX-License-Identifier: MIT
"""Struve, Wright Bessel and Lambda interfaces."""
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
from scifort.lambda_sequences import LambdaSequences


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class StruveWrightTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_STRUVE_WRIGHT_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('struve-wright-checked' if checked else 'struve-wright-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'bessel_jy','bessel_order','hypergeometric','bessel_misc','struve',
                'gamma_combinatorics','wright_bessel','faddeeva','erf_zeros')]
            groups=['struve_values','wright_bessel_values','bessel_misc_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'struve-wright.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_STRUVE_WRIGHT_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'struve-wright-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_STRUVE_WRIGHT_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_struve_wright_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Struve_values','Wright_bessel_values','Bessel_misc_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.struve=module.Struve_values(cls.library)
        cls.wright=module.Wright_bessel_values(cls.library)
        cls.misc=module.Bessel_misc_values(cls.library)
        cls.sequence=LambdaSequences(cls.misc)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_struve_scalar_paired_values_and_half_integer_identities(self):
        v=np.array([0.,1.,2.3,-.5,-1.5]);x=np.array([1.,2.,5.,3.,3.])
        for name in ('struve','modstruve'):
            bulk=getattr(self.struve,name+'_array')(v,x)
            self.assertEqual(bulk.status,0)
            np.testing.assert_allclose(bulk.outputs['value'],getattr(special,name)(v,x),rtol=4e-12,atol=3e-13)
            for i in range(len(v)):
                scalar=getattr(self.struve,name)(v[i],x[i])
                np.testing.assert_equal(scalar.outputs['value'],bulk.outputs['value'][i])
            self.assertEqual(getattr(self.struve,name)(-1.5,0.).outputs['value'],0.)
            for order in (0,1,2):
                positive=getattr(self.struve,name)(order,2.).outputs['value']
                negative=getattr(self.struve,name)(order,-2.).outputs['value']
                np.testing.assert_equal(negative,(-1)**(order+1)*positive)
            self.assertTrue(np.isnan(getattr(self.struve,name)(.5,-1.).outputs['value']))
        for k in range(4):
            np.testing.assert_allclose(self.struve.struve(-k-.5,3.).outputs['value'],
                                       (-1)**k*special.jv(k+.5,3.),rtol=3e-12,atol=3e-13)
            np.testing.assert_allclose(self.struve.modstruve(-k-.5,3.).outputs['value'],
                                       special.iv(k+.5,3.),rtol=3e-12,atol=3e-13)

    def test_struve_integrals_references_symmetry_and_derivatives(self):
        x=np.array([0.,.1,1.,5.]);points=np.array([.3,1.5,4.]);h=1e-5
        derivative_refs={'itstruve0':special.struve(0,points),
                         'it2struve0':-special.struve(0,points)/points,
                         'itmodstruve0':special.modstruve(0,points)}
        for name in ('itstruve0','it2struve0','itmodstruve0'):
            bulk=getattr(self.struve,name+'_array')(x)
            self.assertEqual(bulk.status,0)
            np.testing.assert_allclose(bulk.outputs['value'],getattr(special,name)(x),rtol=3e-11,atol=3e-13)
            for i in range(len(x)):
                np.testing.assert_equal(getattr(self.struve,name)(x[i]).outputs['value'],bulk.outputs['value'][i])
            negative=getattr(self.struve,name+'_array')(-x).outputs['value']
            expected=np.pi-bulk.outputs['value'] if name=='it2struve0' else bulk.outputs['value']
            np.testing.assert_allclose(negative,expected,rtol=3e-14,atol=3e-14)
            plus=getattr(self.struve,name+'_array')(points+h).outputs['value']
            minus=getattr(self.struve,name+'_array')(points-h).outputs['value']
            np.testing.assert_allclose((plus-minus)/(2*h),derivative_refs[name],rtol=3e-7,atol=3e-9)
        np.testing.assert_allclose(self.struve.itstruve0(40.).outputs['value'],
                                   3.1484176274471857903,rtol=3e-12)

    def test_wright_scalar_bulk_logarithms_and_bessel_identity(self):
        a=np.array([0.,1.,1.5,.5,2.]);b=np.array([1.,1.,1.1,.25,3.]);x=np.array([1.,1.,2.5,10.,4.])
        for name in ('wright_bessel','log_wright_bessel'):
            result=getattr(self.wright,name+'_array')(a,b,x)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(a,b,x),rtol=3e-12,atol=3e-13)
            for i in range(len(x)):
                np.testing.assert_equal(getattr(self.wright,name)(a[i],b[i],x[i]).outputs['value'],result.outputs['value'][i])
        logvalues=self.wright.log_wright_bessel_array(a,b,x).outputs['value']
        np.testing.assert_allclose(np.exp(logvalues),self.wright.wright_bessel_array(a,b,x).outputs['value'],rtol=3e-14)
        self.assertEqual(self.wright.wright_bessel(0.,0.,1.).outputs['value'],0.)
        self.assertTrue(np.isneginf(self.wright.log_wright_bessel(0.,0.,1.).outputs['value']))
        for arg in (1.,10.,100.):
            np.testing.assert_allclose(self.wright.wright_bessel(1.,1.,arg).outputs['value'],
                                       special.iv(0,2*np.sqrt(arg)),rtol=2e-13)
        np.testing.assert_allclose(self.wright.log_wright_bessel(1.,1.,1e6).outputs['value'],
                                   1995.2806727526574305,rtol=2e-15)
        self.assertTrue(np.isposinf(self.wright.wright_bessel(1.,1.,1e6).outputs['value']))

    def test_bessel_polynomial_integrals_and_convergence_boundary(self):
        a=np.array([0.,1.,1.,10.]);lmb=np.array([1.,1.,-1.,1.]);nu=np.array([0.,1.,1.,2.])
        result=self.misc.besselpoly_array(a,lmb,nu)
        self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'][:3],special.besselpoly(a[:3],lmb[:3],nu[:3]),
                                   rtol=3e-12,atol=3e-13)
        # Installed SciPy loses about 1.15e-8 relatively at this oscillatory point.
        np.testing.assert_allclose(result.outputs['value'][3],.0008232204695045819474,rtol=3e-12)
        for i in range(len(a)):
            np.testing.assert_equal(self.misc.besselpoly(a[i],lmb[i],nu[i]).outputs['value'],result.outputs['value'][i])
        self.assertEqual(self.misc.besselpoly(0.,1.,0.).outputs['value'],.5)
        self.assertEqual(self.misc.besselpoly(0.,1.,1.).outputs['value'],0.)
        self.assertTrue(np.isposinf(self.misc.besselpoly(1.,-2.,1.).outputs['value']))
        self.assertTrue(np.isnan(self.misc.besselpoly(-1.,1.,1.).outputs['value']))
        # High-precision references already present in the native regression.
        for args,expected in (((1.,-1.49,.5),112.49889285651380965),
                              ((10.,-1.69,.7),538.0312632785710086)):
            np.testing.assert_allclose(self.misc.besselpoly(*args).outputs['value'],expected,rtol=2e-12)

    def test_lambda_fractional_orders_sizing_and_caller_outputs(self):
        for v in (0.,.3,1.,2.3,5.):
            for x in (0.,2.,-3.):
                result=self.sequence.lmbda(v,x)
                self.assertEqual(result.status,0)
                count=int(v)+1;orders=v-int(v)+np.arange(count)
                self.assertEqual(result.outputs['values'].shape,(count,))
                if x>0:
                    ref=special.lmbda(v,x)
                    for key,value in zip(('values','derivatives'),ref):
                        np.testing.assert_allclose(result.outputs[key],value,rtol=3e-12,atol=3e-13)
                elif x<0:
                    # Lambda is even and its coordinate derivative is odd.
                    positive=self.sequence.lmbda(v,-x)
                    np.testing.assert_allclose(result.outputs['derivatives'],
                                               -positive.outputs['derivatives'],rtol=3e-13,atol=3e-13)
                    h=1e-5
                    plus=self.sequence.lmbda(v,x+h).outputs['values']
                    minus=self.sequence.lmbda(v,x-h).outputs['values']
                    np.testing.assert_allclose(result.outputs['derivatives'],(plus-minus)/(2*h),
                                               rtol=3e-8,atol=3e-9)
                np.testing.assert_allclose(result.outputs['values'],special.hyp0f1(orders+1,-.25*x*x),rtol=3e-13,atol=3e-13)
                if x==0:
                    np.testing.assert_array_equal(result.outputs['values'],1.)
                    np.testing.assert_array_equal(result.outputs['derivatives'],0.)
        out={key:np.full(3,91.) for key in ('values','derivatives')}
        result=self.sequence.lmbda(2.3,2.,out=out)
        for key in out:self.assertIs(result.outputs[key],out[key])
        for key in out:out[key][:]=91.
        bad=self.misc.lmbda(2.3,2.,count=3,out=out)
        self.assertEqual(bad.status,0)
        for key in out:out[key][:]=91.
        wrong={key:np.full(2,91.) for key in out}
        bad=self.misc.lmbda(2.3,2.,count=2,out=wrong)
        self.assertEqual(bad.status,3)
        for value in wrong.values():np.testing.assert_array_equal(value,91.)
        bad=self.misc.lmbda(-1.,2.,count=3,out=out)
        self.assertEqual(bad.status,1)
        for value in out.values():np.testing.assert_array_equal(value,91.)
        for v in (-1.,np.nan,np.inf,100001.):
            with self.assertRaises(ValueError):self.sequence.lmbda(v,1.)
        for v in (True,np.bool_(True),1+0j,'1'):
            with self.assertRaises(TypeError):self.sequence.lmbda(v,1.)

    def test_empty_nonfinite_ranges_and_buffer_contracts(self):
        for group,name,args in ((self.struve,'struve',([],[])),
                                 (self.struve,'itstruve0',([],)),
                                 (self.wright,'wright_bessel',([],[],[])),
                                 (self.misc,'besselpoly',([],[],[]))):
            result=getattr(group,name+'_array')(*args)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,(0,))
        for x in (np.nan,np.inf,-np.inf):
            for name in ('struve','modstruve'):
                self.assertTrue(np.isnan(getattr(self.struve,name)(0.,x).outputs['value']))
            for name in ('itstruve0','it2struve0','itmodstruve0'):
                self.assertTrue(np.isnan(getattr(self.struve,name)(x).outputs['value']))
        for args in ((-1.,1.,1.),(1.,-1.,1.),(1.,1.,-1.),(np.inf,1.,1.),(1.,np.nan,1.)):
            self.assertTrue(np.isnan(self.wright.wright_bessel(*args).outputs['value']))
        self.assertTrue(np.isposinf(self.wright.wright_bessel(1.,1.,np.inf).outputs['value']))
        for group,name,args in ((self.struve,'struve',(-1e20,1.)),
                                 (self.struve,'itstruve0',(1e20,)),
                                 (self.misc,'besselpoly',(1e20,1.,0.)),
                                 (self.misc,'besselpoly',(1.,1.,-1e20))):
            result=getattr(group,name)(*args)
            self.assertEqual(result.status,1);self.assertTrue(np.isnan(result.outputs['value']))
        out=np.full(2,91.)
        result=self.struve.struve_array([0.,-1e20],[1.,1.],out={'value':out})
        self.assertEqual(result.status,1);self.assertTrue(np.all(np.isnan(out)))
        x=np.array([1.,2.])
        with self.assertRaises(ValueError):self.struve.itstruve0_array(x,out={'value':x})
        with self.assertRaises(ValueError):self.struve.struve_array([1.],[1.,2.])
        with self.assertRaises(TypeError):self.struve.itstruve0_array(x,out={'value':np.empty(2,dtype=np.float32)})
        with self.assertRaises(ValueError):self.sequence.lmbda(2.3,1.,out={'values':np.empty(2)})
        z=np.empty(3)
        with self.assertRaises(ValueError):self.sequence.lmbda(2.3,1.,out={'values':z,'derivatives':z})

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-struve-wright.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_struve_wright_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-struve-wright.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/struve_wright_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_struve','test_special_wright_bessel','test_special_bessel_misc_erf_zeros'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            start=next(i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line))
            finish=start
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+('use scifort_kinds, only: dp\n'
                   'use scifort_struve\nuse scifort_wright_bessel\nuse scifort_bessel_misc\n'
                   'use scifort_erf_zeros\nuse scifort_faddeeva, only: erf=>erf_complex\n')+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
