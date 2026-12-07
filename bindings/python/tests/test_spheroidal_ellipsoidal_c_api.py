# SPDX-License-Identifier: MIT
"""Spheroidal and ellipsoidal values, degree ranges and sign controls."""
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
from scifort.spheroidal_sequences import SpheroidalSequences


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class SpheroidalEllipsoidalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_SPHEROIDAL_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('spheroidal-checked' if checked else 'spheroidal-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/spherical_bessel.f90','src/special/spheroidal.f90',
                     'src/special/ellipsoidal_harmonics.f90']
            groups=['spheroidal_values','ellipsoidal_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'spheroidal.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_SPHEROIDAL_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'spheroidal-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_SPHEROIDAL_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_spheroidal_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Spheroidal_values','Ellipsoidal_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.spheroidal=module.Spheroidal_values(cls.library)
        cls.ellipsoidal=module.Ellipsoidal_values(cls.library)
        cls.sequence=SpheroidalSequences(cls.spheroidal)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_characteristic_scalar_bulk_and_zero_parameter(self):
        m=np.array([0,1,2],dtype=np.intc);n=np.array([0,2,4],dtype=np.intc);c=np.array([1.,2.,3.])
        for prefix in ('pro','obl'):
            method=getattr(self.spheroidal,prefix+'_cv_array')
            result=method(m,n,c)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,prefix+'_cv')(m,n,c),rtol=3e-12,atol=3e-12)
            for i in range(3):np.testing.assert_equal(getattr(self.spheroidal,prefix+'_cv')(m[i],n[i],c[i]).outputs['value'],result.outputs['value'][i])
            np.testing.assert_array_equal(method(m,n,np.zeros(3)).outputs['value'],n*(n+1))
            np.testing.assert_array_equal(method(m,n,-c).outputs['value'],result.outputs['value'])

    def test_angular_and_precomputed_characteristic_interfaces(self):
        m=np.array([0,1,2],dtype=np.intc);n=np.array([1,2,4],dtype=np.intc)
        c=np.array([1.,2.,3.]);x=np.array([-.3,.2,.5])
        for prefix in ('pro','obl'):
            cv=getattr(self.spheroidal,prefix+'_cv_array')(m,n,c).outputs['value']
            ordinary=getattr(self.spheroidal,prefix+'_ang1_array')(m,n,c,x)
            precomputed=getattr(self.spheroidal,prefix+'_ang1_cv_array')(m,n,c,cv,x)
            self.assertEqual(ordinary.status,0);self.assertEqual(precomputed.status,0)
            for variant,args in (('ang1',[m,n,c,x]),('ang1_cv',[m,n,c,cv,x])):
                ref=getattr(special,prefix+'_'+variant)(*args)
                for output,expected in zip(('value','derivative'),ref):
                    np.testing.assert_allclose(precomputed.outputs[output],expected,rtol=3e-10,atol=3e-11)
                for i in range(3):
                    got=getattr(self.spheroidal,prefix+'_'+variant)(*[a[i] for a in args])
                    for output in ('value','derivative'):np.testing.assert_array_equal(got.outputs[output],ordinary.outputs[output][i])
            for output in ('value','derivative'):np.testing.assert_array_equal(precomputed.outputs[output],ordinary.outputs[output])
            h=1e-5
            plus=getattr(self.spheroidal,prefix+'_ang1_array')(m,n,c,x+h).outputs['value']
            minus=getattr(self.spheroidal,prefix+'_ang1_array')(m,n,c,x-h).outputs['value']
            np.testing.assert_allclose(ordinary.outputs['derivative'],(plus-minus)/(2*h),rtol=3e-8,atol=3e-8)
            zero=getattr(self.spheroidal,prefix+'_ang1')(1,1,0.,.3)
            np.testing.assert_allclose(zero.outputs['value'],np.sqrt(1-.3**2),rtol=3e-14)
            np.testing.assert_allclose(zero.outputs['derivative'],-.3/np.sqrt(1-.3**2),rtol=3e-14)
            bad=getattr(self.spheroidal,prefix+'_ang1_cv')(1,2,2.,np.nan,.3)
            self.assertTrue(np.isnan(bad.outputs['value']))

    def test_radial_and_precomputed_interfaces_and_wronskians(self):
        m=np.array([0,1,2],dtype=np.intc);n=np.array([0,2,4],dtype=np.intc)
        c=np.array([2.,2.,3.]);x=np.array([1.5,2.,2.])
        for prefix in ('pro','obl'):
            cv=getattr(self.spheroidal,prefix+'_cv_array')(m,n,c).outputs['value']
            results=[]
            for kind in (1,2):
                method=prefix+'_rad'+str(kind)
                ordinary=getattr(self.spheroidal,method+'_array')(m,n,c,x)
                precomputed=getattr(self.spheroidal,method+'_cv_array')(m,n,c,cv,x)
                self.assertEqual(ordinary.status,0);self.assertEqual(precomputed.status,0)
                results.append(ordinary.outputs)
                for variant,args in ((method,[m,n,c,x]),(method+'_cv',[m,n,c,cv,x])):
                    ref=getattr(special,variant)(*args)
                    for output,expected in zip(('value','derivative'),ref):
                        np.testing.assert_allclose(ordinary.outputs[output],expected,rtol=3e-8,atol=3e-10,err_msg=variant)
                        np.testing.assert_array_equal(precomputed.outputs[output],ordinary.outputs[output])
                    for i in range(3):
                        got=getattr(self.spheroidal,variant)(*[a[i] for a in args])
                        for output in ('value','derivative'):np.testing.assert_array_equal(got.outputs[output],ordinary.outputs[output][i])
            sign=-1 if prefix=='pro' else 1
            wronskian=c*(x*x+sign)*(results[0]['value']*results[1]['derivative']-results[0]['derivative']*results[1]['value'])
            np.testing.assert_allclose(wronskian,1.,rtol=3e-9,atol=3e-9)
            # The native Wronskian remains the reference near the radial singular boundary.
            near=(4,4,2.,1.05) if prefix=='pro' else (1,2,2.,.5)
            r1=getattr(self.spheroidal,prefix+'_rad1')(*near).outputs
            r2=getattr(self.spheroidal,prefix+'_rad2')(*near).outputs
            np.testing.assert_allclose(near[2]*(near[3]**2+sign)*(r1['value']*r2['derivative']-r1['derivative']*r2['value']),1.,atol=3e-9)

    def test_characteristic_sequences_sizing_empty_ranges_and_buffers(self):
        for prefix in ('pro','obl'):
            method=getattr(self.sequence,prefix+'_cv_seq')
            for m,n,c in ((0,0,0.),(0,4,2.),(2,5,3.),(2,1,2.),(0,-1,2.)):
                result=method(m,n,c)
                self.assertEqual(result.status,0)
                expected=np.array([getattr(self.spheroidal,prefix+'_cv')(m,k,c).outputs['value'] for k in range(m,n+1)])
                np.testing.assert_array_equal(result.outputs['values'],expected)
                out=np.empty(max(0,n-m+1))
                reused=method(m,n,c,out={'values':out})
                self.assertEqual(reused.status,0);self.assertIs(reused.outputs['values'],out)
                np.testing.assert_array_equal(out,expected)
            raw=getattr(self.spheroidal,prefix+'_cv_seq')
            out=np.full(3,99.)
            self.assertEqual(raw(0,1,2.,count=3,out={'values':out}).status,3)
            np.testing.assert_array_equal(out,99)
            self.assertEqual(raw(-1,2,2.).status,1)
            self.assertEqual(raw(0,2,np.inf,count=3,out={'values':out}).status,1)
            np.testing.assert_array_equal(out,99)
            for m,n in ((-1,2),(32767,32767),(0,32767),(0,-32767),(10**1000,0)):
                with self.assertRaises(ValueError):method(m,n,1.)
            for m,n in ((True,1),(0,False),(1.5,2)):
                with self.assertRaises(TypeError):method(m,n,1.)

    def test_ellipsoidal_all_methods_classes_and_signs(self):
        h2=np.array([5.,5.,1.]);k2=np.array([8.,8.,4.]);n=np.array([0,2,3],dtype=np.intc)
        p=np.array([1,3,2],dtype=np.intc);s=np.array([3.2,3.5,4.])
        for name in ('ellip_harm','ellip_harm_2','ellip_normal'):
            args=[h2,k2,n,p]+([] if name=='ellip_normal' else [s])
            result=getattr(self.ellipsoidal,name+'_array')(*args)
            self.assertEqual(result.status,0)
            ref=getattr(special,name)(*args)
            np.testing.assert_allclose(result.outputs['value'],ref,rtol=3e-10,atol=3e-11,err_msg=name)
            for i in range(3):
                scalar=getattr(self.ellipsoidal,name)(*[a[i] for a in args])
                np.testing.assert_equal(scalar.outputs['value'],result.outputs['value'][i])
        for signm in (-1,1):
            for signn in (-1,1):
                p=np.arange(1,8,dtype=np.intc);count=len(p)
                args=[np.full(count,5.),np.full(count,8.),np.full(count,3,dtype=np.intc),p,np.full(count,3.2)]
                result=self.ellipsoidal.ellip_harm_array(*args,signm=signm,signn=signn)
                ref=special.ellip_harm(*args,signm=signm,signn=signn)
                np.testing.assert_allclose(result.outputs['value'],ref,rtol=3e-12,atol=3e-12)
                for i in range(count):
                    scalar=self.ellipsoidal.ellip_harm(*[a[i] for a in args],signm=signm,signn=signn)
                    np.testing.assert_equal(scalar.outputs['value'],result.outputs['value'][i])
        np.testing.assert_allclose(self.ellipsoidal.ellip_normal(5.,8.,0,1).outputs['value'],4*np.pi,rtol=4e-14)
        np.testing.assert_equal(self.ellipsoidal.ellip_harm(5.,8.,0,1,np.inf).outputs['value'],1.)

    def test_domains_empty_calls_and_buffer_contracts(self):
        for prefix in ('pro','obl'):
            for bad in (np.nan,np.inf,-np.inf):self.assertTrue(np.isnan(getattr(self.spheroidal,prefix+'_cv')(0,1,bad).outputs['value']))
            self.assertTrue(np.isnan(getattr(self.spheroidal,prefix+'_ang1')(0,1,2.,1.).outputs['value']))
            self.assertTrue(np.isnan(getattr(self.spheroidal,prefix+'_rad1')(0,1,-1.,2.).outputs['value']))
            self.assertTrue(np.isnan(getattr(self.spheroidal,prefix+'_rad2')(0,1,0.,2.).outputs['value']))
            empty=getattr(self.spheroidal,prefix+'_ang1_array')(np.empty(0,dtype=np.intc),np.empty(0,dtype=np.intc),[],[])
            self.assertEqual(empty.status,0);self.assertEqual(empty.outputs['value'].shape,(0,))
        for args in ((0.,8.,1,1,3.),(5.,4.,1,1,3.),(5.,8.,2,0,3.),(5.,8.,-1,1,3.)):
            self.assertTrue(np.isnan(self.ellipsoidal.ellip_harm(*args).outputs['value']))
        self.assertTrue(np.isnan(self.ellipsoidal.ellip_harm(5.,8.,1,2,3.,signm=0).outputs['value']))
        self.assertTrue(np.isnan(self.ellipsoidal.ellip_harm_2(5.,8.,1,1,1.).outputs['value']))
        for n in (-2**31,2**31-1):
            with self.assertRaises(ValueError):self.spheroidal.pro_cv(0,n,1.)
        with self.assertRaises(ValueError):self.ellipsoidal.ellip_harm(5.,8.,1,2,.3,signm=-2**31)
        args=[np.array([0,1],dtype=np.intc),np.array([1,2],dtype=np.intc),np.array([1.,2.]),np.array([.2,.3])]
        for bad in (np.empty(1),np.empty(2,dtype=np.float32)):
            with self.assertRaises((ValueError,TypeError)):self.spheroidal.pro_ang1_array(*args,out={'value':bad})
        with self.assertRaises(ValueError):self.spheroidal.pro_ang1_array(*args,out={'value':args[3]})
        with self.assertRaises(ValueError):self.spheroidal.pro_cv_array([0],[1,2],[1.,2.])
        out={o:np.empty(2) for o in ('value','derivative')}
        result=self.spheroidal.pro_ang1_array(*args,out=out)
        for o in out:self.assertIs(result.outputs[o],out[o])
        out['value'].setflags(write=False)
        with self.assertRaises(ValueError):self.spheroidal.pro_ang1_array(*args,out=out)

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-spheroidal.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_spheroidal_ellipsoidal_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-spheroidal.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/spheroidal_ellipsoidal_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_spheroidal','test_special_spheroidal_angular','test_special_spheroidal_radial',
                     'test_special_spheroidal_radial2','test_special_ellipsoidal_harmonics'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1);start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+'use scifort_kinds, only: dp\nuse scifort_spheroidal\nuse scifort_ellipsoidal_harmonics\n'+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
