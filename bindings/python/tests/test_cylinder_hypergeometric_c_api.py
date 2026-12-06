# SPDX-License-Identifier: MIT
"""Parabolic-cylinder and complex hypergeometric C/Python contracts."""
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
from scifort.parabolic_sequences import ParabolicCylinderSequences


def run(command, **kwargs):
    result=subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class CylinderValuesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_CYLINDER_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('cylinder-checked' if checked else 'cylinder-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/bessel_jy.f90','src/special/bessel_order.f90',
                     'src/special/hypergeometric.f90','src/special/parabolic_cylinder.f90']
            groups=['parabolic_cylinder_values','complex_hypergeometric_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'cylinder.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_CYLINDER_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'cylinder-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_CYLINDER_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_cylinder_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Parabolic_cylinder_values','Complex_hypergeometric_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.real=module.Parabolic_cylinder_values(cls.library)
        cls.complex=module.Complex_hypergeometric_values(cls.library)
        cls.sequence=ParabolicCylinderSequences(cls.real)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_parabolic_scalar_bulk_reference_and_derivatives(self):
        parameter=np.array([-.5,0.,.5,1.3]);x=np.array([-1.,.2,1.,2.])
        for name,outputs in [('pbdv',('d','dprime')),('pbvv',('vv','vprime')),('pbwa',('w','wprime'))]:
            result=getattr(self.real,name+'_array')(parameter,x)
            self.assertEqual(result.status,0)
            ref=getattr(special,name)(parameter,x)
            for output,expected in zip(outputs,ref):
                np.testing.assert_allclose(result.outputs[output],expected,rtol=3e-10,atol=4e-12,err_msg=name)
            for i in range(4):
                scalar=getattr(self.real,name)(parameter[i],x[i])
                self.assertEqual(scalar.status,0)
                for output in outputs:np.testing.assert_equal(scalar.outputs[output],result.outputs[output][i])
            h=2e-5
            plus=getattr(self.real,name+'_array')(parameter,x+h).outputs[outputs[0]]
            minus=getattr(self.real,name+'_array')(parameter,x-h).outputs[outputs[0]]
            np.testing.assert_allclose(result.outputs[outputs[1]],(plus-minus)/(2*h),rtol=4e-8,atol=2e-9)
        np.testing.assert_allclose(self.real.pbdv(0.,.7).outputs['d'],np.exp(-.7**2/4),rtol=3e-14)
        bad=self.real.pbwa(6.,1.)
        self.assertEqual(bad.status,0)
        self.assertTrue(np.isnan(bad.outputs['w']))

    def test_complex_hypergeometric_all_methods_and_paired_parameters(self):
        z=np.array([-.3+.2j,.2-.4j,.8+.3j])
        values=dict(v=np.array([1.3,1.7,2.1]),a=np.array([.3,.5,.7]),
                    b=np.array([1.7,1.9,2.2]),c=np.array([2.3,2.5,2.7]),z=z)
        for name,spec in self.complex._specs.items():
            if not name.endswith('_array'):continue
            method=name.removeprefix('values_');native=method.removesuffix('_array')
            args=[values[a] for a in spec['inputs']]
            result=getattr(self.complex,method)(*args)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,native)(*args),rtol=4e-11,atol=3e-12)
            conjugate=getattr(self.complex,method)(*[a.conj() if np.iscomplexobj(a) else a for a in args])
            np.testing.assert_allclose(conjugate.outputs['value'],result.outputs['value'].conj(),rtol=4e-12,atol=4e-13)
            for i in range(3):
                args_i=[a[i:i+1] if np.iscomplexobj(a) else a[i] for a in args]
                scalar=getattr(self.complex,native)(*args_i)
                np.testing.assert_equal(scalar.outputs['value'][0],result.outputs['value'][i])
        z=np.array([0.,.5+.2j,1.2-.3j])
        np.testing.assert_allclose(self.complex.hyp1f1_array(np.ones(3),np.ones(3),z).outputs['value'],np.exp(z),rtol=3e-14)
        np.testing.assert_allclose(self.complex.hyp2f1_array(np.ones(3),np.full(3,.7),np.full(3,.7),z).outputs['value'],1/(1-z),rtol=3e-14)

    def test_sequence_lengths_values_ordering_and_outputs(self):
        for name,outputs,scalar in [('pbdv_seq',('dv','dpdx'),'pbdv'),('pbvv_seq',('vv','vp'),'pbvv')]:
            for v in (-2.7,-.2,0.,.5,1.,2.3,5.7):
                result=getattr(self.sequence,name)(v,.7)
                self.assertEqual(result.status,0)
                count=max(int(v),1)+1
                self.assertEqual(result.outputs[outputs[0]].shape,(count,))
                start=np.mod(max(int(v),1)+v-int(v),1.)
                reference=getattr(special,scalar)(start+np.arange(count),.7)
                for output,ref in zip(outputs,reference):
                    np.testing.assert_allclose(result.outputs[output],ref,rtol=3e-10,atol=5e-11)
                out={o:np.empty(count) for o in outputs}
                got=getattr(self.sequence,name)(v,.7,out=out)
                for o in outputs:
                    self.assertIs(got.outputs[o],out[o]);np.testing.assert_array_equal(out[o],result.outputs[o])
        for n in (0,1,2,5):
            z=.3+.2j
            result=self.sequence.pbdn_seq(n,z)
            self.assertEqual(result.status,0)
            count=max(n,1)+1;indices=np.arange(count)
            # D_n(z) = exp(-z*z/4) * He_n(z), with the probabilists' Hermite convention.
            reference=np.array([np.polynomial.hermite_e.hermeval(z,[0]*k+[1]) for k in indices])*np.exp(-z*z/4)
            next_values=np.array([np.polynomial.hermite_e.hermeval(z,[0]*(k+1)+[1]) for k in indices])*np.exp(-z*z/4)
            np.testing.assert_allclose(result.outputs['dn'],reference,rtol=4e-14,atol=4e-14)
            np.testing.assert_allclose(result.outputs['dpdz'],.5*z*reference-next_values,rtol=4e-14,atol=4e-14)
        self.assertEqual(self.real.pbdv_seq(2.3,.7,count=4).status,3)
        self.assertEqual(self.real.pbdv_seq(np.nan,.7).status,1)
        self.assertEqual(self.real.pbvv_seq(100001.,.7).status,1)
        for v in (np.nan,np.inf,-np.inf,100001.,-100001.,10**1000):
            with self.assertRaises(ValueError):self.sequence.pbdv_seq(v,.7)
        for v in (True,[2.3],2+0j,'2.3'):
            with self.assertRaises(TypeError):self.sequence.pbvv_seq(v,.7)
        for n in (-1,100001):
            with self.assertRaises(ValueError):self.sequence.pbdn_seq(n,.3j)
        for n in (True,1.5):
            with self.assertRaises(TypeError):self.sequence.pbdn_seq(n,.3j)
        with self.assertRaises(TypeError):self.sequence.pbdn_seq(1,[.3j])

    def test_bulk_empty_nan_infinity_and_caller_buffers(self):
        for method,outputs in ((self.real.pbdv_array,('d','dprime')),(self.real.pbvv_array,('vv','vprime')),
                               (self.real.pbwa_array,('w','wprime'))):
            self.assertEqual(method([],[]).status,0)
            for o in outputs:self.assertEqual(method([],[]).outputs[o].shape,(0,))
            p=np.array([.3,.7]);x=np.array([.2,.4]);out={o:np.empty(2) for o in outputs}
            result=method(p,x,out=out)
            for o in outputs:self.assertIs(result.outputs[o],out[o])
            with self.assertRaises(ValueError):method(p,[.3])
            with self.assertRaises(ValueError):method(p,x,out={outputs[0]:x})
        out=np.empty(2,dtype=complex)
        r=self.complex.hyp1f1_array([.3,.7],[1.2,1.3],[.2j,.3j],out={'value':out})
        self.assertEqual(r.status,0);self.assertIs(r.outputs['value'],out)
        for bad in (np.empty(1,dtype=complex),np.empty(2),np.empty(2,dtype=np.complex64)):
            with self.assertRaises((TypeError,ValueError)):
                self.complex.hyp1f1_array([.3,.7],[1.2,1.3],[.2j,.3j],out={'value':bad})
        out.setflags(write=False)
        with self.assertRaises(ValueError):self.complex.hyp1f1_array([.3,.7],[1.2,1.3],[.2j,.3j],out={'value':out})
        self.assertEqual(self.complex.hyp0f1_array([],[]).outputs['value'].shape,(0,))
        self.assertEqual(self.complex.hyp0f1(1.3,[.2j,.3j]).status,1)
        with self.assertRaises(ValueError):self.complex.hyp0f1(1.3,[])
        self.assertTrue(np.isnan(self.real.pbdv(np.nan,1.).outputs['d']))
        self.assertTrue(np.isnan(self.real.pbvv(np.inf,1.).outputs['vv']))
        self.assertTrue(np.isnan(self.complex.hyp1f1(.3,1.2,[np.nan+1j]).outputs['value'][0]))
        for name in ('hyp0f1','hyp1f1','hyp2f1'):
            args={'hyp0f1':[1.3,[0j]],'hyp1f1':[.3,1.2,[0j]],'hyp2f1':[.3,.7,1.4,[0j]]}[name]
            np.testing.assert_array_equal(getattr(self.complex,name)(*args).outputs['value'],1)

    def test_fortran_c_cpp_clients(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-cylinder.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_cylinder_hypergeometric_c_api.f90',
             *self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-cylinder.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/cylinder_hypergeometric_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))

    def test_existing_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        for name in ('test_special_parabolic_cylinder','test_special_hyp0f1','test_special_hyp1f1',
                     'test_special_hyp2f1','test_special_hyperu'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1);start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+'use scifort_kinds, only: dp\nuse scifort_parabolic_cylinder\nuse scifort_hypergeometric\n'+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
