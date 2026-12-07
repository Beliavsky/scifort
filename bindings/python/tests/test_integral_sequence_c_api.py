# SPDX-License-Identifier: MIT
"""Bessel integrals, complex zeros and combinatorial number sequences."""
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


class IntegralSequenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_INTEGRAL_SEQUENCE_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('integral-sequence-checked' if checked else 'integral-sequence-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'bessel_classic','bessel_integrals','faddeeva','erf_zeros','fresnel_zeros',
                'integer_sequences','bessel_jy','bessel_order','hypergeometric','bessel_misc')]
            groups=['bessel_integrals','complex_zeros','integer_sequences']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'integral-sequence.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_INTEGRAL_SEQUENCE_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'integral-sequence-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_INTEGRAL_SEQUENCE_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_integral_sequence_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Bessel_integrals','Complex_zeros','Integer_sequences']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.integrals=module.Bessel_integrals(cls.library)
        cls.zeros=module.Complex_zeros(cls.library)
        cls.numbers=module.Integer_sequences(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    integral_names=('itj0y0','it2j0y0','iti0k0','it2i0k0')

    @staticmethod
    def output_names(name):
        return ('ij0','iy0') if 'j0' in name else ('ii0','ik0')

    def test_bessel_integrals_scalar_bulk_and_references(self):
        x=np.array([.1,1.,3.,5.])
        for name in self.integral_names:
            result=getattr(self.integrals,name+'_array')(x)
            self.assertEqual(result.status,0)
            for output,ref in zip(self.output_names(name),getattr(special,name)(x)):
                np.testing.assert_allclose(result.outputs[output],ref,rtol=3e-10,atol=3e-12)
                for i in range(len(x)):
                    scalar=getattr(self.integrals,name)(x[i])
                    np.testing.assert_equal(scalar.outputs[output],result.outputs[output][i])
        # Independent references already checked into the native regression.
        expected={'itj0y0':(1.0583788214211277585,-.1682159767721502961),
                  'it2j0y0':(2.8773106078408096405,.00850315266830164195)}
        for name,reference in expected.items():
            result=getattr(self.integrals,name)(20.)
            for output,value in zip(self.output_names(name),reference):
                np.testing.assert_allclose(result.outputs[output],value,rtol=2e-12,atol=2e-14)

    def test_bessel_derivative_identities_endpoints_and_empty_calls(self):
        x=np.array([.3,1.5,4.]);h=1e-5
        expected={'itj0y0':(special.j0(x),special.y0(x)),
                  'it2j0y0':((1-special.j0(x))/x,-special.y0(x)/x),
                  'iti0k0':(special.i0(x),special.k0(x)),
                  'it2i0k0':((special.i0(x)-1)/x,-special.k0(x)/x)}
        for name in self.integral_names:
            names=self.output_names(name)
            plus=getattr(self.integrals,name+'_array')(x+h)
            minus=getattr(self.integrals,name+'_array')(x-h)
            for output,reference in zip(names,expected[name]):
                np.testing.assert_allclose((plus.outputs[output]-minus.outputs[output])/(2*h),
                                           reference,rtol=3e-7,atol=3e-9)
            empty=getattr(self.integrals,name+'_array')([])
            self.assertEqual(empty.status,0)
            self.assertEqual(empty.outputs[names[0]].shape,(0,))
            nan=getattr(self.integrals,name)(np.nan)
            self.assertTrue(all(np.isnan(nan.outputs[o]) for o in names))
            negative=getattr(self.integrals,name)(-1.)
            positive=getattr(self.integrals,name)(1.)
            parity=1 if 'it2' in name else -1
            np.testing.assert_equal(negative.outputs[names[0]],parity*positive.outputs[names[0]])
            self.assertTrue(np.isnan(negative.outputs[names[1]]))
            zero=getattr(self.integrals,name)(0.)
            self.assertEqual(zero.outputs[names[0]],0.)
            if name=='it2j0y0':self.assertTrue(np.isneginf(zero.outputs[names[1]]))
            elif name=='it2i0k0':self.assertTrue(np.isposinf(zero.outputs[names[1]]))
            else:self.assertEqual(zero.outputs[names[1]],0.)
            infinite=getattr(self.integrals,name)(np.inf)
            self.assertEqual(infinite.status,0)
            reference={'itj0y0':(1.,0.),'it2j0y0':(np.inf,0.),
                       'iti0k0':(np.inf,np.pi/2),'it2i0k0':(np.inf,0.)}[name]
            for output,value in zip(names,reference):np.testing.assert_equal(infinite.outputs[output],value)

    def test_complex_zero_families_ordering_and_residuals(self):
        for nt in (1,5,15):
            pair=self.zeros.fresnel_zeros(nt)
            self.assertEqual(pair.status,0)
            refs=special.fresnel_zeros(nt)
            for name,key,reference in (('fresnels_zeros','zeros_sine',refs[0]),
                                       ('fresnelc_zeros','zeros_cosine',refs[1])):
                one=getattr(self.zeros,name)(nt)
                self.assertEqual(one.status,0)
                actual=one.outputs['zeros']
                np.testing.assert_array_equal(actual,pair.outputs[key])
                np.testing.assert_allclose(actual,reference,rtol=4e-13,atol=4e-13)
                self.assertEqual(actual.dtype,np.complex128)
                self.assertTrue(np.all(actual.real>0) and np.all(actual.imag>0))
                self.assertTrue(np.all(np.diff(abs(actual))>0))
                residual=special.fresnel(actual)[0 if name=='fresnels_zeros' else 1]
                self.assertLess(np.max(abs(residual)),3e-12)
            erf=self.zeros.erf_zeros(nt)
            self.assertEqual(erf.status,0)
            actual=erf.outputs['zeros']
            np.testing.assert_allclose(actual,special.erf_zeros(nt),rtol=4e-13,atol=4e-13)
            self.assertTrue(np.all(actual.real>0) and np.all(actual.imag>0))
            self.assertTrue(np.all(np.diff(abs(actual))>0))
            self.assertLess(np.max(abs(special.erf(actual))),3e-12)

    def test_bernoulli_euler_sequences_and_overflow(self):
        for name in ('bernoulli','euler'):
            for n in (0,1,20,100):
                result=getattr(self.numbers,name)(n)
                self.assertEqual(result.status,0)
                values=result.outputs['values']
                self.assertEqual(values.shape,(n+1,))
                np.testing.assert_allclose(values,getattr(special,name)(n),rtol=3e-12,atol=3e-14)
                self.assertEqual(values[0],1.)
                np.testing.assert_array_equal(values[3 if name=='bernoulli' else 1::2],0.)
        self.assertEqual(self.numbers.bernoulli(1).outputs['values'][1],-.5)
        self.assertTrue(np.isposinf(self.numbers.euler(188).outputs['values'][188]))
        self.assertTrue(np.isneginf(self.numbers.bernoulli(260).outputs['values'][260]))

    def test_stirling_scalar_bulk_and_exact_integer_recurrence(self):
        row=[1]
        ns=[];ks=[];expected=[]
        for n in range(26):
            if n:
                row=[0]+[(row[k-1] if k-1<len(row) else 0)+k*(row[k] if k<len(row) else 0)
                         for k in range(1,n+1)]
            for k in range(n+2):
                ns.append(n);ks.append(k);expected.append(float(row[k]) if k<len(row) else 0.)
        result=self.numbers.stirling2_array(ns,ks)
        self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'],expected,rtol=3e-15,atol=0.)
        for n,k,value in ((0,0,1.),(10,3,9330.),(-1,0,0.),(10,-1,0.),(5,6,0.)):
            got=self.numbers.stirling2(n,k)
            self.assertEqual(got.status,0);self.assertEqual(got.outputs['value'],value)
        self.assertTrue(np.isposinf(self.numbers.stirling2(1000,500).outputs['value']))
        empty=np.empty(0,dtype=np.intc)
        self.assertEqual(self.numbers.stirling2_array(empty,empty).outputs['value'].shape,(0,))

    def test_caller_buffers_invalid_sizes_dtypes_and_aliasing(self):
        for name in ('erf_zeros','fresnels_zeros','fresnelc_zeros','fresnel_zeros'):
            keys=('zeros_sine','zeros_cosine') if name=='fresnel_zeros' else ('zeros',)
            out={k:np.empty(5,dtype=np.complex128) for k in keys}
            result=getattr(self.zeros,name)(5,out=out)
            for k in keys:self.assertIs(result.outputs[k],out[k])
            for bad in (0,-1,32767,2**31-1):
                with self.assertRaises(ValueError):getattr(self.zeros,name)(bad)
            for bad in (np.empty(4,dtype=complex),np.empty(5),np.empty(5,dtype=np.complex64)):
                with self.assertRaises((ValueError,TypeError)):
                    getattr(self.zeros,name)(5,out={keys[0]:bad})
        for name in ('bernoulli','euler'):
            out={'values':np.empty(21)}
            self.assertIs(getattr(self.numbers,name)(20,out=out).outputs['values'],out['values'])
            for bad in (-1,32767,2**31-1):
                with self.assertRaises(ValueError):getattr(self.numbers,name)(bad)
            with self.assertRaises(TypeError):getattr(self.numbers,name)(True)
        for args in ((2**31-1,0),(0,-2**31)):
            with self.assertRaises(ValueError):self.numbers.stirling2(*args)
        with self.assertRaises(TypeError):self.numbers.stirling2_array([1.],[1])
        with self.assertRaises(ValueError):self.numbers.stirling2_array([1],[0,1])
        shared=np.empty(3)
        with self.assertRaises(ValueError):self.integrals.itj0y0_array(shared,out={'ij0':shared})
        with self.assertRaises(ValueError):self.integrals.itj0y0_array([1,2,3],out={'ij0':shared,'iy0':shared})
        shared.setflags(write=False)
        with self.assertRaises(ValueError):self.integrals.itj0y0_array([1,2,3],out={'ij0':shared})
        z=np.empty(5,dtype=complex)
        with self.assertRaises(ValueError):self.zeros.fresnel_zeros(5,out={'zeros_sine':z,'zeros_cosine':z})

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-integral-sequence.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_integral_sequence_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-integral-sequence.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/integral_sequence_c_client.c',
                 self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_bessel_integrals','test_special_integer_sequences',
                     'test_special_fresnel_zeros','test_special_bessel_misc_erf_zeros'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            start=next(i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line))
            finish=start
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+('use scifort_kinds, only: dp\n'
                   'use scifort_bessel_integrals\nuse scifort_integer_sequences\n'
                   'use scifort_fresnel_zeros\nuse scifort_erf_zeros\nuse scifort_bessel_misc\n'
                   'use scifort_faddeeva, only: erf=>erf_complex, fresnel=>fresnel_complex\n')+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
