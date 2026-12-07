# SPDX-License-Identifier: MIT
"""Complex error, Fresnel and exponential/sine integral interfaces."""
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


class ComplexIntegralsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_COMPLEX_INTEGRALS_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('complex-integrals-checked' if checked else 'complex-integrals-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'faddeeva','exponential_integrals','complex_exponential_integrals','complex_sine_integrals')]
            groups=['complex_error_values','complex_exponential_values','complex_sine_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'complex-integrals.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_COMPLEX_INTEGRALS_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'complex-integrals-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_COMPLEX_INTEGRALS_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_complex_integrals_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Complex_error_values','Complex_exponential_values','Complex_sine_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.error=module.Complex_error_values(cls.library)
        cls.exp=module.Complex_exponential_values(cls.library)
        cls.sine=module.Complex_sine_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_error_functions_references_identities_and_scalar_bulk(self):
        z=np.array([.25+.5j,-1+.75j,2-1j,10+10j,0+1.5j])
        for name in ('wofz','erf','erfc','erfcx','erfi','dawsn'):
            with self.subTest(name=name):
                result=getattr(self.error,name+'_array')(z)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(z),
                                           rtol=8e-13,atol=3e-14)
                for i,point in enumerate(z):
                    scalar=getattr(self.error,name)([point])
                    self.assertEqual(scalar.status,0)
                    np.testing.assert_equal(scalar.outputs['value'][0],result.outputs['value'][i])
        z=z[:3]
        value=lambda n: getattr(self.error,n+'_array')(z).outputs['value']
        np.testing.assert_allclose(value('erf')+value('erfc'),1,rtol=8e-14,atol=8e-14)
        np.testing.assert_allclose(value('erfcx'),np.exp(z*z)*value('erfc'),rtol=8e-14,atol=8e-14)
        np.testing.assert_allclose(value('wofz'),self.error.erfcx_array(-1j*z).outputs['value'],rtol=8e-14)
        np.testing.assert_allclose(value('dawsn'),np.sqrt(np.pi)/2*np.exp(-z*z)*value('erfi'),rtol=8e-14)

    def test_fresnel_and_modified_fresnel_pairs(self):
        z=np.array([.5+.25j,1+2j,3-2j,0+2j,5+5j])
        result=self.error.fresnel_array(z)
        self.assertEqual(result.status,0)
        for key,expected in zip(('s','c'),special.fresnel(z)):
            np.testing.assert_allclose(result.outputs[key],expected,rtol=9e-13,atol=2e-14)
            for i,point in enumerate(z):
                np.testing.assert_equal(self.error.fresnel([point]).outputs[key][0],result.outputs[key][i])
        x=np.array([0.,.1,1.,5.])
        for name,keys in (('modfresnelp',('fp','kp')),('modfresnelm',('fm','km'))):
            result=getattr(self.error,name+'_array')(x)
            self.assertEqual(result.status,0)
            for key,expected in zip(keys,getattr(special,name)(x)):
                np.testing.assert_allclose(result.outputs[key],expected,rtol=2e-12,atol=4e-14)
                for i,point in enumerate(x):
                    np.testing.assert_equal(getattr(self.error,name)(point).outputs[key][0],result.outputs[key][i])
        plus=self.error.modfresnelp_array(x).outputs
        minus=self.error.modfresnelm_array(x).outputs
        for p,m in (('fp','fm'),('kp','km')):np.testing.assert_equal(minus[m],plus[p].conj())
        negative=self.error.modfresnelp_array(-x).outputs
        # Defining integral is authoritative where installed SciPy differs for negative x.
        np.testing.assert_allclose(negative['fp']+plus['fp'],np.sqrt(np.pi/2)*(1+1j),rtol=4e-14)

    def test_voigt_limits_and_paired_widths(self):
        x=np.array([0.,1.,-2.,3.]);sigma=np.array([1.,0.,.5,0.]);gamma=np.array([.5,1.,0.,0.])
        result=self.error.voigt_profile_array(x,sigma,gamma)
        self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'],special.voigt_profile(x,sigma,gamma),rtol=8e-14,atol=1e-16)
        for i in range(len(x)):
            np.testing.assert_equal(self.error.voigt_profile(x[i],sigma[i],gamma[i]).outputs['value'],result.outputs['value'][i])
        self.assertTrue(np.isposinf(self.error.voigt_profile(0.,0.,0.).outputs['value']))
        self.assertTrue(np.isnan(self.error.voigt_profile(np.nan,1.,1.).outputs['value']))
        for widths in ((1.,-1.),(-1.,1.)):
            np.testing.assert_allclose(self.error.voigt_profile(.5,*widths).outputs['value'],
                                       special.voigt_profile(.5,*widths),rtol=8e-14)

    def test_exponential_integrals_branches_and_signed_zero(self):
        z=np.array([.5+.25j,-1+.5j,10+10j,-20+1e-8j,3-2j])
        for name in ('exp1','expi'):
            result=getattr(self.exp,name+'_array')(z)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(z),rtol=9e-13,atol=4e-14)
            for i,point in enumerate(z):
                np.testing.assert_equal(getattr(self.exp,name)([point]).outputs['value'][0],result.outputs['value'][i])
        cut=np.array([complex(-1.,0.),complex(-1.,-0.)])
        e1=self.exp.exp1_array(cut).outputs['value']
        np.testing.assert_equal(e1.imag,[-np.pi,np.pi])
        ei=self.exp.expi_array(cut).outputs['value']
        np.testing.assert_allclose(ei.real,special.expi(-1.),rtol=2e-15)
        self.assertTrue(np.all(np.signbit(ei.imag)))
        zero=self.exp.exp1([0j]).outputs['value'][0]
        self.assertTrue(np.isposinf(zero.real));self.assertEqual(zero.imag,0.)
        self.assertTrue(np.isneginf(self.exp.expi([0j]).outputs['value'][0].real))
        for name in ('exp1','expi'):
            for point in (complex(np.nan,0),complex(np.inf,0),complex(0,np.inf)):
                result=getattr(self.exp,name)([point])
                self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value'][0].real))
                self.assertTrue(np.isnan(result.outputs['value'][0].imag))

    def test_sine_integrals_references_branches_endpoints_and_derivatives(self):
        z=np.array([.5+.25j,-1+.5j,10+10j,3-2j])
        for name,keys in (('sici',('si','ci')),('shichi',('shi','chi'))):
            result=getattr(self.sine,name+'_array')(z)
            self.assertEqual(result.status,0)
            for key,expected in zip(keys,getattr(special,name)(z)):
                np.testing.assert_allclose(result.outputs[key],expected,rtol=2e-12,atol=1e-13)
                for i,point in enumerate(z):
                    np.testing.assert_equal(getattr(self.sine,name)([point]).outputs[key][0],result.outputs[key][i])
            cut=np.array([complex(-1.,0.),complex(-1.,-0.)])
            np.testing.assert_equal(getattr(self.sine,name+'_array')(cut).outputs[keys[1]].imag,np.pi)
            zero=getattr(self.sine,name)([0j]).outputs
            self.assertEqual(zero[keys[0]][0],0j)
            self.assertTrue(np.isneginf(zero[keys[1]][0].real))
            self.assertTrue(np.isnan(zero[keys[1]][0].imag))
            h=1e-5;point=np.array([.7+.2j])
            plus=getattr(self.sine,name+'_array')(point+h).outputs
            minus=getattr(self.sine,name+'_array')(point-h).outputs
            funcs=(np.sin,np.cos) if name=='sici' else (np.sinh,np.cosh)
            for key,func in zip(keys,funcs):
                np.testing.assert_allclose((plus[key]-minus[key])/(2*h),func(point)/point,rtol=4e-10,atol=2e-10)

    def test_empty_arrays_caller_outputs_and_rejected_shapes(self):
        groups=((self.error,('wofz','erf','erfc','erfcx','erfi','dawsn','fresnel','modfresnelp','modfresnelm')),
                (self.exp,('exp1','expi')),(self.sine,('sici','shichi')))
        for group,names in groups:
            for name in names:
                empty=getattr(group,name+'_array')([])
                self.assertEqual(empty.status,0)
                for value in empty.outputs.values():self.assertEqual(value.shape,(0,))
        self.assertEqual(self.error.voigt_profile_array([],[],[]).status,0)
        z=np.array([.5+.25j,1.+.5j]);out=np.empty(2,dtype=np.complex128)
        result=self.error.erf_array(z,out={'value':out})
        self.assertIs(result.outputs['value'],out)
        with self.assertRaises(ValueError):self.error.erf_array(z,out={'value':z})
        with self.assertRaises(TypeError):self.error.erf_array(z,out={'value':np.empty(2,dtype=np.complex64)})
        with self.assertRaises(ValueError):self.error.erf_array(z,out={'value':np.empty(1,dtype=complex)})
        readonly=np.empty(2,dtype=complex);readonly.flags.writeable=False
        with self.assertRaises(ValueError):self.error.erf_array(z,out={'value':readonly})
        with self.assertRaises(ValueError):self.error.fresnel_array(z,out={'s':out,'c':out})
        with self.assertRaises(ValueError):self.error.voigt_profile_array([1.,2.],[1.],[1.,1.])
        # Length two reaches the bridge, which rejects non-single-point transport.
        sentinel=np.full(2,91+92j)
        result=self.error.erf(z,out={'value':sentinel})
        self.assertEqual(result.status,1);np.testing.assert_equal(sentinel,91+92j)
        bad=self.error.modfresnelp(1.,one=2)
        self.assertEqual(bad.status,1)

    def test_nonfinite_error_and_sine_values(self):
        for name in ('wofz','erf','erfc','erfcx','erfi','dawsn'):
            result=getattr(self.error,name)([complex(np.nan,0)])
            self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value'][0].real))
        np.testing.assert_equal(self.error.wofz([complex(0,np.inf)]).outputs['value'],0j)
        np.testing.assert_equal(self.error.wofz([complex(np.inf,0)]).outputs['value'],0j)
        for name in ('modfresnelp','modfresnelm'):
            for x in (np.nan,np.inf,-np.inf,1e200):
                result=getattr(self.error,name)(x)
                self.assertEqual(result.status,0)
                for value in result.outputs.values():
                    self.assertTrue(np.isnan(value[0].real));self.assertTrue(np.isnan(value[0].imag))
        for name in ('sici','shichi'):
            result=getattr(self.sine,name)([complex(np.nan,0)])
            self.assertEqual(result.status,0)
            for value in result.outputs.values():
                self.assertTrue(np.isnan(value[0].real));self.assertTrue(np.isnan(value[0].imag))
        pos=self.sine.sici([complex(np.inf,0)]).outputs
        np.testing.assert_equal(pos['si'],np.pi/2);np.testing.assert_equal(pos['ci'],0j)
        neg=self.sine.sici([complex(-np.inf,0)]).outputs
        np.testing.assert_equal(neg['si'],-np.pi/2);np.testing.assert_equal(neg['ci'],1j*np.pi)

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-complex-integrals.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_complex_integrals_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-complex-integrals.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/complex_integrals_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        # Recreate only the umbrella's real/complex overloads required by these
        # unchanged regression assertions, avoiding unrelated umbrella modules.
        lines=['module complex_integrals_test_compat','use scifort_kinds, only: dp',
               'use scifort_faddeeva','use scifort_complex_exponential_integrals',
               'use scifort_complex_sine_integrals',
               'use scifort_exponential_integrals, only: real_exp1=>exp1,real_expi=>expi, &',
               'real_sici=>sici,real_shichi=>shichi',
               'use scifort_error_fresnel, only: real_dawsn=>dawsn,real_erfcx=>erfcx, &',
               'real_erfi=>erfi,real_fresnel=>fresnel','implicit none']
        for name in ('erf','erfc','dawsn','erfcx','erfi','fresnel','exp1','expi','sici','shichi'):
            lines+=['interface '+name,'procedure :: '+name+'_complex']
            lines+=['procedure :: real_'+name]
            lines+=['end interface']
        lines+=['contains']
        for name in ('erf','erfc'):
            lines+=['pure elemental function real_'+name+'(x) result(y)',
                    'real(dp),intent(in):: x','real(dp):: y','intrinsic :: '+name,'y='+name+'(x)',
                    'end function']
        lines+=['end module']
        shim=self.folder/'compat.f90';shim.write_text('\n'.join(lines))
        for suffix in ('complex_error','complex_fresnel','complex_exponential_integrals',
                       'complex_sine_integrals','faddeeva','modified_fresnel'):
            name='test_special_'+suffix
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            start=next(i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line))
            finish=start
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+''.join(lines[start:finish+1]).replace('scifort_special','complex_integrals_test_compat')+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,shim,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
