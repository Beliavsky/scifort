# SPDX-License-Identifier: MIT
"""Complex elementary and real/complex Spence interfaces."""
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


class ElementarySpenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_ELEMENTARY_SPENCE_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('elementary-spence-checked' if checked else 'elementary-spence-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'faddeeva','complex_elementary','spence')]
            groups=['complex_elementary_values','complex_spence_values','spence_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'elementary-spence.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_ELEMENTARY_SPENCE_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'elementary-spence-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_ELEMENTARY_SPENCE_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_elementary_spence_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Complex_elementary_values','Complex_spence_values','Spence_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.elementary=module.Complex_elementary_values(cls.library)
        cls.complex_spence=module.Complex_spence_values(cls.library)
        cls.spence=module.Spence_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_unary_complex_references_and_scalar_bulk_agreement(self):
        z=np.array([.25+.5j,-2+.5j,3-1j,0+1.5j])
        for name in ('ndtr','log_ndtr','expm1','log1p'):
            with self.subTest(name=name):
                result=getattr(self.elementary,name+'_array')(z)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(z),rtol=6e-13,atol=2e-14)
                for i,point in enumerate(z):
                    single=getattr(self.elementary,name)([point])
                    self.assertEqual(single.status,0)
                    np.testing.assert_equal(single.outputs['value'][0],result.outputs['value'][i])

    def test_normal_tails_principal_logarithm_and_derivative(self):
        z=np.array([-20+20j,30-30j,-40+.1j,10+.1j])
        result=self.elementary.log_ndtr_array(z)
        expected=special.log_ndtr(z)
        # mpmath 1.3.0, 90 digits: log(erfc(-z/sqrt(2))/2), exact z=30-30i.
        # Installed SciPy 1.15.3 differs by about 3.8e-12 relatively here.
        expected[1]=.0061956829373940715043263361272665-.0070346816811749734474874022201130j
        np.testing.assert_allclose(result.outputs['value'],expected,rtol=8e-13,atol=0.)
        self.assertLess(result.outputs['value'][2].real,-800.)
        self.assertLess(abs(result.outputs['value'][3]),1e-23)
        self.assertEqual(self.elementary.ndtr([-40+.1j]).outputs['value'][0],0j)
        z=np.array([.25+.5j,-2+.5j,3-1j])
        cdf=self.elementary.ndtr_array(z).outputs['value']
        np.testing.assert_allclose(cdf+self.elementary.ndtr_array(-z).outputs['value'],1.,rtol=3e-14,atol=3e-14)
        np.testing.assert_allclose(np.exp(self.elementary.log_ndtr_array(z).outputs['value']),cdf,rtol=6e-14,atol=3e-14)
        h=1e-5
        derivative=(self.elementary.ndtr_array(z+h).outputs['value']-
                    self.elementary.ndtr_array(z-h).outputs['value'])/(2*h)
        np.testing.assert_allclose(derivative,np.exp(-z*z/2)/np.sqrt(2*np.pi),rtol=6e-9,atol=1e-11)

    def test_expm1_log1p_tiny_values_branches_and_round_trips(self):
        tiny=np.array([1e-20+2e-20j,-1e-20+1e-20j])
        for name in ('expm1','log1p'):
            value=getattr(self.elementary,name+'_array')(tiny).outputs['value']
            np.testing.assert_allclose(value.real,tiny.real,rtol=3e-15,atol=0.)
            np.testing.assert_allclose(value.imag,tiny.imag,rtol=3e-15,atol=0.)
        z=np.array([.25+.5j,-.4+.1j,.1-.2j])
        value=self.elementary.log1p_array(self.elementary.expm1_array(z).outputs['value']).outputs['value']
        np.testing.assert_allclose(value,z,rtol=5e-15,atol=5e-17)
        cut=np.array([complex(-2.,0.),complex(-2.,-0.)])
        np.testing.assert_array_equal(self.elementary.log1p_array(cut).outputs['value'].imag,[np.pi,-np.pi])
        pole=self.elementary.log1p_array([complex(-1.,0.),complex(-1.,-0.)]).outputs['value']
        self.assertTrue(np.all(np.isneginf(pole.real)))
        np.testing.assert_array_equal(np.signbit(pole.imag),[False,True])
        axis=[complex(.2,0.),complex(.2,-0.)]
        for name in ('ndtr','log_ndtr','expm1','log1p'):
            value=getattr(self.elementary,name+'_array')(axis).outputs['value']
            np.testing.assert_array_equal(np.signbit(value.imag),[False,True])

    def test_paired_logarithms_mixed_inputs_and_zero_nan_rules(self):
        x=np.array([2+3j,1-.5j,-.5+1j]);y=np.array([-1+2j,3-.5j,1e-20+2e-20j])
        for name in ('xlogy','xlog1py'):
            result=getattr(self.elementary,name+'_array')(x,y)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(x,y),rtol=5e-14,atol=0.)
            for i in range(len(x)):
                np.testing.assert_equal(getattr(self.elementary,name)([x[i]],[y[i]]).outputs['value'][0],result.outputs['value'][i])
            for a,b in (([2.],[1+2j]),([2+3j],[4.])):
                np.testing.assert_allclose(getattr(self.elementary,name)(a,b).outputs['value'],getattr(special,name)(a,b),rtol=5e-14)
            for logarithm_arg in (0.,-1.,np.inf):
                result=getattr(self.elementary,name)([0.],[logarithm_arg])
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'][0],0j)
            for a,b in ((0j,complex(np.nan,0)),(complex(np.nan,0),1j)):
                value=getattr(self.elementary,name)([a],[b]).outputs['value'][0]
                self.assertTrue(np.isnan(value.real) and np.isnan(value.imag))

    def test_real_complex_spence_references_and_endpoints(self):
        z=np.array([1-1j,1.5+2j,3j,-10-5j,-2+1e-8j])
        result=self.complex_spence.spence_array(z)
        self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'],special.spence(z),rtol=7e-14,atol=2e-14)
        for i,point in enumerate(z):
            np.testing.assert_equal(self.complex_spence.spence([point]).outputs['value'][0],result.outputs['value'][i])
        x=np.array([0.,.1,.5,1.,2.,10.,1e10])
        real=self.spence.spence_array(x)
        self.assertEqual(real.status,0)
        np.testing.assert_allclose(real.outputs['value'],special.spence(x),rtol=7e-14,atol=2e-15)
        np.testing.assert_array_equal(self.complex_spence.spence_array(x).outputs['value'].real,real.outputs['value'])
        for i,point in enumerate(x):
            np.testing.assert_equal(self.spence.spence(point).outputs['value'],real.outputs['value'][i])
        self.assertEqual(self.spence.spence(1.).outputs['value'],0.)
        np.testing.assert_allclose(self.spence.spence(0.).outputs['value'],np.pi**2/6,rtol=2e-15)
        for point in (-1.,np.nan,np.inf,-np.inf):
            result=self.spence.spence(point);self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value']))

    def test_spence_cut_identities_huge_values_and_derivative(self):
        cut=np.array([complex(-2.,0.),complex(-2.,-0.)])
        values=self.complex_spence.spence_array(cut).outputs['value']
        np.testing.assert_allclose(values.real,2.3201804233130980,rtol=5e-15)
        np.testing.assert_allclose(values.imag,[-np.pi*np.log(3),np.pi*np.log(3)],rtol=5e-15)
        z=np.array([3+4j,.3+.2j])
        fn=lambda w:self.complex_spence.spence_array(w).outputs['value']
        np.testing.assert_allclose(fn(z)+fn(1-z),np.pi**2/6-np.log(z)*np.log(1-z),rtol=6e-14)
        np.testing.assert_allclose(fn(z.conj()),fn(z).conj(),rtol=6e-14)
        h=1e-5
        np.testing.assert_allclose((fn(z+h)-fn(z-h))/(2*h),np.log(z)/(1-z),rtol=8e-10,atol=2e-10)
        huge=self.complex_spence.spence([1e300+1e300j]).outputs['value'][0]
        self.assertTrue(np.isfinite(huge.real) and np.isfinite(huge.imag))
        # Exact nonnegative-axis convention fixes the imaginary zero by x>1.
        axis=self.complex_spence.spence_array([complex(.5,-0.),complex(2.,0.)]).outputs['value']
        np.testing.assert_array_equal(np.signbit(axis.imag),[False,True])

    def test_nonfinite_elementary_and_spence_values(self):
        for name in ('ndtr','log_ndtr','expm1','log1p'):
            value=getattr(self.elementary,name)([complex(np.nan,0)]).outputs['value'][0]
            self.assertTrue(np.isnan(value.real) and np.isnan(value.imag))
        self.assertEqual(self.elementary.ndtr([complex(np.inf,1)]).outputs['value'][0],1+0j)
        self.assertEqual(self.elementary.ndtr([complex(-np.inf,1)]).outputs['value'][0],0j)
        value=self.elementary.ndtr([complex(0,np.inf)]).outputs['value'][0]
        self.assertEqual(value.real,.5);self.assertTrue(np.isposinf(value.imag))
        value=self.elementary.log_ndtr([complex(-np.inf,0)]).outputs['value'][0]
        self.assertTrue(np.isneginf(value.real) and np.isnan(value.imag))
        value=self.elementary.log_ndtr([complex(np.inf,0)]).outputs['value'][0]
        self.assertTrue(np.signbit(value.real) and np.signbit(value.imag))
        self.assertEqual(self.elementary.expm1([complex(-np.inf,1)]).outputs['value'][0],-1+0j)
        self.assertTrue(np.isposinf(self.elementary.expm1([730+0j]).outputs['value'][0].real))
        value=self.elementary.log1p([complex(0,np.inf)]).outputs['value'][0]
        self.assertTrue(np.isposinf(value.real));self.assertEqual(value.imag,np.pi/2)
        for point in (complex(np.inf,0),complex(0,np.inf),complex(np.nan,0)):
            result=self.complex_spence.spence([point]);self.assertEqual(result.status,0)
            value=result.outputs['value'][0]
            self.assertTrue(np.isnan(value.real) and np.isnan(value.imag))

    def test_shapes_empty_inputs_and_caller_buffers(self):
        for name in ('ndtr','log_ndtr','expm1','log1p','xlogy','xlog1py'):
            args=([],[]) if name.startswith('xlog') else ([],)
            result=getattr(self.elementary,name+'_array')(*args)
            self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,(0,))
        for group in (self.spence,self.complex_spence):
            self.assertEqual(group.spence_array([]).status,0)
        x=np.array([.2+.3j,.4-.2j]);y=np.array([1+2j,3+4j]);out=np.empty(2,dtype=complex)
        result=self.elementary.xlogy_array(x,y,out={'value':out})
        self.assertIs(result.outputs['value'],out)
        for a,b in ((x,y[:1]),(x.reshape(1,2),y)):
            with self.assertRaises(ValueError):self.elementary.xlogy_array(a,b)
        for buffer in (x,y):
            with self.assertRaises(ValueError):self.elementary.xlogy_array(x,y,out={'value':buffer})
        with self.assertRaises(TypeError):self.elementary.xlogy_array(x,y,out={'value':np.empty(2,dtype=np.complex64)})
        readonly=np.empty(2,dtype=complex);readonly.flags.writeable=False
        with self.assertRaises(ValueError):self.elementary.ndtr_array(x,out={'value':readonly})
        with self.assertRaises(ValueError):self.elementary.ndtr_array(x,out={'value':out[:1]})
        sentinel=np.full(2,91+92j)
        self.assertEqual(self.elementary.xlogy(x,y,out={'value':sentinel}).status,1)
        np.testing.assert_equal(sentinel,91+92j)
        real_out=np.empty(2);result=self.spence.spence_array([.5,2.],out={'value':real_out})
        self.assertIs(result.outputs['value'],real_out)

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-elementary-spence.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_elementary_spence_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-elementary-spence.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/elementary_spence_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        # Select the existing umbrella overloads verbatim for these regressions.
        # No numerical implementation or regression assertion is rewritten.
        umbrella=(ROOT/'src/special.f90').read_text()
        names=('ndtr','log_ndtr','expm1','log1p','xlogy','xlog1py')
        lines=['module elementary_spence_test_compat','use scifort_kinds, only: dp',
               'use scifort_complex_elementary','use scifort_spence','use scifort_zeta']
        for name in names:lines+=['use scifort_special_elementary, only: '+name+'_real=>'+name]
        lines+=['implicit none']
        for name in names:
            start=umbrella.index('    interface '+name+'\n')
            end=umbrella.index('    end interface '+name,start)+len('    end interface '+name)
            lines+=[umbrella[start:end]]
        lines+=['contains']
        for match in re.finditer(r'    pure elemental function ((?:ndtr|log_ndtr|expm1|log1p|xlogy|xlog1py)_\w+_api)\(',umbrella):
            end=umbrella.index('    end function '+match[1],match.start())+len('    end function '+match[1])
            lines+=[umbrella[match.start():end]]
        lines+=['end module'];shim=self.folder/'compat.f90';shim.write_text('\n'.join(lines))
        for suffix in ('complex_elementary','complex_spence','zeta_spence'):
            name='test_special_'+suffix
            source=(ROOT/'test'/f'{name}.f90').read_text().replace('use scifort_special,','use elementary_spence_test_compat,')
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,shim,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
