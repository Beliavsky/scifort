# SPDX-License-Identifier: MIT
"""Kelvin and Mathieu values, roots and coefficient buffer contracts."""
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


class KelvinMathieuTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_KELVIN_MATHIEU_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('kelvin-mathieu-checked' if checked else 'kelvin-mathieu-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/bessel_jy.f90','src/special/kelvin.f90','src/special/mathieu.f90']
            groups=['kelvin_values','mathieu_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'kelvin_mathieu.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_KELVIN_MATHIEU_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'kelvin-mathieu-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_KELVIN_MATHIEU_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_kelvin_mathieu_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Kelvin_values','Mathieu_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.kelvin=module.Kelvin_values(cls.library)
        cls.mathieu=module.Mathieu_values(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_all_kelvin_values_and_combined_components(self):
        x=np.array([.1,1.,5.,10.,25.])
        for name in ('ber','bei','ker','kei','berp','beip','kerp','keip'):
            result=getattr(self.kelvin,name+'_array')(x)
            self.assertEqual(result.status,0)
            reference=getattr(special,name)(x)
            np.testing.assert_allclose(result.outputs['value'][x!=10],reference[x!=10],rtol=3e-10,atol=2e-12,err_msg=name)
            # SciPy 1.15.3's switch near x=10 differs from high-precision Bessel identities.
            np.testing.assert_allclose(result.outputs['value'][x==10],reference[x==10],rtol=2e-9,atol=2e-12,err_msg=name)
            for i in range(len(x)):
                np.testing.assert_equal(getattr(self.kelvin,name)(x[i]).outputs['value'],result.outputs['value'][i])
        combined=self.kelvin.kelvin_array(x)
        self.assertEqual(combined.status,0)
        for output,ref in zip(('be','ke','bep','kep'),special.kelvin(x)):
            np.testing.assert_allclose(combined.outputs[output][x!=10],ref[x!=10],rtol=3e-10,atol=3e-12)
            np.testing.assert_allclose(combined.outputs[output][x==10],ref[x==10],rtol=2e-9,atol=3e-12)
            for i in range(len(x)):
                np.testing.assert_equal(self.kelvin.kelvin(x[i]).outputs[output][0],combined.outputs[output][i])
        np.testing.assert_array_equal(self.kelvin.ber_array(-x).outputs['value'],self.kelvin.ber_array(x).outputs['value'])
        np.testing.assert_array_equal(self.kelvin.berp_array(-x).outputs['value'],-self.kelvin.berp_array(x).outputs['value'])
        # 70-digit Bessel-identity references, also recorded by the native Kelvin regression.
        reference10=dict(ber=138.840465941632647206379898774,
                         bei=56.3704585539066382327749170916,
                         berp=51.1952583935996113822673273510,
                         beip=135.309301715964613584056848162,
                         ker=.000129466330214806122154239374410,
                         kei=-.000307524569088144199016772703501,
                         kerp=-.000315596934420897502199359967003,
                         keip=.000140913837612616130626223640454)
        for name,reference in reference10.items():
            np.testing.assert_allclose(getattr(self.kelvin,name)(10.).outputs['value'],reference,
                                       rtol=3e-12,atol=2e-13,err_msg=name)
        self.assertTrue(np.isnan(self.kelvin.ker(-1.).outputs['value']))
        self.assertTrue(np.isposinf(self.kelvin.ker(0.).outputs['value']))
        self.assertTrue(np.isneginf(self.kelvin.kerp(0.).outputs['value']))
        self.assertEqual(self.kelvin.ber(0.).outputs['value'],1)

    def test_all_kelvin_zero_families_and_residuals(self):
        outputs=('berz','beiz','kerz','keiz','berpz','beipz','kerpz','keipz')
        combined=self.kelvin.kelvin_zeros(3)
        self.assertEqual(combined.status,0)
        reference=special.kelvin_zeros(3)
        for output,native,ref in zip(outputs,('ber','bei','ker','kei','berp','beip','kerp','keip'),reference):
            single=getattr(self.kelvin,native+'_zeros')(3)
            self.assertEqual(single.status,0)
            np.testing.assert_array_equal(single.outputs['zeros'],combined.outputs[output])
            np.testing.assert_allclose(single.outputs['zeros'],ref,rtol=3e-10,atol=2e-10,err_msg=native)
            self.assertTrue(np.all(single.outputs['zeros']>0))
            self.assertTrue(np.all(np.diff(single.outputs['zeros'])>0))
            residual=getattr(self.kelvin,native+'_array')(single.outputs['zeros']).outputs['value']
            # B-family grows exponentially, so scale residuals by the joint Kelvin magnitude.
            components=self.kelvin.kelvin_array(single.outputs['zeros']).outputs
            scale=np.abs(components['be' if native in ('ber','bei') else 'bep' if native in ('berp','beip') else 'ke' if native in ('ker','kei') else 'kep'])
            np.testing.assert_allclose(residual/scale,0,atol=4e-10)
        for n in (0,-1,201,2**31):
            with self.assertRaises(ValueError):self.kelvin.kelvin_zeros(n)
        out={o:np.empty(3) for o in outputs}
        result=self.kelvin.kelvin_zeros(3,out=out)
        for o in outputs:self.assertIs(result.outputs[o],out[o])

    def test_all_mathieu_values_and_coordinate_derivatives(self):
        m=np.array([1,2,3],dtype=np.intc);q=np.array([.2,1.,2.])
        for name in ('mathieu_a','mathieu_b'):
            got=getattr(self.mathieu,name+'_array')(m,q)
            self.assertEqual(got.status,0)
            np.testing.assert_allclose(got.outputs['value'],getattr(special,name)(m,q),rtol=4e-12,atol=4e-12)
            for i in range(3):np.testing.assert_equal(getattr(self.mathieu,name)(m[i],q[i]).outputs['value'],got.outputs['value'][i])
        for name in ('mathieu_cem','mathieu_sem','mathieu_modcem1','mathieu_modcem2','mathieu_modsem1','mathieu_modsem2'):
            angular=name in ('mathieu_cem','mathieu_sem')
            x=np.array([12.,30.,45.]) if angular else np.array([.2,.5,1.])
            got=getattr(self.mathieu,name+'_array')(m,q,x)
            self.assertEqual(got.status,0)
            reference=getattr(special,name)(m,q,x)
            for output,ref in zip(('value','derivative'),reference):
                np.testing.assert_allclose(got.outputs[output],ref,rtol=3e-10,atol=3e-11,err_msg=name)
                for i in range(3):np.testing.assert_equal(getattr(self.mathieu,name)(m[i],q[i],x[i]).outputs[output],got.outputs[output][i])
            h=2e-5
            shift=h*180/np.pi if angular else h
            plus=getattr(self.mathieu,name+'_array')(m,q,x+shift).outputs['value']
            minus=getattr(self.mathieu,name+'_array')(m,q,x-shift).outputs['value']
            np.testing.assert_allclose(got.outputs['derivative'],(plus-minus)/(2*h),rtol=3e-7,atol=3e-8,err_msg=name)
        for name in ('mathieu_a','mathieu_b'):
            np.testing.assert_array_equal(getattr(self.mathieu,name+'_array')(m,np.zeros(3)).outputs['value'],m*m)
        self.assertTrue(np.isnan(self.mathieu.mathieu_b(0,1.).outputs['value']))
        self.assertTrue(np.isnan(self.mathieu.mathieu_modcem1(1,0.,.3).outputs['value']))
        for name in ('mathieu_a','mathieu_b','mathieu_cem','mathieu_sem'):
            args=[m,-q]+([] if name in ('mathieu_a','mathieu_b') else [np.array([12.,30.,45.])])
            got=getattr(self.mathieu,name+'_array')(*args)
            ref=getattr(special,name)(*args)
            for output,expected in zip(('value','derivative'),ref if isinstance(ref,tuple) else [ref]):
                np.testing.assert_allclose(got.outputs[output],expected,rtol=3e-10,atol=3e-11)

    def test_mathieu_coefficient_capacity_normalization_and_reconstruction(self):
        for family in ('even','odd'):
            method=getattr(self.mathieu,'mathieu_'+family+'_coef')
            for m in (1,2,3,4):
                result=method(m,1.)
                self.assertEqual(result.status,0)
                count=int(result.outputs['n_coeff']);self.assertEqual(count,32)
                coeff=result.outputs['coeff'][:count]
                self.assertEqual(result.outputs['coeff'].shape,(256,))
                np.testing.assert_array_equal(result.outputs['coeff'][count:],0)
                ref=getattr(special,'mathieu_'+family+'_coef')(m,1.)
                k=min(len(ref),count)
                np.testing.assert_allclose(coeff[:k],ref[:k],rtol=2e-10,atol=4e-12)
                np.testing.assert_allclose(coeff[k:],0,atol=4e-12)
                norm=np.sum(coeff**2)+(coeff[0]**2 if family=='even' and m%2==0 else 0)
                np.testing.assert_allclose(norm,1.,atol=4e-14)
                frequency=2*np.arange(count)+(m%2 if family=='even' else 1 if m%2 else 2)
                angle=.37
                basis=np.cos(frequency*angle) if family=='even' else np.sin(frequency*angle)
                ref=getattr(self.mathieu,'mathieu_cem' if family=='even' else 'mathieu_sem')(m,1.,angle*180/np.pi)
                np.testing.assert_allclose(np.dot(coeff,basis),ref.outputs['value'],rtol=3e-14,atol=3e-14)
                out=np.full(count,99.)
                exact=method(m,1.,capacity=count,out={'coeff':out})
                self.assertEqual(exact.status,0);self.assertIs(exact.outputs['coeff'],out)
                np.testing.assert_array_equal(out,coeff)
                query=method(m,1.,capacity=0)
                self.assertEqual(query.status,3);self.assertEqual(query.outputs['n_coeff'],count)
                small=np.full(4,99.)
                self.assertEqual(method(m,1.,capacity=4,out={'coeff':small}).status,3)
                np.testing.assert_array_equal(small,99)
            larger=method(1,25.)
            self.assertEqual(larger.status,0);self.assertEqual(larger.outputs['n_coeff'],34)
            out=np.full(256,99.)
            unsupported=method(500,1.,out={'coeff':out})
            self.assertEqual(unsupported.status,2);np.testing.assert_array_equal(out,99)
            failed=method(1,-1.,out={'coeff':out})
            self.assertEqual(failed.status,1);np.testing.assert_array_equal(out,99)

    def test_empty_nonfinite_buffers_and_unsafe_requests(self):
        self.assertEqual(self.kelvin.kelvin_array([]).status,0)
        self.assertEqual(self.mathieu.mathieu_a_array(np.empty(0,dtype=np.intc),[]).status,0)
        for bad in (np.nan,np.inf,-np.inf):
            self.assertTrue(np.isnan(self.kelvin.ber(bad).outputs['value']))
            self.assertTrue(np.isnan(self.mathieu.mathieu_a(1,bad).outputs['value']))
        self.assertEqual(self.mathieu.mathieu_a(1,1e300).status,1)
        for m in (-2**31,2**31-1):
            with self.assertRaises(ValueError):self.mathieu.mathieu_a(m,1.)
        values=np.full(2,99.);derivatives=np.full(2,99.)
        invalid=self.mathieu.mathieu_cem_array([1,2],[1.,1e300],[30.,30.],out={'value':values,'derivative':derivatives})
        self.assertEqual(invalid.status,1)
        np.testing.assert_array_equal(values,99);np.testing.assert_array_equal(derivatives,99)
        with self.assertRaises(ValueError):self.mathieu.mathieu_a_array([1],[1.,2.])
        x=np.array([.2,.3])
        with self.assertRaises(ValueError):self.kelvin.ber_array(x,out={'value':x})
        for bad in (np.empty(1),np.empty(2,dtype=np.float32)):
            with self.assertRaises((TypeError,ValueError)):self.kelvin.ber_array(x,out={'value':bad})
        out=np.empty(2);out.setflags(write=False)
        with self.assertRaises(ValueError):self.kelvin.ber_array(x,out={'value':out})
        complex_out={o:np.empty(2,dtype=complex) for o in ('be','ke','bep','kep')}
        got=self.kelvin.kelvin_array(x,out=complex_out)
        for o in complex_out:self.assertIs(got.outputs[o],complex_out[o])

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-kelvin-mathieu.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,ROOT/'test/test_kelvin_mathieu_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-kelvin-mathieu.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/kelvin_mathieu_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        for name in ('test_special_kelvin','test_special_mathieu','test_special_mathieu_radial'):
            lines=(ROOT/'test'/f'{name}.f90').read_text().splitlines(keepends=True)
            starts=[i for i,line in enumerate(lines) if re.match(r'\s*use scifort_special\b',line)]
            self.assertEqual(len(starts),1);start=finish=starts[0]
            while lines[finish].rstrip().endswith('&'):finish+=1
            source=''.join(lines[:start])+'use scifort_kinds, only: dp\nuse scifort_kelvin\nuse scifort_mathieu\n'+''.join(lines[finish+1:])
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
