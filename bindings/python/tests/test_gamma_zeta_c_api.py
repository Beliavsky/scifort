# SPDX-License-Identifier: MIT
"""Complex gamma, digamma and zeta interfaces with real-ABI regression checks."""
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


class GammaZetaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_GAMMA_ZETA_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('gamma-zeta-checked' if checked else 'gamma-zeta-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'gamma_family','complex_digamma','complex_zeta','zeta','gamma_combinatorics','spence',
                'factorials','bessel_classic','bessel_jy','bessel_order','hypergeometric')]
            groups=['complex_gamma_values','complex_digamma_values','complex_zeta_values']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            sources+=['src/c_api/distribution_special_bridge.f90',
                      'src/c_api/generated/distribution_special_generated.f90']
            cls.path=cls.folder/'gamma-zeta.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_GAMMA_ZETA_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'gamma-zeta-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_GAMMA_ZETA_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_gamma_zeta_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Complex_gamma_values','Complex_digamma_values','Complex_zeta_values']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.gamma=module.Complex_gamma_values(cls.library)
        cls.digamma=module.Complex_digamma_values(cls.library)
        cls.zeta=module.Complex_zeta_values(cls.library)
        cls.real=_generated.Special(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_complex_gamma_references_scalar_bulk_and_identities(self):
        z=np.array([2.5+1j,-3.2+.7j,-.5-.25j,10+2j,100+200j])
        for name in ('gamma','loggamma','rgamma'):
            result=getattr(self.gamma,name+'_array')(z)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],getattr(special,name)(z),rtol=4e-13,atol=2e-14)
            for i,point in enumerate(z):
                np.testing.assert_equal(getattr(self.gamma,name)([point]).outputs['value'][0],result.outputs['value'][i])
        z=z[:3];g=self.gamma.gamma_array(z).outputs['value']
        np.testing.assert_allclose(g*self.gamma.rgamma_array(z).outputs['value'],1.,rtol=4e-14,atol=2e-14)
        np.testing.assert_allclose(self.gamma.gamma_array(z+1).outputs['value'],z*g,rtol=5e-14,atol=3e-14)
        np.testing.assert_allclose(np.exp(self.gamma.loggamma_array(z).outputs['value']),g,rtol=5e-14,atol=3e-14)
        for name in ('gamma','loggamma','rgamma'):
            fn=getattr(self.gamma,name+'_array')
            np.testing.assert_allclose(fn(z.conj()).outputs['value'],fn(z).outputs['value'].conj(),rtol=4e-14,atol=3e-14)

    def test_gamma_branches_signed_zero_poles_and_limits(self):
        cut=np.array([complex(-3.2,0.),complex(-3.2,-0.)])
        values=self.gamma.loggamma_array(cut).outputs['value']
        np.testing.assert_allclose(values.real,-.37243213612996806,rtol=0,atol=8e-15)
        np.testing.assert_equal(values.imag,[-4*np.pi,4*np.pi])
        axis=np.array([complex(2.,0.),complex(2.,-0.)])
        for name in ('gamma','loggamma','rgamma'):
            result=getattr(self.gamma,name+'_array')(axis)
            np.testing.assert_array_equal(np.signbit(result.outputs['value'].imag),[False,True])
            for pole in (0.,-1.,-2.):
                value=getattr(self.gamma,name)([complex(pole,-0.)]).outputs['value'][0]
                if name=='rgamma':
                    self.assertEqual(value,0j);self.assertTrue(np.signbit(value.imag))
                else:self.assertTrue(np.isnan(value.real) and np.isnan(value.imag))
        value=self.gamma.gamma([200+1j]).outputs['value'][0]
        self.assertTrue(np.isposinf(value.real));self.assertTrue(np.isneginf(value.imag))
        value=self.gamma.rgamma([-200+1j]).outputs['value'][0]
        self.assertTrue(np.isneginf(value.real));self.assertTrue(np.isposinf(value.imag))
        for name in ('gamma','loggamma','rgamma'):
            for z in (complex(np.nan,0),complex(0,np.nan),complex(np.inf,1)):
                result=getattr(self.gamma,name)([z]);self.assertEqual(result.status,0)
                self.assertTrue(np.isnan(result.outputs['value'][0].real))
        self.assertEqual(self.gamma.rgamma([complex(-np.inf,-0.)]).outputs['value'][0],0j)
        self.assertTrue(np.isnan(self.gamma.gamma([complex(np.inf,0.)]).outputs['value'][0].real))

    def test_digamma_psi_references_recurrence_reflection_and_derivative(self):
        z=np.array([3+4j,-2.75+.625j,.5+.5j,100-20j])
        for name in ('digamma','psi'):
            result=getattr(self.digamma,name+'_array')(z)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],special.digamma(z),rtol=3e-13,atol=4e-14)
            for i,point in enumerate(z):
                np.testing.assert_equal(getattr(self.digamma,name)([point]).outputs['value'][0],result.outputs['value'][i])
        fn=lambda w:self.digamma.digamma_array(w).outputs['value']
        np.testing.assert_array_equal(fn(z),self.digamma.psi_array(z).outputs['value'])
        np.testing.assert_allclose(fn(z+1),fn(z)+1/z,rtol=4e-14,atol=3e-14)
        np.testing.assert_allclose(fn(1-z)-fn(z),np.pi/np.tan(np.pi*z),rtol=5e-14,atol=3e-14)
        point=np.array([2.5+.75j]);h=1e-5
        derivative=(self.gamma.loggamma_array(point+h).outputs['value']-
                    self.gamma.loggamma_array(point-h).outputs['value'])/(2*h)
        np.testing.assert_allclose(derivative,fn(point),rtol=7e-10,atol=1e-10)
        for name in ('digamma','psi'):
            for pole in (0.,-1.,-20.):
                value=getattr(self.digamma,name)([complex(pole,0)]).outputs['value'][0]
                self.assertTrue(np.isnan(value.real) and np.isnan(value.imag))
            axis=getattr(self.digamma,name+'_array')([complex(2.,0.),complex(2.,-0.)]).outputs['value']
            np.testing.assert_array_equal(np.signbit(axis.imag),[False,True])
        value=fn([complex(0,np.inf)])[0]
        self.assertTrue(np.isposinf(value.real));self.assertEqual(value.imag,np.pi/2)

    def test_zeta_native_references_functional_equation_and_poles(self):
        # Independent references already stored in the native regression.
        z=np.array([2+3j,-2+1j,.5+14j,-20+10j,.5+1000j])
        expected=np.array([.79802198514627572062-.11374430805293850022j,
                           .02919559324346427876-.01778710697084208175j,
                           .02224114260999358925-.10325812326645005790j,
                           -9609819.6252705349031+24850620.200734894776j,
                           .35633436719439605507+.93199783123299366512j])
        result=self.zeta.zeta_array(z);self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'],expected,rtol=4e-12,atol=3e-14)
        for i,point in enumerate(z):
            np.testing.assert_equal(self.zeta.zeta([point]).outputs['value'][0],result.outputs['value'][i])
        np.testing.assert_allclose(self.zeta.zeta_array(z.conj()).outputs['value'],result.outputs['value'].conj(),rtol=3e-13)
        s=-3.2+4.5j
        factor=2*np.exp((s-1)*np.log(2*np.pi))*np.sin(np.pi*s/2)*np.exp(self.gamma.loggamma([1-s]).outputs['value'][0])
        np.testing.assert_allclose(self.zeta.zeta([s]).outputs['value'][0],factor*self.zeta.zeta([1-s]).outputs['value'][0],rtol=5e-13)
        for y in (1e-10,1e-100,1e-300):
            np.testing.assert_allclose(1j*y*self.zeta.zeta([complex(1,y)]).outputs['value'][0],1,rtol=8e-11,atol=8e-11)
        root=self.zeta.zeta([.5+14.134725141734695j]).outputs['value'][0]
        self.assertLess(abs(root),3e-14)
        for point in (complex(10001,1),complex(.5,100001),complex(np.inf,1),
                      complex(0,np.nan),complex(-1000,1),complex(1,1e-310)):
            result=self.zeta.zeta([point]);self.assertEqual(result.status,0)
            self.assertTrue(np.isnan(result.outputs['value'][0].real))
        axis=self.zeta.zeta_array([complex(-2,-0.),complex(1,-0.),complex(np.inf,0.)]).outputs['value']
        self.assertEqual(axis[0],0j);self.assertTrue(np.signbit(axis[0].imag))
        self.assertTrue(np.isposinf(axis[1].real));self.assertTrue(np.signbit(axis[1].imag))
        self.assertEqual(axis[2],1+0j)

    def test_existing_real_scalar_vector_and_elementwise_c_paths(self):
        cases={'gamma':(2.5,),'gammasgn':(-.4,),'loggamma':(2.5,),'multigammaln':(3.5,3.),
               'rgamma':(2.5,),'beta':(2.5,3.5),'binom':(5.5,2.1),'poch':(2.5,1.2),
               'polygamma':(2.,1.3),'riemann_zeta':(2.5,),'zeta':(2.5,1.3),
               'zetac':(50.,),'hurwitz_zeta':(2.5,1.3),'hurwitz_zeta_derivative':(2.5,1.3)}
        pointer=C.POINTER(C.c_double)
        for name,args in cases.items():
            if name=='hurwitz_zeta_derivative':expected=-.47957898956572315
            elif name=='riemann_zeta':expected=special.zeta(args[0])
            elif name=='hurwitz_zeta':expected=special.zeta(*args)
            elif name=='polygamma':expected=special.polygamma(int(args[0]),args[1])
            elif name=='multigammaln':expected=special.multigammaln(args[0],int(args[1]))
            else:expected=getattr(special,name)(*args)
            with self.subTest(name=name):
                scalar=getattr(self.library,'scifort_'+name+'_f64')
                scalar.argtypes=[C.c_double]*len(args);scalar.restype=C.c_double
                np.testing.assert_allclose(scalar(*args),expected,rtol=5e-13,atol=3e-14)
                arrays=[np.full(3,a,dtype=np.float64) for a in args];output=np.empty(3)
                arrays[0][1:]+=1 if name=='polygamma' else .01
                want=np.array([scalar(*row) for row in zip(*arrays)])
                for paired in (False,True):
                    symbol='scifort_'+name+('_elementwise_f64' if paired else '_vec_f64')
                    signature=[C.c_size_t,pointer]+([pointer]*(len(args)-1) if paired else [C.c_double]*(len(args)-1))+[pointer,C.POINTER(C.c_int)]
                    fn=C.CFUNCTYPE(None,*signature)((symbol,self.library))
                    status=C.c_int(-1)
                    inputs=[a.ctypes.data_as(pointer) for a in arrays] if paired else [arrays[0].ctypes.data_as(pointer),*args[1:]]
                    fn(3,*inputs,output.ctypes.data_as(pointer),C.byref(status))
                    self.assertEqual(status.value,0);np.testing.assert_array_equal(output,want)
                np.testing.assert_allclose(getattr(self.real,name)(*args),expected,rtol=5e-13,atol=3e-14)
        for n in (1,2,5,10):
            x=np.array([.1,.5,1.2,2.5,10.])
            np.testing.assert_allclose(self.real.polygamma(n,x),special.polygamma(n,x),rtol=5e-13)
        for bad in (1.5,np.nan,np.inf,1e100,2147483647.):
            self.assertTrue(np.isnan(self.real.polygamma(bad,1.)))
            self.assertTrue(np.isnan(self.real.multigammaln(1.,bad)))

    def test_real_complex_agreement_and_beta_cancellation(self):
        x=np.array([.1,.5,1.2,2.5,10.])
        for name in ('gamma','loggamma','rgamma'):
            np.testing.assert_equal(getattr(self.gamma,name+'_array')(x).outputs['value'].real,getattr(self.real,name)(x))
        np.testing.assert_equal(self.digamma.digamma_array(x).outputs['value'].real,self.real.digamma(x))
        np.testing.assert_equal(self.zeta.zeta_array(x).outputs['value'].real,self.real.riemann_zeta(x))
        np.testing.assert_allclose(self.real.beta(x,2.5),self.real.beta(2.5,x),rtol=4e-15)
        np.testing.assert_allclose(self.real.poch(x,1.),x,rtol=4e-15)
        # Exact cancellation regressions retain the native mathematical result.
        self.assertEqual(self.real.beta(-2.,1.),-.5)
        self.assertEqual(self.real.poch(3.,-1.),.5)
        self.assertTrue(np.isnan(self.real.binom(-2.,1.)))

    def test_empty_shapes_buffers_and_gamma_range_guards(self):
        for group,names in ((self.gamma,('gamma','loggamma','rgamma')),
                            (self.digamma,('digamma','psi')),(self.zeta,('zeta',))):
            for name in names:
                empty=getattr(group,name+'_array')([])
                self.assertEqual(empty.status,0);self.assertEqual(empty.outputs['value'].shape,(0,))
                point=np.array([.5+.25j]);out=np.empty(1,dtype=complex)
                result=getattr(group,name)(point,out={'value':out})
                self.assertIs(result.outputs['value'],out)
                with self.assertRaises(ValueError):getattr(group,name)(point,out={'value':point})
                with self.assertRaises(TypeError):getattr(group,name)(point,out={'value':np.empty(1,dtype=np.complex64)})
        z=np.array([.5+.25j,1+.5j]);sentinel=np.full(2,91+92j)
        self.assertEqual(self.gamma.gamma(z,out={'value':sentinel}).status,1)
        np.testing.assert_equal(sentinel,91+92j)
        readonly=np.empty(2,dtype=complex);readonly.flags.writeable=False
        with self.assertRaises(ValueError):self.gamma.gamma_array(z,out={'value':readonly})
        with self.assertRaises(ValueError):self.gamma.gamma_array(z,out={'value':np.empty(1,dtype=complex)})
        for name in ('gamma','loggamma','rgamma'):
            for point in (1e100+1j,-1e100+1j,1000001+1j):
                result=getattr(self.gamma,name+'_array')([.5+.25j,point],out={'value':sentinel})
                self.assertEqual(result.status,1);np.testing.assert_equal(sentinel,91+92j)
            # A huge exact-real input bypasses the native integer-shift helper.
            self.assertEqual(getattr(self.gamma,name)([complex(1e10,0)]).status,0)
            for point in (1000000+1j,-1000000+1j):
                self.assertEqual(getattr(self.gamma,name)([point]).status,0)

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-gamma-zeta.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_gamma_zeta_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-gamma-zeta.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/gamma_zeta_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        shim=self.folder/'compat.f90'
        shim.write_text('''module gamma_zeta_test_compat
use scifort_gamma_family
use scifort_gamma_combinatorics
use scifort_zeta
use scifort_spence
use scifort_complex_digamma
use scifort_special_elementary, only: digamma_real=>digamma,psi_real=>psi,betaln,gammaln
implicit none
interface digamma
procedure :: digamma_real,digamma_complex
end interface
interface psi
procedure :: psi_real,psi_complex
end interface
end module
''')
        for suffix in ('complex_gamma','complex_digamma','complex_zeta','gamma_family','gamma_combinatorics','zeta_spence'):
            name='test_special_'+suffix
            source=(ROOT/'test'/f'{name}.f90').read_text().replace('use scifort_special,','use gamma_zeta_test_compat,')
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,shim,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
