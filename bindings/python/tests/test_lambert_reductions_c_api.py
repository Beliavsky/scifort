# SPDX-License-Identifier: MIT
"""Lambert/Wright functions and rank-one/rank-two reductions."""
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


class LambertReductionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        baseline=os.environ.get('SCIFORT_LAMBERT_REDUCTIONS_BASELINE')
        cls.handles=[]
        if baseline:
            if os.name!='nt': raise unittest.SkipTest('focused dependency DLL mode requires Windows')
            base=Path(baseline).resolve()
            meta=json.loads((base/'build.json').read_text())
            cls.compiler=meta['compiler_path']
            checked='-fcheck=all' in meta['flags']
            cls.folder=ROOT/'build'/('lambert-reductions-checked' if checked else 'lambert-reductions-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags=['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags+=['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            sources=['src/special/'+n+'.f90' for n in (
                'lambert_w','reductions_low')]
            groups=['lambert_values','real_reductions','complex_reductions']
            sources+=['src/c_api/'+x+'_bridge.f90' for x in groups]
            sources+=['src/c_api/generated/'+x+'_generated.f90' for x in groups]
            cls.path=cls.folder/'lambert-reductions.dll'
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.includes,cls.links=[cls.folder,base],[cls.path,base/'scifort.dll']
            cls.directories=[cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            if not shutil.which(os.environ.get('FC','gfortran')):raise unittest.SkipTest('compiler required')
            cls.path,meta=build(os.environ.get('FC','gfortran'),checked=os.environ.get('SCIFORT_LAMBERT_REDUCTIONS_CHECKED','1')!='0')
            cls.compiler=meta['compiler_path']
            cls.flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder=cls.path.parent/'lambert-reductions-test-clients';cls.folder.mkdir(exist_ok=True)
            cls.includes,cls.links=[cls.path.parent,cls.folder],[cls.path]
            cls.directories=[cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name=='nt':cls.handles=[os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path))
        module=_generated
        focused=os.environ.get('SCIFORT_LAMBERT_REDUCTIONS_PYTHON')
        if focused:
            package=types.ModuleType('_scifort_lambert_reductions_focus')
            package.__path__=[str(Path(focused).parent)]
            sys.modules[package.__name__]=package
            spec=importlib.util.spec_from_file_location(package.__name__+'._generated',focused)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for name in ['Lambert_values','Real_reductions','Complex_reductions']:
                if hasattr(_generated,name):assert getattr(module,name)._specs==getattr(_generated,name)._specs
        cls.lambert=module.Lambert_values(cls.library)
        cls.real=module.Real_reductions(cls.library)
        cls.complex=module.Complex_reductions(cls.library)
        cls.environment=dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+os.pathsep+os.environ.get('PATH',''))

    def test_lambert_branches_residuals_tolerance_and_scalar_bulk(self):
        z=np.array([.5+.25j,-.1+.05j,2-1j])
        for k in (-3,-1,0,1,3):
            result=self.lambert.lambertw_array(z,k)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],special.lambertw(z,k),rtol=4e-13,atol=4e-14)
            np.testing.assert_allclose(result.outputs['value']*np.exp(result.outputs['value']),z,rtol=5e-13,atol=2e-14)
            for i,point in enumerate(z):
                np.testing.assert_equal(self.lambert.lambertw([point],k).outputs['value'][0],result.outputs['value'][i])
        self.assertEqual(self.lambert.lambertw([0.]).outputs['value'][0],0j)
        self.assertTrue(np.isneginf(self.lambert.lambertw([0.],-1).outputs['value'][0].real))
        for k in (-1,0):
            point=-1/np.e+1e-6
            value=self.lambert.lambertw([point],k).outputs['value'][0]
            np.testing.assert_allclose(value*np.exp(value),point,rtol=3e-14,atol=3e-15)
        for tol in (0.,-1.,np.nan,np.inf):
            result=self.lambert.lambertw([1.],tol=tol)
            self.assertEqual(result.status,0);self.assertTrue(np.isnan(result.outputs['value'][0].real))
        for k in (True,1.5,2**40):
            with self.assertRaises((TypeError,ValueError,OverflowError)):self.lambert.lambertw([1.],k)

    def test_wright_omega_unwinding_real_complex_and_endpoints(self):
        z=np.array([0j,3+4j,-2-4j,2+8j,1000+2j])
        value=self.lambert.wrightomega_array(z).outputs['value']
        np.testing.assert_allclose(value,special.wrightomega(z),rtol=5e-13,atol=3e-14)
        for i,point in enumerate(z):
            np.testing.assert_equal(self.lambert.wrightomega([point]).outputs['value'][0],value[i])
        x=np.array([-1000.,-5.,0.,5.,1000.])
        result=self.lambert.wrightomega_real_array(x)
        self.assertEqual(result.status,0)
        np.testing.assert_allclose(result.outputs['value'],special.wrightomega(x),rtol=5e-13,atol=0.)
        np.testing.assert_allclose(self.lambert.wrightomega_array(x).outputs['value'].real,result.outputs['value'],rtol=0,atol=0)
        for i,point in enumerate(x):
            np.testing.assert_equal(self.lambert.wrightomega_real(point).outputs['value'],result.outputs['value'][i])
        self.assertEqual(self.lambert.wrightomega_real(-np.inf).outputs['value'],0.)
        self.assertTrue(np.isposinf(self.lambert.wrightomega_real(np.inf).outputs['value']))
        self.assertTrue(np.isnan(self.lambert.wrightomega([complex(0,np.inf)]).outputs['value'][0].real))

    def test_real_reduction_axes_weights_signs_and_cancellation(self):
        x=np.array([[1000.,999.,995.],[998.,997.,996.]])
        b=np.array([[1.,-.5,2.],[2.,1.,-.25]])
        cases=[('1d',x.ravel(),b.ravel(),None),('2d_all',x,b,None),
               ('2d_columns',x,b,0),('2d_rows',x,b,1)]
        for suffix,data,weights,axis in cases:
            for weighted in (0,1):
                ref=weights if weighted else None
                result=getattr(self.real,'logsumexp_'+suffix)(data,weights,weighted)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],np.atleast_1d(special.logsumexp(data,b=ref,axis=axis)),rtol=3e-14)
                result=getattr(self.real,'logsumexp_signed_'+suffix)(data,weights,weighted)
                expected=special.logsumexp(data,b=ref,axis=axis,return_sign=True)
                for key,value in zip(('logabs','sign_value'),expected):
                    np.testing.assert_allclose(result.outputs[key],np.atleast_1d(value),rtol=3e-14,atol=0.)
        for weights,expected in (([1.,-1.],0.),([-2.,1.],-1.)):
            result=self.real.logsumexp_signed_1d([1000.,1000.],weights,1)
            self.assertEqual(result.outputs['sign_value'][0],expected)
            if expected==0:self.assertTrue(np.isneginf(result.outputs['logabs'][0]))
            self.assertTrue(np.isnan(self.real.logsumexp_1d([1000.,1000.],[-2.,1.],1).outputs['value'][0]))

    def test_complex_reduction_axes_weights_phases_and_real_weights(self):
        x=np.array([[1000+.2j,999-.3j,995+.7j],[998-.1j,997+.5j,996-.2j]])
        b=np.array([[1+.1j,-.5+.2j,2-.3j],[2-.5j,1+.3j,-.25+.1j]])
        for suffix,data,weights,axis in [('1d',x.ravel(),b.ravel(),None),('2d_all',x,b,None),
                                       ('2d_columns',x,b,0),('2d_rows',x,b,1)]:
            for weighted in (0,1):
                ref=weights if weighted else None
                result=getattr(self.complex,'logsumexp_'+suffix)(data,weights,weighted)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],np.atleast_1d(special.logsumexp(data,b=ref,axis=axis)),rtol=4e-14,atol=3e-14)
                result=getattr(self.complex,'logsumexp_signed_'+suffix)(data,weights,weighted)
                expected=special.logsumexp(data,b=ref,axis=axis,return_sign=True)
                for key,value in zip(('logabs','sign_value'),expected):
                    np.testing.assert_allclose(result.outputs[key],np.atleast_1d(value),rtol=4e-14,atol=3e-14)
                np.testing.assert_allclose(abs(result.outputs['sign_value']),1.,rtol=3e-14)
        result=self.complex.logsumexp_signed_1d([1000+0j,1000+0j],[1.,-1.],1)
        self.assertEqual(result.outputs['sign_value'][0],0j)
        self.assertTrue(np.isneginf(result.outputs['logabs'][0]))

    def test_softmax_log_softmax_normalization_and_matrix_axes(self):
        real=np.array([[1000.,999.,998.],[995.,994.,993.]])
        for group,data in ((self.real,real),(self.complex,real+np.array([[.2j,-.3j,.4j],[.5j,-.1j,.2j]]))):
            for method in ('softmax','log_softmax'):
                result=getattr(group,method+'_1d')(data.ravel())
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['value'],getattr(special,method)(data.ravel()),rtol=8e-14,atol=3e-14)
                for raw_axis,axis in ((0,None),(1,0),(2,1)):
                    result=getattr(group,method+'_2d')(data,raw_axis)
                    self.assertEqual(result.status,0)
                    expected=getattr(special,method)(data,axis=axis)
                    np.testing.assert_allclose(result.outputs['value'],expected,rtol=8e-14,atol=3e-14)
                    values=np.exp(result.outputs['value']) if method=='log_softmax' else result.outputs['value']
                    np.testing.assert_allclose(values.sum(axis=axis),1.,rtol=8e-14,atol=3e-14)

    def test_empty_inputs_masks_nan_infinity_and_ignored_weights(self):
        for group in (self.real,self.complex):
            for method in ('softmax','log_softmax'):
                result=getattr(group,method+'_1d')([])
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,(0,))
                result=getattr(group,method+'_2d')(np.empty((0,3)))
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,(0,3))
            for suffix,x,axis_shape in (('1d',np.empty(0),(1,)),('2d_all',np.empty((0,3)),(1,)),
                                        ('2d_columns',np.empty((0,3)),(3,)),('2d_rows',np.empty((0,3)),(0,))):
                result=getattr(group,'logsumexp_signed_'+suffix)(x,np.ones_like(x),1)
                self.assertEqual(result.status,0)
                self.assertEqual(result.outputs['logabs'].shape,axis_shape)
                self.assertTrue(np.all(np.isneginf(result.outputs['logabs'])))
                np.testing.assert_array_equal(result.outputs['sign_value'],0.)
            masked=group.logsumexp_1d([np.nan,1.],[0.,1.],1)
            np.testing.assert_allclose(masked.outputs['value'],1.,rtol=0,atol=0)
            ignored=group.logsumexp_1d([1.,2.],[np.nan,np.nan],0)
            np.testing.assert_allclose(ignored.outputs['value'],special.logsumexp([1.,2.]),rtol=3e-15)
        result=self.real.logsumexp_signed_1d([np.inf,np.inf],[1.,-1.],1)
        self.assertTrue(np.isnan(result.outputs['logabs'][0]));self.assertTrue(np.isnan(result.outputs['sign_value'][0]))

    def test_caller_buffers_output_validation_and_invalid_options(self):
        x=np.array([[1.,2.,3.],[4.,5.,6.]])
        out=np.empty_like(x,order='F')
        result=self.real.softmax_2d(x,2,out={'value':out});self.assertIs(result.outputs['value'],out)
        with self.assertRaises(ValueError):self.real.softmax_2d(x,out={'value':x})
        with self.assertRaises(ValueError):self.real.logsumexp_2d_all(x,np.ones((1,3)))
        with self.assertRaises(TypeError):self.real.softmax_2d(x,out={'value':np.empty(x.shape,dtype=np.float32,order='F')})
        for group,dtype in ((self.real,float),(self.complex,complex)):
            for option in (-1,3):
                sentinel=np.full((2,3),91,dtype=dtype,order='F')
                bad=group.softmax_2d(x,option,out={'value':sentinel})
                self.assertEqual(bad.status,1);np.testing.assert_array_equal(sentinel,91)
            logabs=np.full(2,91.);sign=np.full(2,92.,dtype=dtype)
            bad=group.logsumexp_signed_1d([1.,2.],[1.,1.],one=2,out={'logabs':logabs,'sign_value':sign})
            self.assertEqual(bad.status,3)
            np.testing.assert_array_equal(logabs,91.);np.testing.assert_array_equal(sign,92.)
            bad=group.logsumexp_signed_1d([1.,2.],[1.,1.],has_b=2)
            self.assertEqual(bad.status,1)
        self.assertEqual(self.lambert.lambertw([1.,2.]).status,1)
        with self.assertRaises(ValueError):self.real.logsumexp_signed_1d([1.,2.],[1.,1.],out={'logabs':out[0,:]})

    def test_fortran_c_cpp_clients_and_native_regressions(self):
        includes=[x for p in self.includes for x in ('-I',str(p))]
        exe=self.folder/'native-lambert-reductions.exe'
        run([self.compiler,*self.flags,*includes,'-J',self.folder,
             ROOT/'test/test_lambert_reductions_c_api.f90',*self.links,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver=Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            exe=self.folder/(compiler.replace('+','p')+'-lambert-reductions.exe')
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/lambert_reductions_c_client.c',self.path,'-lm','-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))
        shim=self.folder/'compat.f90'
        shim.write_text('module lambert_reductions_test_compat\nuse scifort_kinds, only: dp\n'
                        'use scifort_lambert_w\nuse scifort_special_reductions_low\nimplicit none\nend module\n')
        for suffix in ('lambert_w','reductions_complex','reductions_broadcast','reductions_expand'):
            name='test_special_'+suffix
            source=(ROOT/'test'/f'{name}.f90').read_text()
            source=source.replace('use scifort_special,','use lambert_reductions_test_compat,')
            source=source.replace('use scifort_special_reductions,','use scifort_special_reductions_low,')
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            run([self.compiler,*self.flags,*includes,'-J',self.folder,shim,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
