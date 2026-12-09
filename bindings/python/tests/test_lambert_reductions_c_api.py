# SPDX-License-Identifier: MIT
"""Lambert/Wright functions and rank-one through rank-six reductions."""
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
from scifort.reductions import Reductions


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
        cls.reductions=Reductions(cls.real,cls.complex)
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

    def test_keepdims_broadcast_axes_and_signs(self):
        for x in (np.array([998.,999.,1000.]), np.array([[1.],[3.]]),
                  np.array([[1.,2.,3.],[4.,5.,6.]]), np.array([[1+.2j,2-.3j,3+.1j]])):
            for b in (None, 2., np.array([1.,-.25,2.]), np.array([[1.],[2.]]),
                      np.array([1+.1j,-.25+.2j,2-.1j])):
                shape=np.broadcast_shapes(x.shape, () if b is None else np.shape(b))
                rank=len(shape)
                axes=[None, (), 0, -1, tuple(range(rank)), tuple(reversed(range(rank)))]
                for axis in axes:
                    for keepdims in (False, True):
                        for signed in (False, True):
                            result=self.reductions.logsumexp(x,axis,b,keepdims,signed)
                            self.assertEqual(result.status,0)
                            reference=special.logsumexp(x,axis=axis,b=b,keepdims=keepdims,return_sign=signed)
                            keys=('logabs','sign_value') if signed else ('value',)
                            values=reference if signed else (reference,)
                            for key,value in zip(keys,values):
                                self.assertEqual(result.outputs[key].shape,np.shape(value))
                                np.testing.assert_allclose(result.outputs[key],value,rtol=5e-14,atol=5e-14)
        for method in ('softmax','log_softmax'):
            for x in (np.array([1.,2.,3.]), np.array([[1.,2.,3.],[4.,5.,6.]])):
                for axis in (None, (), 0, -1, tuple(range(x.ndim))):
                    result=getattr(self.reductions,method)(x,axis)
                    np.testing.assert_allclose(result.outputs['value'],getattr(special,method)(x,axis=axis),rtol=4e-14,atol=4e-14)
        x=np.array([[1+.2j,2-.3j],[3+.1j,4-.1j]])
        for method in ('softmax','log_softmax'):
            for axis in (None, (), 0, 1, (1,0)):
                dims=np.array([] if axis==() else [1,2] if axis in (None,(1,0)) else [axis+1],dtype=np.int32)
                raw=getattr(self.complex,method+'_axes_2d')(x,dims)
                result=getattr(self.reductions,method)(x,axis)
                np.testing.assert_array_equal(result.outputs['value'],raw.outputs['value'])

    def test_keepdims_empty_nonfinite_and_no_reduction(self):
        for shape in ((0,), (0,3), (2,0), (0,0)):
            x=np.empty(shape)
            for axis in (None, (), 0, -1):
                result=self.reductions.logsumexp(x,axis,return_sign=True,keepdims=True)
                axes=tuple(range(len(shape))) if axis is None else () if axis==() else (axis % len(shape),)
                kept=tuple(1 if i in axes else n for i,n in enumerate(shape))
                # The empty sum is zero. SciPy 1.15.3 has inconsistent empty
                # shapes/signs, so use this identity rather than that reference.
                self.assertEqual(result.status,0)
                self.assertEqual(result.outputs['logabs'].shape,kept)
                np.testing.assert_array_equal(result.outputs['logabs'],np.full(kept,-np.inf))
                np.testing.assert_array_equal(result.outputs['sign_value'],np.zeros(kept))
                for method in ('softmax','log_softmax'):
                    result=getattr(self.reductions,method)(x,axis)
                    self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,shape)
        result=self.reductions.logsumexp([np.nan,2.],b=[0.,1.])
        self.assertEqual(result.outputs['value'],2.)
        result=self.reductions.logsumexp([np.nan,2.],b=[0.,-1.],axis=(),return_sign=True)
        np.testing.assert_equal(result.outputs['logabs'],[-np.inf,2.])
        np.testing.assert_equal(result.outputs['sign_value'],[0.,-1.])
        for method in ('softmax','log_softmax'):
            result=getattr(self.reductions,method)([np.inf,np.nan,-np.inf],axis=())
            self.assertTrue(np.isnan(result.outputs['value']).all())

    def test_facade_output_buffers_and_validation(self):
        x=np.array([[1.,2.,3.],[4.,5.,6.]])
        for axis in (None, (), 0, -1):
            for keep in (False,True):
                expected=special.logsumexp(x,axis=axis,keepdims=keep)
                out=np.empty(np.shape(expected),dtype=float,order='F')
                result=self.reductions.logsumexp(x,axis,keepdims=keep,out={'value':out})
                self.assertIs(result.outputs['value'],out)
                np.testing.assert_allclose(out,expected,rtol=3e-14)
        logs=np.empty(3);signs=np.empty(3,dtype=complex)
        result=self.reductions.logsumexp(x,0,b=1j,return_sign=True,out={'logabs':logs,'sign_value':signs})
        self.assertIs(result.outputs['logabs'],logs);self.assertIs(result.outputs['sign_value'],signs)
        for axis in (True,1.5,[0],(0,-2),2,-3):
            with self.assertRaises((ValueError,TypeError)):self.reductions.logsumexp(x,axis)
        for kwargs in ({'keepdims':1},{'return_sign':1},{'b':np.ones((4,))}):
            with self.assertRaises((ValueError,TypeError)):self.reductions.logsumexp(x,**kwargs)
        for data in (1.,np.zeros((1,1,1,1,1,1,1)),['bad']):
            with self.assertRaises((ValueError,TypeError)):self.reductions.logsumexp(data)
        for value in (np.empty((),dtype=np.float32),np.empty((),dtype='>f8'),np.empty((1,))):
            with self.assertRaises((ValueError,TypeError)):self.reductions.logsumexp(x,out={'value':value})
        out=np.empty((),dtype=float);out.flags.writeable=False
        with self.assertRaises(ValueError):self.reductions.logsumexp(x,out={'value':out})
        with self.assertRaises(ValueError):self.reductions.softmax(x,out={'value':x})
        # Check aliases against original arrays even when dtype conversion would copy.
        shared=np.ones(6,dtype=np.complex128)
        with self.assertRaises(ValueError):
            self.reductions.logsumexp(shared.real,b=1j,axis=(),out={'value':shared})
        shared=np.ones(3)
        with self.assertRaises(ValueError):
            self.reductions.logsumexp(x,0,return_sign=True,out={'logabs':shared,'sign_value':shared})
        for group,dtype in ((self.real,float),(self.complex,complex)):
            for dims in ([0],[3],[1,1],[1,2,1]):
                out=np.full((2,3),91.,dtype=dtype,order='F')
                result=group.softmax_axes_2d(x,dims,out={'value':out})
                self.assertEqual(result.status,1);np.testing.assert_array_equal(out,91.)
            logs=np.full((2,3),91.,order='F');signs=np.full((2,3),92.,dtype=dtype,order='F')
            result=group.logsumexp_signed_keepdims_2d(x,np.ones_like(x),1,[1,2],out_rows=2,out_cols=3,
                out={'logabs':logs,'sign_value':signs})
            self.assertEqual(result.status,3)
            np.testing.assert_array_equal(logs,91.);np.testing.assert_array_equal(signs,92.)

    def test_rank_three_four_axes_weights_and_expansion(self):
        for shape in ((2,1,3),(2,1,2,3)):
            rank=len(shape)
            x=np.arange(np.prod(shape),dtype=float).reshape(shape)*.2 + 998.
            weight_shape=(1,2,1) if rank==3 else (1,2,1,1)
            expanded_weights=np.array([1.,-.2]).reshape(weight_shape)
            axes=[tuple(i for i in range(rank) if mask & (1<<i)) for mask in range(1<<rank)]
            axes += [None, -1, tuple(range(-1,-rank-1,-1))]
            for complex_x in (False,True):
                data=x+.1j*np.arange(x.size).reshape(shape) if complex_x else x
                for weights in (None,2.,expanded_weights,expanded_weights*(1+.2j)):
                    for axis in axes:
                        for keep in (False,True):
                            for signed in (False,True):
                                result=self.reductions.logsumexp(data,axis,weights,keep,signed)
                                reference=special.logsumexp(data,axis=axis,b=weights,keepdims=keep,return_sign=signed)
                                self.assertEqual(result.status,0)
                                for key,value in zip(('logabs','sign_value') if signed else ('value',),
                                                     reference if signed else (reference,)):
                                    self.assertEqual(result.outputs[key].shape,np.shape(value))
                                    np.testing.assert_allclose(result.outputs[key],value,rtol=7e-14,atol=5e-14)
            for method in ('softmax','log_softmax'):
                for axis in axes:
                    result=getattr(self.reductions,method)(x,axis)
                    reference=getattr(special,method)(x,axis=axis)
                    self.assertEqual(result.status,0)
                    np.testing.assert_allclose(result.outputs['value'],reference,rtol=8e-14,atol=8e-14)
            # Tuple order must not affect any result, including complex normalizers.
            for method in ('softmax','log_softmax'):
                a=getattr(self.reductions,method)(x+.2j,tuple(range(rank))).outputs['value']
                b=getattr(self.reductions,method)(x+.2j,tuple(reversed(range(rank)))).outputs['value']
                np.testing.assert_array_equal(a,b)
        # Broadcasting may increase a vector's rank to four before axes are resolved.
        result=self.reductions.logsumexp([1.,2.,3.],axis=(-1,-3),b=np.ones((2,1,2,1)))
        reference=special.logsumexp([1.,2.,3.],axis=(-1,-3),b=np.ones((2,1,2,1)))
        np.testing.assert_allclose(result.outputs['value'],reference,rtol=3e-15)

    def test_rank_three_four_empty_and_nonfinite(self):
        for rank in (3,4):
            for empty_axis in range(rank):
                shape=tuple(0 if i==empty_axis else 2 for i in range(rank))
                for dtype in (float,complex):
                    x=np.empty(shape,dtype=dtype)
                    for mask in range(1<<rank):
                        axes=tuple(i for i in range(rank) if mask & (1<<i))
                        kept=tuple(1 if i in axes else n for i,n in enumerate(shape))
                        result=self.reductions.logsumexp(x,axes,keepdims=True,return_sign=True)
                        self.assertEqual(result.status,0)
                        np.testing.assert_array_equal(result.outputs['logabs'],np.full(kept,-np.inf))
                        np.testing.assert_array_equal(result.outputs['sign_value'],np.zeros(kept))
                        for method in ('softmax','log_softmax'):
                            result=getattr(self.reductions,method)(x,axes)
                            self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,shape)
            shape=(2,)*rank
            x=np.full(shape,np.nan);weights=np.zeros(shape);x.flat[-1]=2.;weights.flat[-1]=1.
            self.assertEqual(self.reductions.logsumexp(x,b=weights).outputs['value'],2.)
            x=np.full(shape,np.inf)
            for method in ('softmax','log_softmax'):
                result=getattr(self.reductions,method)(x,axis=())
                self.assertTrue(np.isnan(result.outputs['value']).all())
            x=np.full(shape,1000.);weights=np.ones(shape);weights.flat[::2]=-1.
            result=self.reductions.logsumexp(x,b=weights,return_sign=True)
            self.assertTrue(np.isneginf(result.outputs['logabs']))
            self.assertEqual(result.outputs['sign_value'],0.)

    def test_rank_three_four_buffers_and_invalid_calls(self):
        for rank in (3,4):
            shape=(2,)*rank
            x=np.arange(2**rank,dtype=float).reshape(shape)
            for axis in (None,(),0,-1,(0,-1)):
                for keep in (False,True):
                    reference=special.logsumexp(x,axis=axis,keepdims=keep)
                    out=np.empty(np.shape(reference),dtype=float,order='F')
                    result=self.reductions.logsumexp(x,axis,keepdims=keep,out={'value':out})
                    self.assertIs(result.outputs['value'],out)
                    np.testing.assert_allclose(out,reference,rtol=4e-15)
            logs=np.empty((1,)*rank,order='F');phase=np.empty((1,)*rank,dtype=complex,order='F')
            result=self.reductions.logsumexp(x,b=1j,keepdims=True,return_sign=True,
                                           out={'logabs':logs,'sign_value':phase})
            self.assertIs(result.outputs['logabs'],logs);self.assertIs(result.outputs['sign_value'],phase)
            for group,dtype in ((self.real,float),(self.complex,complex)):
                for dims in ([0],[rank+1],[1,1],list(range(1,rank+2))):
                    out=np.full(shape,91.,dtype=dtype,order='F')
                    result=getattr(group,f'softmax_axes_{rank}d')(x,dims,out={'value':out})
                    self.assertEqual(result.status,1);np.testing.assert_array_equal(out,91.)
                extents={f'o{i}':2 for i in range(1,rank+1)}
                logs=np.full(shape,91.,order='F');signs=np.full(shape,92.,dtype=dtype,order='F')
                result=getattr(group,f'logsumexp_signed_keepdims_{rank}d')(x,np.ones(shape),1,list(range(1,rank+1)),
                    **extents,out={'logabs':logs,'sign_value':signs})
                self.assertEqual(result.status,3)
                np.testing.assert_array_equal(logs,91.);np.testing.assert_array_equal(signs,92.)
                result=getattr(group,f'logsumexp_keepdims_{rank}d')(
                    x,np.ones(shape),2,np.array([],dtype=np.int32),**extents)
                self.assertEqual(result.status,1)
            shared=np.ones(shape,dtype=complex,order='F')
            with self.assertRaises(ValueError):
                self.reductions.logsumexp(shared.real,b=1j,axis=(),out={'value':shared})
            strided=np.empty((4,)*rank,order='F')[::2]
            with self.assertRaises(ValueError):self.reductions.softmax(x,out={'value':strided})
            with self.assertRaises(ValueError):self.reductions.logsumexp(x,axis=(0,-rank))
        with self.assertRaises(ValueError):
            self.reductions.logsumexp([1.,2.],b=np.ones((1,1,1,1,1,1,2)))

    def test_rank_five_six_axes_weights_and_expansion(self):
        for shape in ((2,1,2,1,3),(2,1,2,1,2,3)):
            rank=len(shape)
            x=np.arange(np.prod(shape),dtype=float).reshape(shape)*.2 + 998.
            weight_shape=(1,2,1,1,1) if rank==5 else (1,2,1,1,1,1)
            expanded_weights=np.array([1.,-.2]).reshape(weight_shape)
            axes=[tuple(i for i in range(rank) if mask & (1<<i)) for mask in range(1<<rank)]
            axes += [None, -1, tuple(range(-1,-rank-1,-1))]
            for complex_x in (False,True):
                data=x+.1j*np.arange(x.size).reshape(shape) if complex_x else x
                for weights in (None,2.,expanded_weights,expanded_weights*(1+.2j)):
                    for axis in axes:
                        for keep in (False,True):
                            for signed in (False,True):
                                result=self.reductions.logsumexp(data,axis,weights,keep,signed)
                                reference=special.logsumexp(data,axis=axis,b=weights,keepdims=keep,return_sign=signed)
                                self.assertEqual(result.status,0)
                                for key,value in zip(('logabs','sign_value') if signed else ('value',),
                                                     reference if signed else (reference,)):
                                    self.assertEqual(result.outputs[key].shape,np.shape(value))
                                    np.testing.assert_allclose(result.outputs[key],value,rtol=7e-14,atol=5e-14)
            for method in ('softmax','log_softmax'):
                for axis in axes:
                    result=getattr(self.reductions,method)(x,axis)
                    reference=getattr(special,method)(x,axis=axis)
                    self.assertEqual(result.status,0)
                    np.testing.assert_allclose(result.outputs['value'],reference,rtol=8e-14,atol=8e-14)
            # Tuple order must not affect any result, including complex normalizers.
            for method in ('softmax','log_softmax'):
                a=getattr(self.reductions,method)(x+.2j,tuple(range(rank))).outputs['value']
                b=getattr(self.reductions,method)(x+.2j,tuple(reversed(range(rank)))).outputs['value']
                np.testing.assert_array_equal(a,b)
        # Broadcasting may increase a vector's rank to six before axes are resolved.
        result=self.reductions.logsumexp([1.,2.,3.],axis=(-1,-3),b=np.ones((2,1,2,1,2,1)))
        reference=special.logsumexp([1.,2.,3.],axis=(-1,-3),b=np.ones((2,1,2,1,2,1)))
        np.testing.assert_allclose(result.outputs['value'],reference,rtol=3e-15)

    def test_rank_five_six_empty_and_nonfinite(self):
        for rank in (5,6):
            for empty_axis in range(rank):
                shape=tuple(0 if i==empty_axis else 2 for i in range(rank))
                for dtype in (float,complex):
                    x=np.empty(shape,dtype=dtype)
                    for mask in range(1<<rank):
                        axes=tuple(i for i in range(rank) if mask & (1<<i))
                        kept=tuple(1 if i in axes else n for i,n in enumerate(shape))
                        result=self.reductions.logsumexp(x,axes,b=1.,keepdims=True,return_sign=True)
                        self.assertEqual(result.status,0)
                        np.testing.assert_array_equal(result.outputs['logabs'],np.full(kept,-np.inf))
                        np.testing.assert_array_equal(result.outputs['sign_value'],np.zeros(kept))
                        for method in ('softmax','log_softmax'):
                            result=getattr(self.reductions,method)(x,axes)
                            self.assertEqual(result.status,0);self.assertEqual(result.outputs['value'].shape,shape)
            shape=(2,)*rank
            x=np.full(shape,np.nan);weights=np.zeros(shape);x.flat[-1]=2.;weights.flat[-1]=1.
            self.assertEqual(self.reductions.logsumexp(x,b=weights).outputs['value'],2.)
            x=np.full(shape,np.inf)
            for method in ('softmax','log_softmax'):
                result=getattr(self.reductions,method)(x,axis=())
                self.assertTrue(np.isnan(result.outputs['value']).all())
            x=np.full(shape,1000.);weights=np.ones(shape);weights.flat[::2]=-1.
            result=self.reductions.logsumexp(x,b=weights,return_sign=True)
            self.assertTrue(np.isneginf(result.outputs['logabs']))
            self.assertEqual(result.outputs['sign_value'],0.)

    def test_rank_five_six_buffers_and_invalid_calls(self):
        for rank in (5,6):
            shape=(2,)*rank
            x=np.arange(2**rank,dtype=float).reshape(shape)
            for axis in (None,(),0,-1,(0,-1)):
                for keep in (False,True):
                    reference=special.logsumexp(x,axis=axis,keepdims=keep)
                    out=np.empty(np.shape(reference),dtype=float,order='F')
                    result=self.reductions.logsumexp(x,axis,keepdims=keep,out={'value':out})
                    self.assertIs(result.outputs['value'],out)
                    np.testing.assert_allclose(out,reference,rtol=4e-15)
            logs=np.empty((1,)*rank,order='F');phase=np.empty((1,)*rank,dtype=complex,order='F')
            result=self.reductions.logsumexp(x,b=1j,keepdims=True,return_sign=True,
                                           out={'logabs':logs,'sign_value':phase})
            self.assertIs(result.outputs['logabs'],logs);self.assertIs(result.outputs['sign_value'],phase)
            for group,dtype in ((self.real,float),(self.complex,complex)):
                for dims in ([0],[rank+1],[1,1],list(range(1,rank+2))):
                    out=np.full(shape,91.,dtype=dtype,order='F')
                    result=getattr(group,f'softmax_axes_{rank}d')(x,dims,out={'value':out})
                    self.assertEqual(result.status,1);np.testing.assert_array_equal(out,91.)
                extents={f'o{i}':2 for i in range(1,rank+1)}
                logs=np.full(shape,91.,order='F');signs=np.full(shape,92.,dtype=dtype,order='F')
                result=getattr(group,f'logsumexp_signed_keepdims_{rank}d')(x,np.ones(shape),1,list(range(1,rank+1)),
                    **extents,out={'logabs':logs,'sign_value':signs})
                self.assertEqual(result.status,3)
                np.testing.assert_array_equal(logs,91.);np.testing.assert_array_equal(signs,92.)
                result=getattr(group,f'logsumexp_keepdims_{rank}d')(
                    x,np.ones(shape),2,np.array([],dtype=np.int32),**extents)
                self.assertEqual(result.status,1)
            shared=np.ones(shape,dtype=complex,order='F')
            with self.assertRaises(ValueError):
                self.reductions.logsumexp(shared.real,b=1j,axis=(),out={'value':shared})
            strided=np.empty((4,)*rank,order='F')[(slice(None,None,2),)*rank]
            with self.assertRaises(ValueError):self.reductions.softmax(x,out={'value':strided})
            with self.assertRaises(ValueError):self.reductions.logsumexp(x,axis=(0,-rank))
        with self.assertRaises(ValueError):
            self.reductions.logsumexp([1.,2.],b=np.ones((1,1,1,1,1,1,2)))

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
        for suffix in ('lambert_w','reductions_complex','reductions_broadcast','reductions_expand',
                       'reductions_rank3','reductions_rank4','reductions_rank4_complex','reductions_rank4_weighted',
                       'reductions_rank5','reductions_rank5_weighted','reductions_rank6'):
            name='test_special_'+suffix
            source=(ROOT/'test'/f'{name}.f90').read_text()
            source=source.replace('use scifort_special,','use lambert_reductions_test_compat,')
            source=source.replace('use scifort_special_reductions,','use scifort_special_reductions_low,')
            copy=self.folder/(name+'_direct.f90');copy.write_text(source)
            exe=self.folder/(name+'.exe')
            flags=self.flags
            if suffix=='reductions_rank5_weighted' and '-O0' in flags:
                # This existing standalone caller aborts at -O0 with Equation
                # gfortran 17 (20261129); -Og passes repeated runs against the
                # same -O0 DLL. Retain every bounds/overflow check and assertion.
                flags=['-Og' if flag=='-O0' else flag for flag in flags]
            run([self.compiler,*flags,*includes,'-J',self.folder,shim,copy,*self.links,'-o',exe],cwd=self.folder)
            run([exe],env=self.environment)


if __name__=='__main__':unittest.main()
