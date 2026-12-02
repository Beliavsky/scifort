# SPDX-License-Identifier: MIT
"""Rank-aware flat C reductions and NumPy shape/axis conventions."""
import ctypes as C
import math
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy import stats

import test_core_probability_special as core
import test_power_transform_c_api as previous
from scifort import Scifort, PowerTransforms
from scifort._generated import Power_transform
from scifort._runtime import ArrayResult, Library
ROOT=core.ROOT


def reference(data, lmbda, axis, keepdims, family, omit=False):
    kernel=getattr(stats,family+'_llf')
    def one(x):
        x=np.asarray(x)
        if omit:x=x[~np.isnan(x)]
        if x.size==0:return np.nan
        # A finite singleton has exactly zero transformed variance. SciPy's
        # Box-Cox log-variance calculation can instead leave a finite residue.
        if x.size==1 and np.isfinite(x[0]) and (family!='boxcox' or x[0]>0):
            return np.inf
        with np.errstate(all='ignore'):return kernel(lmbda,x)
    if axis is None:
        value=np.array(one(np.asarray(data).ravel(order='F')))
        return value.reshape((1,)*data.ndim) if keepdims else value
    axis%=data.ndim
    shape=data.shape[:axis]+data.shape[axis+1:]
    result=np.empty(shape)
    for idx in np.ndindex(shape):
        select=list(idx);select.insert(axis,slice(None))
        result[idx]=one(data[tuple(select)])
    return np.expand_dims(result,axis) if keepdims else result


class PowerTransformNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)

    @staticmethod
    def transforms(path):return PowerTransforms(C.CDLL(str(path)))

    def test_all_ranks_axes_and_keepdims(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for rank in range(1,16):
                shape=(3,) if rank==1 else ((2,3) if rank==2 else (2,3)+(1,)*(rank-3)+(2,))
                data=(.5+np.arange(math.prod(shape))/3.).reshape(shape,order='F')
                for family in ('boxcox','yeojohnson'):
                    x=data if family=='boxcox' else data-1.5
                    fn=getattr(f,family+'_llf_nd')
                    for axis in (None,*range(rank)):
                        for keep in (False,True):
                            actual=fn(x,.5,axis=axis,keepdims=keep)
                            expected=reference(x,.5,axis,keep,family)
                            self.assertEqual(actual.status,0)
                            self.assertEqual(actual.outputs['values'].shape,expected.shape)
                            self.assertEqual(actual.outputs['rank_out'],expected.ndim)
                            np.testing.assert_equal(actual.outputs['out_shape'][:expected.ndim],expected.shape)
                            np.testing.assert_equal(actual.outputs['out_shape'][expected.ndim:],0)
                            np.testing.assert_allclose(actual.outputs['values'],expected,rtol=3e-12,atol=3e-13)
                    np.testing.assert_equal(fn(x,.5,axis=-1).outputs['values'],fn(x,.5,axis=rank-1).outputs['values'])

    def test_nan_policies_and_empty_extents(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for family in ('boxcox','yeojohnson'):
                fn=getattr(f,family+'_llf_nd')
                for shape in ((0,),(0,2),(2,0),(2,0,3),(0,0),(1,2,0,1)):
                    data=np.empty(shape)
                    for axis in (None,*range(data.ndim)):
                        for keep in (False,True):
                            actual=fn(data,.5,axis=axis,keepdims=keep)
                            self.assertEqual(actual.status,0)
                            expected=reference(data,.5,axis,keep,family)
                            np.testing.assert_equal(actual.outputs['values'],expected)
                x=(1.+np.arange(12.)).reshape(2,3,2);x[0,:,0]=np.nan
                for axis in (None,0,1,2):
                    for policy in (0,1):
                        actual=fn(x,.5,axis=axis,nan_policy=policy)
                        expected=reference(x,.5,axis,False,family,omit=policy==1)
                        self.assertEqual(actual.status,0)
                        np.testing.assert_allclose(actual.outputs['values'],expected,rtol=3e-12,atol=3e-13)
                    self.assertEqual(fn(x,.5,axis=axis,nan_policy=2).status,2)
                actual=fn(np.arange(1.,7.).reshape(2,3),np.nan,axis=0)
                np.testing.assert_equal(actual.outputs['values'],np.nan if family=='boxcox' else -np.inf)
                self.assertEqual(fn(np.empty((0,2)),.5,nan_policy=3).status,2)

    def test_layouts_output_buffers_and_python_errors(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            base=np.arange(1.,25.).reshape(2,3,4)
            variants=[base,np.asfortranarray(base),base[::-1,:,::2],base.transpose(2,0,1),base.astype('>f8')]
            readonly=base.copy();readonly.flags.writeable=False;variants.append(readonly)
            for family in ('boxcox','yeojohnson'):
                fn=getattr(f,family+'_llf_nd')
                for data in variants:
                    expected=reference(data,.5,1,True,family)
                    out=np.empty(expected.shape,order='F')
                    result=fn(data,.5,axis=1,keepdims=True,out=out)
                    self.assertIs(result.outputs['values'],out)
                    np.testing.assert_allclose(out,expected,rtol=3e-12,atol=3e-13)
                out=np.empty(())
                result=fn(base,.5,out=out)
                self.assertIs(result.outputs['values'],out)
                for bad in (True,1.5,(0,1),'x'):
                    with self.assertRaises((TypeError,ValueError)):fn(base,.5,axis=bad)
                for axis in (-4,3,2**100):
                    with self.assertRaises(ValueError):fn(base,.5,axis=axis)
                for keep in (0,1,'yes'):
                    with self.assertRaises(TypeError):fn(base,.5,keepdims=keep)
                for data in (1.,np.ones((1,)*16),[1+1j],['x'],[True]):
                    with self.assertRaises((TypeError,ValueError)):fn(data,.5)
                for out in (np.empty((3,4),dtype=np.float32),np.empty((3,4)),np.empty((2,)),np.empty((3,4),dtype='>f8')):
                    with self.assertRaises((TypeError,ValueError)):fn(base,.5,axis=0,out=out)
                out=np.empty((3,4),order='F');out.flags.writeable=False
                with self.assertRaises(ValueError):fn(base,.5,axis=0,out=out)
                # Packing a C-order input must not conceal overlap with its original storage.
                matrix=np.arange(1.,7.).reshape(2,3)
                with self.assertRaises(ValueError):fn(matrix,.5,axis=0,out=matrix[0,:])
                empty=np.empty((0,np.iinfo(np.intc).max,2))
                self.assertEqual(fn(empty,.5).status,0)
                with self.assertRaises(ValueError):fn(empty,.5,axis=0)

    def test_flat_shape_validation_and_overflow(self):
        maximum=np.iinfo(np.intc).max
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for family in ('boxcox','yeojohnson'):
                fn=getattr(f,family+'_llf_reduce')
                invalid=[([],[],0,1),([1.],[1]*16,0,1),([],[-1],0,1),([],[-1,0],0,1),
                         ([1.],[maximum,2],0,1),([], [0,maximum,2],1,1),
                         ([1.,2.],[2,2],0,1),(list(range(1,7)),[2,3],1,1)]
                for flat,dims,axis,k in invalid:
                    with self.subTest(family=family,dims=dims,axis=axis):
                        self.assertEqual(fn(flat,np.asarray(dims,dtype=np.intc),.5,axis=axis,k=k).status,1)
                for kwargs in ({'axis':-1},{'axis':3},{'keepdims':2},{'nan_policy':-1},{'nan_policy':3}):
                    self.assertEqual(fn([1.,2.,3.,4.],[2,2],.5,**kwargs).status,2)
                result=fn([],[0,maximum,maximum],.5,axis=2,k=0)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['values'].size,0)
                np.testing.assert_equal(result.outputs['out_shape'],[0,maximum,0])
                result=fn([],[0,maximum,maximum],.5)
                self.assertEqual(result.status,0);self.assertTrue(np.isnan(result.outputs['values'][0]))
                self.assertEqual(fn([],[0,maximum,maximum],.5,axis=1).status,1)
                status=C.c_int(-1);rank=C.c_int(99);out=np.full(1,77.);shape=np.full(2,88,dtype=np.intc)
                flat=np.arange(1.,5.);dims=np.array([2,2],dtype=np.intc)
                ptr=lambda a:a.ctypes.data_as(C.c_void_p)
                raw=f._functions[family+'_llf_reduce']
                raw(-1,2,1,ptr(flat),ptr(dims),.5,0,0,0,ptr(out),ptr(shape),C.byref(rank),C.byref(status))
                self.assertEqual(status.value,1);self.assertEqual(rank.value,99)
                np.testing.assert_equal(out,77.);np.testing.assert_equal(shape,88)

    def test_prior_transform_interfaces(self):
        old=previous.PowerTransformTests();old.builds=self.builds
        for name in ('test_likelihood_references_columns_and_grids','test_fit_and_optimization_objectives',
                     'test_empty_endpoints_and_nan_policies','test_invalid_options_and_terminating_paths',
                     'test_buffers_layouts_and_raw_extents','test_native_equality_and_native_regressions',
                     'test_c_and_cpp_clients'):
            getattr(old,name)()

    def test_scifort_facade_registration(self):
        self.assertNotIn('boxcox_llf_nd', PowerTransforms.__dict__)
        self.assertEqual(set(Power_transform._reduction_specs),
                         {'boxcox_llf_nd', 'yeojohnson_llf_nd'})
        class Function:
            pass
        class FakeLibrary:
            def __init__(self):self.symbols={}
            def __getattr__(self,name):return self.symbols.setdefault(name,Function())
        fake=FakeLibrary()
        def initialize(obj,*args,**kwargs):obj._library=fake
        with patch.object(Library,'__init__',initialize):
            api=Scifort('constructor-wiring-only')
        self.assertIsInstance(api.power_transform,PowerTransforms)
        self.assertTrue(callable(api.power_transform.boxcox_fit))
        self.assertTrue(callable(api.power_transform.yeojohnson_llf_nd))
        self.assertTrue(callable(api.plots.probplot))
        self.assertTrue(callable(api.normal.cdf))

    def test_native_rank_and_c_cpp_clients(self):
        for path,meta,_ in self.builds:
            env=os.environ.copy();env['PATH']=os.pathsep.join([str(path.parent),*meta['dll_directories'],env.get('PATH','')])
            libraries=[path]
            baseline=os.environ.get('SCIFORT_SPECIAL_BASELINE')
            if baseline:libraries.append(Path(baseline).resolve()/'scifort.dll')
            flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder=Path(directory);exe=folder/'native.exe'
                core.run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_power_transform_nd_c_api.f90',*libraries,'-o',exe])
                core.run([exe],env=env)
                source=folder/'client.c';source.write_text(CLIENT,encoding='ascii')
                for compiler,std in [('gcc','c11'),('g++','c++17')]:
                    exe=folder/(compiler+'.exe')
                    core.run([compiler,'-std='+std,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,path,'-o',exe])
                    core.run([exe],env=env)

CLIENT='''#include "scifort.h"
#include <math.h>
#include <limits.h>
int main(void) {
 double x[6]={1.,2.,3.,4.,5.,6.},v[3]; int dims[2]={2,3},shape[3],rank,st;
 scifort_boxcox_llf_reduce_f64(6,2,3,x,dims,.5,1,0,0,v,shape,&rank,&st);
 if(st||rank!=1||shape[0]!=3||shape[1]!=0) return 1;
 scifort_yeojohnson_llf_reduce_f64(6,2,1,x,dims,.5,0,1,0,v,shape,&rank,&st);
 if(st||rank!=2||shape[0]!=1||shape[1]!=1) return 2;
 scifort_boxcox_llf_reduce_f64(-1,2,1,x,dims,.5,0,0,0,v,shape,&rank,&st); if(st!=1) return 3;
 dims[0]=0;
 scifort_yeojohnson_llf_reduce_f64(0,2,3,x,dims,.5,1,0,0,v,shape,&rank,&st);
 if(st||rank!=1||!isnan(v[0])) return 4;
 int big[3]={0,INT_MAX,INT_MAX};
 scifort_boxcox_llf_reduce_f64(0,3,1,x,big,.5,1,0,0,v,shape,&rank,&st); if(st!=1) return 5;
 scifort_boxcox_llf_reduce_f64(0,3,0,x,big,.5,2,0,0,v,shape,&rank,&st); if(st||rank!=2) return 6;
 return 0;
}
'''
if __name__=='__main__':unittest.main()
