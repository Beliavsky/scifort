# SPDX-License-Identifier: MIT
"""Power-transform C/Python contracts, independent objectives and native equality."""
import ctypes as C
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy import stats

import test_core_probability_special as core
from scifort import _generated
ROOT=core.ROOT
X=np.array([.5,1.,1.7,2.8,4.4,6.3,8.9,12.4])


class PowerTransformTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)

    @staticmethod
    def transforms(path):
        return _generated.Power_transform(C.CDLL(str(path)))

    def test_likelihood_references_columns_and_grids(self):
        powers=np.array([-2.,-.5,0.,.5,1.,2.,3.])
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for name,x in [('boxcox',X),('yeojohnson',X-3.)]:
                ref=getattr(stats,name+'_llf');scalar=getattr(f,name+'_llf')
                wanted=np.array([ref(p,x) for p in powers])
                result=getattr(f,name+'_llf_grid')(x,powers)
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['values'],wanted,rtol=2e-12,atol=2e-13)
                np.testing.assert_equal(result.outputs['values'],[scalar(x,p).outputs['value'] for p in powers])
                data=np.column_stack([x,x*2.,x[::-1]])
                for storage in (data,np.asfortranarray(data),data[::-1]):
                    result=getattr(f,name+'_llf_columns')(storage,.5)
                    self.assertEqual(result.status,0)
                    np.testing.assert_allclose(result.outputs['values'],[ref(.5,col) for col in storage.T],rtol=2e-12,atol=2e-13)
                # Omit is independently checked against explicit per-sample filtering.
                data[1,0]=np.nan;data[2,1]=np.nan
                propagated=getattr(f,name+'_llf_columns')(data,.5)
                self.assertEqual(propagated.status,0)
                self.assertTrue(np.all(np.isnan(propagated.outputs['values'][:2])))
                np.testing.assert_allclose(propagated.outputs['values'][2],ref(.5,data[:,2]),rtol=2e-12)
                result=getattr(f,name+'_llf_columns')(data,.5,nan_policy=1)
                expected=[ref(.5,col[~np.isnan(col)]) for col in data.T]
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(result.outputs['values'],expected,rtol=2e-12,atol=2e-13)
                result=getattr(f,name+'_llf_grid')(data[:,0],powers,nan_policy=1)
                expected=[ref(p,data[~np.isnan(data[:,0]),0]) for p in powers]
                np.testing.assert_allclose(result.outputs['values'],expected,rtol=2e-12,atol=2e-13)

    def test_fit_and_optimization_objectives(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for name,x in [('boxcox',X),('yeojohnson',X-3.)]:
                result=getattr(f,name+'_fit')(x)
                self.assertEqual(result.status,0)
                power=result.outputs['lmbda'];ref_llf=getattr(stats,name+'_llf')
                expected=getattr(stats,name)(x,lmbda=power)
                np.testing.assert_allclose(result.outputs['y'],expected,rtol=3e-13,atol=3e-14)
                scipy_power=getattr(stats,name+'_normmax')(x,**({'method':'mle'} if name=='boxcox' else {}))
                self.assertLessEqual(abs(ref_llf(power,x)-ref_llf(scipy_power,x)),3e-10)
                for bracket in ([],[-2.,2.],[0.,1.]):
                    kwargs={'method':1} if name=='boxcox' else {}
                    optimized=getattr(f,name+'_normmax')(x,bracket,**kwargs)
                    self.assertEqual(optimized.status,0)
                    self.assertLessEqual(abs(ref_llf(optimized.outputs['lmbda'],x)-ref_llf(scipy_power,x)),3e-10)
            both=f.boxcox_normmax_all(X,[])
            self.assertEqual(both.status,0)
            self.assertEqual(both.outputs['mle'],f.boxcox_normmax(X,[],method=1).outputs['lmbda'])
            self.assertEqual(both.outputs['pearson'],f.boxcox_normmax(X,[]).outputs['lmbda'])
            objective=lambda p:stats.probplot(stats.boxcox(X,lmbda=p))[1][2]
            scipy_power=stats.boxcox_normmax(X,method='pearsonr')
            self.assertLessEqual(abs(objective(both.outputs['pearson'])-objective(scipy_power)),3e-11)

    def test_empty_endpoints_and_nan_policies(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for name in ('boxcox','yeojohnson'):
                result=getattr(f,name+'_fit')([])
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['y'].shape,(0,))
                self.assertTrue(np.isnan(result.outputs['lmbda']))
                scalar=getattr(f,name+'_llf');grid=getattr(f,name+'_llf_grid');columns=getattr(f,name+'_llf_columns')
                for x in ([],[np.nan],[np.nan,np.nan]):
                    for policy in (0,1):
                        result=scalar(x,.5,nan_policy=policy)
                        self.assertEqual(result.status,0);self.assertTrue(np.isnan(result.outputs['value']))
                self.assertEqual(scalar([1.,2.,np.nan],.5,nan_policy=2).status,2)
                self.assertTrue(np.isnan(scalar([1.,np.nan],.5).outputs['value']))
                self.assertEqual(scalar([1.,2.],.5,nan_policy=2).status,0)
                result=columns(np.empty((0,3)),.5)
                self.assertEqual(result.status,0);self.assertTrue(np.all(np.isnan(result.outputs['values'])))
                result=columns(np.empty((3,0)),.5)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['values'].shape,(0,))
                result=grid([],[-1.,0.,1.])
                self.assertEqual(result.status,0);self.assertTrue(np.all(np.isnan(result.outputs['values'])))
                result=grid(X,[])
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['values'].shape,(0,))
                self.assertEqual(grid([np.nan],[],nan_policy=2).status,2)
                self.assertEqual(scalar([2.,2.],.5).outputs['value'],np.inf)
                expected=np.nan if name=='boxcox' else -np.inf
                np.testing.assert_equal(scalar(X,np.nan).outputs['value'],expected)
            self.assertEqual(f.boxcox_llf([0.,1.,2.],.5).outputs['value'],np.inf)
            self.assertEqual(f.boxcox_llf([0.,1.,2.],2.).outputs['value'],-np.inf)
            self.assertTrue(np.isnan(f.boxcox_llf([0.,1.,2.],0.).outputs['value']))
            self.assertTrue(np.isnan(f.boxcox_llf([-1.,1.,2.],.5).outputs['value']))
            self.assertEqual(f.yeojohnson_llf([1.,2.,3.],1e308).outputs['value'],-np.inf)
            for x in ([0.],[0.,0.]):
                result=f.yeojohnson_fit(x)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['lmbda'],1.)
                np.testing.assert_equal(result.outputs['y'],0.)
                self.assertEqual(f.yeojohnson_normmax(x,[]).outputs['lmbda'],1.)

    def test_invalid_options_and_terminating_paths(self):
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for name in ('boxcox','yeojohnson'):
                for policy in (-1,3):
                    for method,args in [('_llf',(X,.5)),('_llf_columns',(X[:,None],.5)),('_llf_grid',(X,[.5]))]:
                        self.assertEqual(getattr(f,name+method)(*args,nan_policy=policy).status,2)
                for x in ([np.nan,1.],[np.inf,1.],[1.],[2.,2.]):
                    self.assertEqual(getattr(f,name+'_fit')(x).status,2)
                    self.assertEqual(getattr(f,name+'_normmax')(x,[]).status,2)
                self.assertEqual(getattr(f,name+'_normmax')([],[]).status,2)
                for bracket in ([0.],[1.,0.],[1.,1.],[0.,1.,2.],[0.,np.inf],[np.nan,1.]):
                    self.assertEqual(getattr(f,name+'_normmax')(X,bracket).status,2)
            for method in (-1,2):self.assertEqual(f.boxcox_normmax(X,[],method=method).status,2)
            for x in ([0.,1.],[-1.,1.]):
                self.assertEqual(f.boxcox_fit(x).status,2)
                self.assertEqual(f.boxcox_normmax(x,[]).status,2)
                self.assertEqual(f.boxcox_normmax_all(x,[]).status,2)
            self.assertEqual(f.boxcox_normmax_all(X,[1.]).status,2)
            self.assertEqual(f.yeojohnson_normmax([0.,0.],[1.,0.]).status,2)
            nan_matrix=np.array([[1.,np.nan],[2.,3.]])
            for name in ('boxcox','yeojohnson'):
                self.assertEqual(getattr(f,name+'_llf_columns')(nan_matrix,.5,nan_policy=2).status,2)

    def test_buffers_layouts_and_raw_extents(self):
        ptr=lambda a:a.ctypes.data_as(C.c_void_p)
        for path,_,_ in self.builds:
            f=self.transforms(path)
            for name in ('boxcox','yeojohnson'):
                x=X if name=='boxcox' else X-3.
                for values in (x[::-1],x.astype('>f8')):
                    out={'y':np.empty(8)};result=getattr(f,name+'_fit')(values,out=out)
                    self.assertEqual(result.status,0);self.assertIs(result.outputs['y'],out['y'])
                for out in ({'y':x},{'y':np.empty(7)},{'y':np.empty(8,dtype=np.float32)},
                            {'y':np.empty(16)[::2]}):
                    with self.assertRaises((TypeError,ValueError)):getattr(f,name+'_fit')(x,out=out)
                powers=np.array([-.5,0.,.5]);powers.flags.writeable=False
                out={'values':np.empty(3)}
                result=getattr(f,name+'_llf_grid')(x,powers,out=out)
                self.assertIs(result.outputs['values'],out['values'])
                with self.assertRaises(ValueError):getattr(f,name+'_llf_grid')(x,powers,out={'values':powers})
                for data in (np.array([1.,2.]),np.ones((1,1,1)),[[1+1j]]):
                    with self.assertRaises((TypeError,ValueError)):getattr(f,name+'_llf_columns')(data,.5)
                raw=f._functions[name+'_llf_grid'];buf=np.full(3,77.);status=C.c_int(-1)
                raw(8,-1,ptr(x),ptr(powers),0,ptr(buf),C.byref(status))
                self.assertEqual(status.value,1);np.testing.assert_equal(buf,77.)
                raw(0,0,ptr(x),ptr(powers),0,ptr(buf),C.byref(status))
                self.assertEqual(status.value,0)

    def test_native_equality_and_native_regressions(self):
        for path,meta,_ in self.builds:
            env=os.environ.copy();env['PATH']=os.pathsep.join([str(path.parent),*meta['dll_directories'],env.get('PATH','')])
            libraries=[path]
            baseline=os.environ.get('SCIFORT_SPECIAL_BASELINE')
            if baseline:libraries.append(Path(baseline).resolve()/'scifort.dll')
            flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder=Path(directory)
                for source in ('test/test_power_transform_c_api.f90','test/test_power_transform.f90',
                               'test/test_power_transform_errors.f90'):
                    text=(ROOT/source).read_text(encoding='utf-8').replace('use scifort_stats, only :','use scifort_power_transform, only :')
                    local=folder/Path(source).name;local.write_text(text,encoding='ascii')
                    exe=folder/(local.stem+'.exe')
                    core.run([meta['compiler_path'],*flags,'-I',path.parent,local,*libraries,'-o',exe])
                    core.run([exe],env=env)

    def test_c_and_cpp_clients(self):
        for path,meta,_ in self.builds:
            env=os.environ.copy();env['PATH']=os.pathsep.join([str(path.parent),*meta['dll_directories'],env.get('PATH','')])
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder=Path(directory);source=folder/'client.c';source.write_text(CLIENT,encoding='ascii')
                for compiler,std in [('gcc','c11'),('g++','c++17')]:
                    exe=folder/(compiler+'.exe')
                    core.run([compiler,'-std='+std,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,path,'-o',exe])
                    core.run([exe],env=env)

CLIENT='''#include "scifort.h"
#include <math.h>
int main(void) {
 double x[3]={1.,2.,4.},data[6]={1.,2.,4.,2.,4.,8.},p[3]={-.5,0.,.5};
 double y[3],v[3],power,value,pearson,mle; int st;
 scifort_boxcox_fit_f64(3,x,y,&power,&st); if(st) return 1;
 scifort_yeojohnson_fit_f64(3,x,y,&power,&st); if(st) return 2;
 scifort_boxcox_llf_f64(3,x,.5,0,&value,&st); if(st) return 3;
 scifort_yeojohnson_llf_f64(3,x,.5,0,&value,&st); if(st) return 4;
 scifort_boxcox_llf_columns_f64(3,2,data,.5,0,v,&st); if(st) return 5;
 scifort_yeojohnson_llf_columns_f64(3,2,data,.5,0,v,&st); if(st) return 6;
 scifort_boxcox_llf_grid_f64(3,3,x,p,0,v,&st); if(st) return 7;
 scifort_yeojohnson_llf_grid_f64(3,3,x,p,0,v,&st); if(st) return 8;
 scifort_boxcox_normmax_f64(3,0,x,p,0,&power,&st); if(st) return 9;
 scifort_yeojohnson_normmax_f64(3,0,x,p,&power,&st); if(st) return 10;
 scifort_boxcox_normmax_all_f64(3,0,x,p,&pearson,&mle,&st); if(st) return 11;
 scifort_boxcox_fit_f64(0,x,y,&power,&st); if(st || !isnan(power)) return 12;
 scifort_yeojohnson_fit_f64(-1,x,y,&power,&st); if(st!=1) return 13;
 scifort_boxcox_llf_columns_f64(0,0,data,.5,0,v,&st); if(st) return 14;
 scifort_yeojohnson_llf_grid_f64(0,0,x,p,0,v,&st); if(st) return 15;
 return 0;
}
'''
if __name__=='__main__':unittest.main()
