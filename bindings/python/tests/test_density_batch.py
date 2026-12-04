# SPDX-License-Identifier: MIT
"""Broadcast vector/matrix density contracts without changing native numerical rules."""
import ctypes as C
import json
import os
from pathlib import Path
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import stats
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.density import Densities

ROOT=helpers.ROOT
FAMILIES=('wishart','invwishart','matrix_normal','matrix_t','multivariate_normal','multivariate_t')
SCALE=np.array([[2.,.3],[.3,1.]])
CASES=dict(
    wishart=dict(x=np.stack([SCALE,1.5*SCALE]),df=np.array([5.,7.]),scale=np.stack([SCALE,np.eye(2)])),
    invwishart=dict(x=np.stack([SCALE,1.5*SCALE]),df=np.array([5.,7.]),scale=np.stack([SCALE,np.eye(2)])),
    matrix_normal=dict(x=np.arange(12.).reshape(2,2,3)/10,mean=np.arange(12.).reshape(2,2,3)/20,
        rowcov=np.stack([SCALE,np.eye(2)]),colcov=np.stack([np.eye(3),2*np.eye(3)])),
    matrix_t=dict(x=np.arange(12.).reshape(2,2,3)/10,mean=np.arange(12.).reshape(2,2,3)/20,
        row_spread=np.stack([SCALE,np.eye(2)]),col_spread=np.stack([np.eye(3),2*np.eye(3)]),df=np.array([3.,8.])),
    multivariate_normal=dict(x=np.array([[.2,.7],[1.,-2.]]),mean=np.array([[0.,1.],[1.,-1.]]),
        cov=np.stack([SCALE,np.eye(2)]),allow_singular=np.array([False,True])),
    multivariate_t=dict(x=np.array([[.2,.7],[1.,-2.]]),loc=np.array([[0.,1.],[1.,-1.]]),
        shape=np.stack([SCALE,np.eye(2)]),df=np.array([3.,8.])))


def interface(path,baseline):
    api=types.SimpleNamespace(density_batch=_generated.Density_batch(C.CDLL(str(path))))
    library=C.CDLL(str(baseline))
    for family in FAMILIES:
        setattr(api,family,getattr(_generated,family.capitalize())(library))
    api.density=Densities(api)
    return api


class DensityBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):raise unittest.SkipTest('gfortran required')
        cls.builds=[];cls.handles=[]
        base=os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            if os.name!='nt':raise ValueError('focused baseline mode is Windows-only')
            baseline=Path(base).resolve();meta=json.loads((baseline/'build.json').read_text())
            checked='-fcheck=all' in meta['flags']
            folder=ROOT/'build'/('density-batch-checked' if checked else 'density-batch-optimized')
            folder.mkdir(exist_ok=True);path=folder/'density_batch.dll'
            flags=['-O0','-g','-fcheck=all','-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            run([meta['compiler_path'],*flags,'-shared','-fPIC','-I',baseline,'-J',folder,
                ROOT/'src/c_api/density_batch_bridge.f90',ROOT/'src/c_api/generated/density_batch_generated.f90',
                baseline/'scifort.dll','-o',path])
            cls.handles=[os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            cls.builds=[(path,dict(meta,flags=flags,folder=str(folder),baseline_library=str(baseline/'scifort.dll')),
                interface(path,baseline/'scifort.dll'))]
        else:
            for checked in (True,False):
                path,meta=helpers.build(checked=checked)
                flags=[f for f in meta['flags'] if f not in ('-shared','-fPIC')]
                cls.builds.append((path,dict(meta,flags=flags,folder=str(path.parent),baseline_library=str(path)),
                    Scifort(path,dll_directories=meta['dll_directories'])))

    def test_all_methods_native_scipy_and_reductions(self):
        self.assertEqual(len(Densities._density_specs),12)
        for _,_,api in self.builds:
            for name,rule in api.density._density_specs.items():
                family,method=name.rsplit('_',1)
                params=dict(CASES[family])
                if family=='multivariate_t' and method=='pdf':params['allow_singular']=np.array([False,True])
                result=getattr(api.density,name)(**params)
                self.assertEqual(result.status,0)
                for index in range(2):
                    point={a:v[index] for a,v in params.items()}
                    expected=getattr(getattr(api,family),method)(**point)
                    np.testing.assert_equal(result.outputs['value'][index],expected,err_msg=name)
                    if family=='matrix_t':
                        # Installed SciPy may predate matrix_t; its scalar reduction is checked below.
                        if not hasattr(stats,'matrix_t'):continue
                    scipy_method=getattr(getattr(stats,family),method)
                    if family=='multivariate_t':
                        singular=point.pop('allow_singular',True)
                        if method=='pdf':
                            reference=stats.multivariate_t(loc=point['loc'],shape=point['shape'],
                                df=point['df'],allow_singular=bool(singular)).pdf(point['x'])
                        else:reference=scipy_method(**point)
                    else:reference=scipy_method(point['x'],**{a:v for a,v in point.items() if a!='x'})
                    np.testing.assert_allclose(result.outputs['value'][index],reference,rtol=2e-12,atol=2e-14)
            for method in ('pdf','logpdf'):
                actual=getattr(api.density,'matrix_t_'+method)(x=np.array([[[.2]],[[1.3]]]),mean=[[.1]],
                    row_spread=[[2.]],col_spread=[[3.]],df=[3.,7.]).outputs['value']
                expected=getattr(stats.t,method)([.2,1.3],df=[3.,7.],loc=.1,scale=np.sqrt(6/np.array([3.,7.])))
                np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=2e-14)

    def test_broadcast_event_layouts_outputs_and_empty(self):
        for _,_,api in self.builds:
            for name,rule in api.density._density_specs.items():
                family,_=name.rsplit('_',1)
                params=dict(CASES[family])
                if family=='multivariate_t' and name.endswith('_pdf'):params['allow_singular']=np.array([False,True])
                # First input varies along batch axis 0; other inputs vary along axis 1.
                params={a:v[:,None] if a=='x' else v[None,:] for a,v in params.items()}
                for order in ('C','F'):
                    original={a:np.array(v,order=order) for a,v in params.items()}
                    out=np.empty((2,2),order=order)
                    result=getattr(api.density,name)(**original,out=dict(value=out))
                    self.assertIs(result.outputs['value'],out)
                    for i in range(2):
                        for j in range(2):
                            point={a:v[i,0] if a=='x' else v[0,j] for a,v in params.items()}
                            np.testing.assert_equal(out[i,j],getattr(getattr(api,family),name.rsplit('_',1)[1])(**point))
                empty={a:v[:0] for a,v in CASES[family].items()}
                self.assertEqual(getattr(api.density,name)(**empty).outputs['value'].shape,(0,))
            for array in (np.arange(24.).reshape(4,2,3)/10,
                          np.arange(48.).reshape(8,2,3)[::2]/10,
                          (np.arange(24.).reshape(4,2,3)/10).astype('>f8')):
                actual=api.density.matrix_normal_logpdf(x=array,mean=np.zeros((2,3)),rowcov=SCALE,colcov=np.eye(3))
                expected=[api.matrix_normal.logpdf(x,np.zeros((2,3)),SCALE,np.eye(3)) for x in array]
                np.testing.assert_equal(actual.outputs['value'],expected)
            for rank in range(14):
                x=np.zeros((1,)*rank+(1,1))
                result=api.density.matrix_normal_pdf(x=x,mean=[[0.]],rowcov=[[1.]],colcov=[[1.]])
                self.assertEqual(result.outputs['value'].shape,(1,)*rank)

    def test_native_domains_singular_flags_and_tails(self):
        for _,_,api in self.builds:
            for family in ('multivariate_normal','multivariate_t'):
                for method in ('pdf','logpdf'):
                    name=family+'_'+method
                    params=dict(x=np.array([[0.,0.],[1.,0.],[0.,1.],[np.nan,0.],[np.inf,0.]]))
                    params.update(dict(mean=[0.,0.],cov=np.diag([1.,0.])) if family=='multivariate_normal'
                                  else dict(loc=[0.,0.],shape=np.diag([1.,0.]),df=3.))
                    if family=='multivariate_normal' or method=='pdf':params['allow_singular']=True
                    actual=getattr(api.density,name)(**params).outputs['value']
                    for i,x in enumerate(params['x']):
                        point=dict(params,x=x)
                        np.testing.assert_equal(actual[i],getattr(getattr(api,family),method)(**point))
                    if family=='multivariate_normal' or method=='pdf':
                        bad=getattr(api.density,name)(**dict(params,allow_singular=False)).outputs['value']
                        self.assertTrue(np.isnan(bad).all())
            for family in ('wishart','invwishart','matrix_t','multivariate_t'):
                for method in ('pdf','logpdf'):
                    params={a:v[0] for a,v in CASES[family].items()}
                    dfs=np.array([0.,1.,3.,10000.,np.inf,-np.inf,np.nan,7.])
                    params['df']=dfs
                    actual=getattr(api.density,f'{family}_{method}')(**params).outputs['value']
                    for i,df in enumerate(dfs):
                        np.testing.assert_equal(actual[i],getattr(getattr(api,family),method)(**dict(params,df=df)))
            for family in ('wishart','invwishart','matrix_normal','matrix_t'):
                for method in ('pdf','logpdf'):
                    params={a:v[0] for a,v in CASES[family].items()}
                    points=np.stack([params['x']]*4);points[1].flat[0]=np.nan;points[2].flat[0]=np.inf
                    actual=getattr(api.density,f'{family}_{method}')(**dict(params,x=points)).outputs['value']
                    self.assertTrue(np.isnan(actual[1:3]).all())
                    np.testing.assert_equal(actual[[0,3]],getattr(getattr(api,family),method)(**params))
            for method in ('pdf','logpdf'):
                params=dict(x=[80.,0.],mean=[0.,0.],cov=np.eye(2))
                actual=getattr(api.density,'multivariate_normal_'+method)(**params).outputs['value']
                np.testing.assert_equal(actual,getattr(api.multivariate_normal,method)(**params))
                self.assertEqual(actual,0. if method=='pdf' else stats.multivariate_normal.logpdf(**params))

    def test_validation_aliases_and_registration(self):
        for _,_,api in self.builds:
            params=dict(x=[0.,1.],mean=[0.,0.],cov=np.eye(2))
            for bad in (0,1,[0,1],None):
                with self.assertRaises(TypeError):api.density.multivariate_normal_pdf(**params,allow_singular=bad)
            for x in ([],np.ones((2,3)),np.ones((1,)*15+(2,))):
                with self.assertRaises(ValueError):api.density.multivariate_normal_pdf(**dict(params,x=x))
            alias=np.empty((2,2));x=alias[:,0]
            with self.assertRaises(ValueError):
                api.density.multivariate_normal_pdf(x=x,mean=[0.,0.],cov=alias,out=dict(value=alias[0,0:1].reshape(())))
            for out in ({'typo':np.empty(())},{'value':np.empty(1)},{'value':np.empty((),dtype=np.intc)}):
                with self.assertRaises((ValueError,TypeError)):api.density.multivariate_normal_pdf(**params,out=out)
            huge=np.broadcast_to(np.array(1.),(0,46341,46341))
            with self.assertRaises(ValueError):api.density.wishart_pdf(x=huge,df=np.empty(0),scale=huge)
            result=api.density.multivariate_t_pdf(x=[0.,1.],loc=[0.,0.],shape=np.eye(2))
            self.assertEqual(result.outputs['value'],api.multivariate_t.pdf([0.,1.],[0.,0.],np.eye(2),1.))
        with patch.object(Library,'__init__',lambda self,*a,**kw:setattr(self,'_library',Mock())):
            api=Scifort('not-loaded')
        self.assertIs(api.density._bridge,api.density_batch)

    def test_c_cpp_and_native_clients(self):
        cfg=json.loads((ROOT/'bindings/cabi_config/density_batch.json').read_text())
        source='''#include "scifort_generated_density_batch.h"
#include "scifort_generated_matrix_normal.h"
int main(void) {
 double reals[256]={0}; int flags[8]={0},status;
'''
        for name,rule in cfg['subroutines'].items():
            dims=[str(d['minimum']) for d in rule['dimensions']]
            params=[('flags' if a=='allow_singular' else f'&reals[{16*i}]') for i,a in enumerate(rule['shapes'])]
            args=[*dims,*params,'&status']
            source+=f' {rule["symbol"]}({", ".join(args)}); if(status) return 1;\n'
            args[0]='-1';source+=f' {rule["symbol"]}({", ".join(args)}); if(status!=1) return 2;\n'
        source+=''' {
 double x[12]={.1,.2,.3,.4,.5,.6, .2,.3,.4,.5,.6,.7};
 double mean[12]={0},row[8]={1,0,0,1, 1,0,0,1},col[18]={0},values[2],ref;
 for(int j=0;j<2;++j) for(int i=0;i<3;++i) col[9*j+4*i]=1.;
 scifort_matrix_normal_logpdf_batch_f64(2,3,2,x,mean,row,col,values,&status);
 if(status) return 3;
 for(int j=0;j<2;++j) {
  scifort_matrix_normal_logpdf_f64(2,3,&x[6*j],&mean[6*j],&row[4*j],&col[9*j],&ref,&status);
  if(status || ref!=values[j]) return 4;
 }
 values[0]=77.; flags[0]=1; flags[1]=2;
 scifort_multivariate_normal_pdf_batch_f64(2,2,x,mean,row,flags,values,&status);
 if(status!=2 || values[0]!=77.) return 5;
 scifort_wishart_pdf_batch_f64(46341,0,x,mean,row,values,&status);
 if(status!=1 || values[0]!=77.) return 6;
 }
 return 0;
}
'''
        for path,meta,_ in self.builds:
            folder=Path(meta['folder']);env=dict(os.environ)
            dirs=[str(folder),str(Path(meta['baseline_library']).parent),*meta['dll_directories']]
            for key in ('PATH','LD_LIBRARY_PATH','DYLD_LIBRARY_PATH'):env[key]=os.pathsep.join(dirs+[env.get(key,'')])
            libraries=list(dict.fromkeys([str(path),meta['baseline_library']]))
            for compiler,suffix,std in [('gcc','.c','-std=c11'),('g++','.cpp','-std=c++17')]:
                client=folder/('density_client'+suffix);client.write_text(source)
                exe=folder/(compiler+'.exe')
                run([compiler,std,'-Wall','-Wextra','-Werror','-I',ROOT/'include',client,*libraries,'-o',exe])
                run([exe],env=env)
            exe=folder/'test_density_batch_native.exe'
            run([meta['compiler_path'],*meta['flags'],'-I',folder,'-I',Path(meta['baseline_library']).parent,
                ROOT/'test/test_density_batch_c_api.f90',*libraries,'-o',exe])
            run([exe],env=env)


if __name__=='__main__':unittest.main()
