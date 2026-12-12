# SPDX-License-Identifier: MIT
"""All spatial/IIR/smoother overloads, dtype conventions and native regressions."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage, signal
from build_library import ROOT
from scifort import _generated
from scifort.signal import Signal
from scifort._spatial_filters import SPATIAL_FILTER_GROUPS, WhittakerResult
import test_quadrature_c_api as fixture


def separated(x,hrow,hcol):
    return ndimage.convolve1d(ndimage.convolve1d(x,hrow,axis=1,mode='reflect'),
                              hcol,axis=0,mode='reflect')


def iir_reference(order,x,**options):
    x=np.asarray(x)
    if x.ndim==2:return np.array([iir_reference(order,row,**options) for row in x])
    f=getattr(signal,'symiirorder'+str(order))
    if np.iscomplexobj(x):return f(x.real.copy(),**options)+1j*f(x.imag.copy(),**options)
    return f(x.copy(),**options)


def penalized(x,lamb,order,weights=None):
    w=np.ones(len(x)) if weights is None else np.asarray(weights)
    d=np.diff(np.eye(len(x)),n=order,axis=0)
    return np.linalg.solve(np.diag(w)+lamb*d.T@d,w*np.where(w>0,x,0))


class SpatialFilterTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in SPATIAL_FILTER_GROUPS)
    build_label='spatial-filter-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in SPATIAL_FILTER_GROUPS}
        cls.api=Signal(cls.groups)

    def assert_values(self,actual,expected,atol=3e-11):
        np.testing.assert_allclose(actual,expected,atol=atol,rtol=3e-11)

    def test_order_filters_ranks_dtypes_layouts_and_empty(self):
        for rank in (1,2,3):
            shape=(5,)*rank;values=(np.arange(5**rank)*17%23).reshape(shape)
            footprint=np.ones((3,)*rank,dtype=bool);footprint.flat[0]=False
            for x in (values,values.astype(float),values.astype('>i4'),values.astype('>f8')):
                x=x[tuple(slice(None,None,-1) for _ in range(rank))]
                for domain in (footprint,footprint.astype(int),footprint.astype(float)*2):
                    for k in (0,int(footprint.sum())//2,int(footprint.sum())-1):
                        actual=self.api.order_filter(x,domain,k)
                        reference=x.astype(np.int64 if x.dtype.kind=='i' else np.float64)
                        self.assert_values(actual,signal.order_filter(reference,domain,k))
                        self.assertEqual(actual.dtype.kind,'i' if x.dtype.kind=='i' else 'f')
            self.assertEqual(self.api.order_filter(np.empty((0,)*rank),np.ones((1,)*rank),0).shape,(0,)*rank)
        for action in (lambda:self.api.order_filter([1,2],[1,1],0),
                       lambda:self.api.order_filter([1,2],[0,0,0],0),
                       lambda:self.api.order_filter([1,2],[1],1),
                       lambda:self.api.order_filter([1+1j],[1],0),
                       lambda:self.api.order_filter([2**40],[1],0)):
            with self.assertRaises((ValueError,TypeError)):action()

    def test_every_raw_overload(self):
        seen=set();x=np.arange(20.).reshape(4,5)/7
        for group in SPATIAL_FILTER_GROUPS:
            entries=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())['entries']
            for entry in entries:
                name=entry['name']
                if name.startswith('order_'):
                    _,kind,mask_kind,rank=name.split('_');rank=int(rank[0])
                    a=(np.arange(5**rank)*7%19).reshape((5,)*rank)
                    if kind=='real':a=a.astype(float)
                    mask=np.ones((3,)*rank,dtype=float if mask_kind=='real' else int)
                    options=dict(x=a,domain=mask,rank=1);expected=signal.order_filter(a,mask,1)
                elif name.startswith('sep_'):
                    _,kind,row,col=name.split('_')
                    a=x.astype(int) if kind=='int' else x*(1+.2j) if kind=='complex' else x
                    hr=np.array([1.,2.,1.])*(1+.3j) if row=='complex' else np.array([1.,2.,1.])
                    hc=np.array([.2,1.,.2])*(1-.2j) if col=='complex' else np.array([.2,1.,.2])
                    options=dict(x=a,hrow=hr,hcol=hc)
                    dtype=complex if any(np.iscomplexobj(v) for v in (a,hr,hc)) else float
                    expected=separated(a.astype(dtype),hr,hc)
                elif name.startswith('symiirorder'):
                    a=np.sin(np.arange(80.)/3)
                    if 'complex' in name:a=a*(1+.2j)
                    if name.endswith('2d'):a=np.array([a,2*a])
                    second=name.startswith('symiirorder2')
                    params=dict(r=.2,omega=1.) if second else dict(c0=.5,z1=.2)
                    options=dict(signal=a,precision=1e-10,**params)
                    expected=iir_reference(2 if second else 1,a,precision=1e-10,**params)
                else:
                    a=np.sin(np.arange(35.)/3);options=dict(signal=a,lamb=5.,order=2)
                    expected=penalized(a,5.,2)
                options.update({'n_value'+str(i+1):n for i,n in enumerate(expected.shape)})
                r=getattr(self.groups[group],name)(**options)
                self.assertEqual(r.status,0,(group,name,r))
                self.assert_values(r.outputs['value'],expected)
                if name=='whittaker_henderson':
                    self.assertEqual(r.outputs['value_used1'],len(a));self.assertEqual(r.outputs['penalty'],5.)
                seen.add((group,name))
        self.assertEqual(len(seen),39)

    def test_separable_filters_mixed_types_long_taps_and_boundaries(self):
        a=np.arange(12).reshape(3,4)
        for x in (a,a.astype('>i4'),a.astype('>f8'),a*(1+.3j)):
            for hr in ([1.,2.,3.],[1.+.2j,2.,1.-.3j]):
                for hc in ([1.],[1.,2.,3.,2.,1.]):
                    actual=self.api.sepfir2d(x[::-1],hr,hc)
                    dtype=complex if np.iscomplexobj(x) or np.iscomplexobj(hr) else float
                    self.assert_values(actual,separated(x[::-1].astype(dtype),hr,hc))
        for hr,hc in (([],[1]),([1,2],[1]),([1],[1,2])):
            with self.assertRaises(ValueError):self.api.sepfir2d(a,hr,hc)

    def test_symmetric_iir_convergence_parameters_and_rows(self):
        x=np.sin(np.arange(80.)/3)
        for a in (x,x[::-1],x.astype('>f8'),x*(1+.3j),np.array([x,2*x])):
            for order in (1,2):
                params=dict(r=.2,omega=1.) if order==2 else dict(c0=.5,z1=.2)
                actual=getattr(self.api,'symiirorder'+str(order))(a,precision=1e-10,**params)
                self.assert_values(actual,iir_reference(order,a,precision=1e-10,**params))
        self.assert_values(self.api.symiirorder2([3.],0.,0.),[3.])
        self.assert_values(self.api.symiirorder1(x,.5,.2,precision=0.),self.api.symiirorder1(x,.5,.2))
        for action in (lambda:self.api.symiirorder1([],1.,.2),
                       lambda:self.api.symiirorder1([1.,2.],1.,.9),
                       lambda:self.api.symiirorder2(x,.2,0.),
                       lambda:self.api.symiirorder2(x,1.,1.),
                       lambda:self.api.symiirorder1(x,1.,.2,precision=np.nan),
                       lambda:self.api.symiirorder1([1.,np.inf],1.,.2)):
            with self.assertRaises(ValueError):action()

    def test_whittaker_fixed_penalty_reml_missing_values_and_capacity(self):
        x=np.sin(np.arange(35.)/3)+np.cos(np.arange(35.)*1.7)/5
        for p in (1,2,4):
            for lamb in (0.,.2,5.,100.):
                r=self.api.whittaker_henderson(x,lamb,order=p)
                self.assertIsInstance(r,WhittakerResult);self.assertEqual(r.lamb,lamb)
                self.assert_values(r.x,penalized(x,lamb,p),atol=2e-10)
        w=np.ones(35);w[8:12]=0.;missing=x.copy();missing[8:12]=np.nan
        r=self.api.whittaker_henderson(missing,5.,weights=w)
        self.assert_values(r.x,penalized(missing,5.,2,w))
        fitted=self.api.whittaker_henderson(x)
        self.assertTrue(np.isfinite(fitted.lamb) and fitted.lamb>0)
        self.assert_values(fitted.x,self.api.whittaker_henderson(x,fitted.lamb).x)
        fitted=self.api.whittaker_henderson(missing,weights=w)
        self.assert_values(fitted.x,self.api.whittaker_henderson(missing,fitted.lamb,weights=w).x)
        raw=self.groups['signal_whittaker']
        r=raw.whittaker_henderson(x,lamb=5.,n_value1=3)
        self.assertEqual(r.status,9);self.assertEqual(r.outputs['value_used1'],35)
        r=raw.whittaker_henderson(x,lamb=5.,n_value1=40)
        self.assertEqual(r.status,0);self.assertEqual(r.outputs['value_used1'],35)
        self.assert_values(r.outputs['value'][:35],penalized(x,5.,2))
        for options in (dict(lamb=-1.),dict(order=0),dict(weights=[1.]),
                        dict(weights=np.zeros(35)),dict(lamb=np.nan)):
            with self.assertRaises(ValueError):self.api.whittaker_henderson(x,**options)

    def test_logical_codes_error_buffers_and_concurrent_calls(self):
        raw=self.groups['signal_spatial'];x=np.arange(6.).reshape(2,3)
        r=raw.order_real_logical_2d(x,np.array([[2]],int),0,n_value1=2,n_value2=3)
        self.assertEqual(r.status,9)
        out=np.full(x.shape,17+3j,order='F')
        r=raw.sep_complex_real_real(x.astype(complex),[1.,2.],[1.],n_value1=2,n_value2=3,out={'value':out})
        self.assertEqual(r.status,1);np.testing.assert_array_equal(out,17+3j)
        z=np.sin(np.arange(80.)/3)
        base=self.api.whittaker_henderson(z,5.).x
        automatic=self.api.whittaker_henderson(z)
        def work(k):return (self.api.whittaker_henderson(k*z,5.).x,
            self.api.symiirorder1(k*z,.5,.2),self.api.order_filter(k*x,[[True]],0),
            self.api.whittaker_henderson(z))
        with ThreadPoolExecutor(max_workers=4) as pool:
            for k,(smooth,recursive,ordered,fit) in enumerate(pool.map(work,range(12))):
                self.assert_values(smooth,k*base)
                self.assert_values(recursive,k*self.api.symiirorder1(z,.5,.2))
                self.assert_values(ordered,k*x)
                self.assert_values(fit.x,automatic.x)
                self.assertEqual(fit.lamb,automatic.lamb)

    def test_native_regressions(self):
        for name in ('test_signal_spatial','test_signal_spatial_public','test_signal_whittaker_reml'):
            text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii');lines=[];skip=False
            for line in text.splitlines():
                if skip:skip=line.rstrip().endswith('&');continue
                if re.match(r'\s*use scifort_signal\s*,',line,re.I):
                    skip=line.rstrip().endswith('&');lines+=['    use scifort_signal_spatial']
                    if 'use scifort_kinds' not in text:lines+=['    use scifort_kinds, only: dp']
                else:lines.append(line)
            source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n')
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in SPATIAL_FILTER_GROUPS)
        def call(symbol,values):
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1])
            return symbol+'('+','.join(values[n] for n in params)+');'
        c=call('scifort_signal_spatial_order_real_logical_1d',dict(n_x1='3',n_domain1='1',
            n_value1='3',x='x',domain='mask',rank='0',value='y',status='&status'))
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in SPATIAL_FILTER_GROUPS)
        text+='\nint main(void){int status=0,mask[1]={1};double x[3]={1,2,3},y[3]={0};\n'+c
        text+='\nif(status || y[0]!=1 || y[2]!=3)return 1;\nmask[0]=2;\n'+c
        text+='\nif(status!=9)return 2;\nreturn 0;\n}\n'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_spatial.c');source.write_text(text)
            exe=self.folder/(compiler+'_spatial.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
