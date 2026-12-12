# SPDX-License-Identifier: MIT
"""Generated signal splines: all overloads, native contracts and Python coordinates."""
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
from scifort._signal_splines import SIGNAL_SPLINE_GROUPS
import test_quadrature_c_api as fixture


def linear_reference(function,x,**options):
    x=np.asarray(x,dtype=np.complex128 if np.iscomplexobj(x) else np.float64)
    return (function(x.real,**options)+1j*function(x.imag,**options)
            if np.iscomplexobj(x) else function(x,**options))


def reference2d(coeff,rows,cols,degree):
    rows,cols=np.broadcast_arrays(rows,cols)
    shape=rows.shape
    coords=np.array([rows.reshape(-1),cols.reshape(-1)])
    def evaluate(a):return ndimage.map_coordinates(a,coords,order=degree,mode='mirror',prefilter=False)
    value=linear_reference(evaluate,coeff)
    return value.reshape(shape) if shape else value[0]


class SignalSplineTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in SIGNAL_SPLINE_GROUPS)
    build_label='signal-spline-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in SIGNAL_SPLINE_GROUPS}
        cls.api=Signal(cls.groups)

    def assert_values(self,actual,expected,atol=3e-12):
        np.testing.assert_allclose(actual,expected,rtol=3e-12,atol=atol)

    def test_one_dimensional_coefficients_evaluation_and_layouts(self):
        x=np.sin(np.arange(35.)*.31)+np.arange(35.)/20
        for xx in (x,x[::-1],x.astype('>f8'),x*(1+.3j)):
            for prefix in ('c','q'):
                coeff=getattr(self.api,prefix+'spline1d')(xx)
                expected=linear_reference(getattr(signal,prefix+'spline1d'),xx)
                self.assert_values(coeff,expected)
                for coords in (1.25,np.array([-2.,0.,.25,12.3,40.]),
                               np.arange(12.).reshape(2,2,3)/3,np.empty((0,2))):
                    for dx in (1.,-.5):
                        q=np.asarray(coords)
                        f=getattr(signal,prefix+'spline1d_eval')
                        def evaluate(a):return f(a,q.reshape(-1),dx=dx,x0=.3).reshape(q.shape)
                        expected=linear_reference(evaluate,coeff)
                        actual=getattr(self.api,prefix+'spline1d_eval')(coeff,coords,dx=dx,x0=.3)
                        self.assert_values(actual,expected)
        for xx in (x,x*(1+.3j)):
            self.assert_values(self.api.cspline1d(xx,lamb=1.),
                linear_reference(signal.cspline1d,xx,lamb=1.),atol=2e-11)
        self.assert_values(self.api.cspline1d_eval([2.],[-100.,0.,100.]),[2.,2.,2.])

    def test_two_dimensional_coefficients_filters_and_complex_linearity(self):
        r,c=np.indices((77,83));image=np.sin(.15*r)+np.cos(.12*c)
        for name,tolerance in (('cspline2d',3e-6),('qspline2d',3e-6),('spline_filter',3e-5)):
            for x in (image,image[::-1,::2],image.astype('>f8'),image*(1+.2j)):
                actual=getattr(self.api,name)(x)
                expected=linear_reference(getattr(signal,name),x)
                # Native boundary truncation follows its existing public tolerances.
                self.assert_values(actual,expected,atol=tolerance)
        self.assert_values(self.api.cspline2d(image,lamb=5.),signal.cspline2d(image,lamb=5.),atol=3e-6)
        for name in ('cspline2d','qspline2d'):
            self.assert_values(getattr(self.api,name)([[2.]]),[[2.]])

    def test_two_dimensional_coordinates_broadcasting_and_grids(self):
        a=np.arange(63.).reshape(7,9)/20
        for coeff in (a,a*(1+.3j)):
            for prefix,degree in (('c',3),('q',2)):
                evaluate=getattr(self.api,prefix+'spline2d_eval')
                cases=((.25,2.5),([-2.,0.,3.,9.],.5),
                    (np.arange(6.).reshape(2,3)/2,np.array([0.,1.,10.])),
                    (np.arange(12.).reshape(2,2,3)/2,np.array([0.,1.,10.])),
                    (np.empty((0,2)),np.empty((0,2))))
                for rows,cols in cases:self.assert_values(evaluate(coeff,rows,cols),reference2d(coeff,rows,cols,degree))
                rows=np.array([-2.,0.,3.,9.]);cols=np.array([-.5,1.,10.])
                grid=getattr(self.api,prefix+'spline2d_grid')(coeff,rows,cols)
                self.assert_values(grid,reference2d(coeff,rows[:,None],cols[None,:],degree))
                self.assertEqual(getattr(self.api,prefix+'spline2d_grid')(coeff,[],cols).shape,(0,3))

    def test_every_raw_overload_and_exact_buffers(self):
        count=0;x=np.sin(np.arange(12.)/3)
        image=np.sin(np.arange(77.)[:,None]/7)+np.cos(np.arange(83.)[None,:]/8)
        for group in SIGNAL_SPLINE_GROUPS:
            entries=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())['entries']
            for entry in entries:
                name=entry['name'];options={};complex_value='complex' in name or name.startswith('symmetric_iir')
                if group=='signal_spline':
                    if '_coeff_' in name:options=dict(signal=x*(1+.2j) if complex_value else x,n_value1=x.size)
                    else:
                        options=dict(cj=x*(1+.2j) if complex_value else x,newx=.25)
                        if not name.endswith('_scalar'):options.update(newx=[-.5,.25,3.],n_value1=3)
                elif group=='signal_spline2d':
                    if name.startswith('symmetric_iir'):
                        options=dict(signal=x.astype(complex),r=.2,eps=1e-9,n_value1=x.size)
                        options['omega' if name.endswith('2') else 'gain']=1.
                    else:options=dict(signal=image*(1+.2j) if complex_value else image,n_value1=77,n_value2=83)
                else:
                    coeff=np.arange(63.).reshape(7,9)/20
                    if complex_value:coeff=coeff*(1+.2j)
                    options=dict(coeff=coeff,rows=1.25,cols=2.5)
                    if '_grid_' in name:options.update(rows=[.5,1.25,4.],cols=[1.,3.],n_value1=3,n_value2=2)
                    elif name.endswith('_vector'):options.update(rows=[.5,1.25,4.],cols=[1.,3.,7.],n_value1=3)
                    elif name.endswith('_matrix'):options.update(rows=[[.5,1.25],[4.,5.]],cols=[[1.,3.],[7.,8.]],n_value1=2,n_value2=2)
                result=getattr(self.groups[group],name)(**options)
                self.assertEqual(result.status,0,(group,name,result.status));count+=1
                if group=='signal_spline2d_eval':
                    rows=np.asarray(options['rows'])-1;cols=np.asarray(options['cols'])-1
                    if '_grid_' in name:rows=rows[:,None];cols=cols[None,:]
                    self.assert_values(result.outputs['value'],reference2d(options['coeff'],rows,cols,3 if name.startswith('c_') else 2))
        self.assertEqual(count,36)
        self.assertEqual(self.groups['signal_spline'].cubic_coeff_real(signal=x,n_value1=1).status,9)

    def test_symmetric_helpers_and_scalar_guards(self):
        x=np.sin(np.arange(128.)/3)
        self.assert_values(self.api.symmetric_iir1(x,.2,.5,1e-10),
            signal.symiirorder1(x,.5,.2,precision=1e-10),atol=3e-10)
        self.assert_values(self.api.symmetric_iir2(x,.2,1.,1e-10),
            signal.symiirorder2(x,.2,1.,precision=1e-10),atol=3e-10)
        for name,options in (('symmetric_iir1',dict(r=.2,gain=.5,eps=0.)),
                             ('symmetric_iir2',dict(r=.2,omega=1.,eps=0.))):
            fn=getattr(self.api,name)
            self.assert_values(fn(x,**options),fn(x,**dict(options,eps=-1.)))
            for field,values in dict(r=[1.,-1.,np.inf,np.nan],eps=[np.inf,np.nan]).items():
                for value in values:
                    with self.assertRaises(ValueError):fn(x,**dict(options,**{field:value}))
        raw=self.groups['signal_spline2d'];out=np.full(x.size,17+3j)
        r=raw.symmetric_iir2(signal=x.astype(complex),r=0.,omega=1.,eps=1e-8,n_value1=x.size,out={'value':out})
        self.assertEqual(r.status,9);np.testing.assert_array_equal(out,17+3j)
        for xx in ([],[1.]):
            with self.assertRaises(ValueError):self.api.symmetric_iir2(xx,.2,1.,1e-8)
        with self.assertRaises(ValueError):self.api.symmetric_iir2(x,.2,0.,1e-8)
        with self.assertRaises(ValueError):self.api.symmetric_iir1([],0.,1.,1e-8)

    def test_invalid_inputs_protected_outputs_and_concurrency(self):
        for action in (lambda:self.api.cspline1d([]),lambda:self.api.qspline1d([1.,2.],lamb=1.),
            lambda:self.api.cspline1d([1.,np.nan]),lambda:self.api.cspline1d([1.,2.],lamb=1.),
            lambda:self.api.cspline1d_eval([],1.),lambda:self.api.cspline1d_eval([1.],1.,dx=0.),
            lambda:self.api.cspline2d(np.empty((0,3))),lambda:self.api.cspline2d_eval([[1.]],np.nan,0.),
            lambda:self.api.qspline2d_eval([[1.]],1+1j,0.),lambda:self.api.cspline2d_grid([[1.]],1.,[0.])):
            with self.assertRaises((ValueError,TypeError)):action()
        out=np.full(3,17+3j)
        r=self.groups['signal_spline'].cubic_coeff_complex(signal=np.array([1.,np.nan,2.],complex),
            n_value1=3,out={'value':out})
        self.assertEqual(r.status,1);np.testing.assert_array_equal(out,17+3j)
        x=np.sin(np.arange(35.)/3);image=np.sin(np.arange(30.)[:,None]/4)+np.cos(np.arange(35.)[None,:]/5)
        base=self.api.cspline1d(x,lamb=1.);filtered=self.api.spline_filter(image)
        def work(k):return self.api.cspline1d((k+1)*x,lamb=1.),self.api.spline_filter((k+1)*image)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for k,(coeff,result) in enumerate(pool.map(work,range(12))):
                self.assert_values(coeff,(k+1)*base,atol=3e-10)
                self.assert_values(result,(k+1)*filtered,atol=3e-10)

    def test_native_regressions(self):
        names=('test_signal_spline','test_signal_spline2d','test_signal_spline2d_eval',
               'test_signal_spatial','test_signal_spatial_public')
        for name in names:
            text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii');lines=[];skip=False
            for line in text.splitlines():
                if skip:skip=line.rstrip().endswith('&');continue
                if re.match(r'\s*use scifort_signal\s*,',line,re.I):
                    skip=line.rstrip().endswith('&')
                    lines+=['    use scifort_signal_spline','    use scifort_signal_spline2d',
                            '    use scifort_signal_spline2d_eval','    use scifort_signal_spatial']
                    if 'use scifort_kinds' not in text:lines+=['    use scifort_kinds, only: dp']
                else:lines.append(line)
            source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n',encoding='ascii')
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in SIGNAL_SPLINE_GROUPS)
        def call(symbol,values):
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1])
            return symbol+'('+','.join(values[n] for n in params)+');'
        evaluate=call('scifort_signal_spline2d_eval_c_eval_real_scalar',dict(n_coeff1='2',n_coeff2='2',
            coeff='coeff',rows='1',cols='1',status='&status',value='&value'))
        invalid=call('scifort_signal_spline2d_symmetric_iir2',dict(n_signal1='3',n_value1='3',
            signal='x',r='0',omega='1',eps='.01',status='&status',value='y'))
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in SIGNAL_SPLINE_GROUPS)
        text+='''
#include <math.h>
int main(void){int status=0;double coeff[4]={2,2,2,2},value=0;
double x[6]={1,0,2,0,3,0},y[6]={17,17,17,17,17,17};
'''+evaluate+'''
if(status || fabs(value-2)>1e-12) return 1;
'''+invalid+'''
if(status!=9 || y[0]!=17 || y[5]!=17) return 2;
return 0;}
'''
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_splines.c');source.write_text(text,encoding='ascii')
            exe=self.folder/(compiler+'_splines.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
