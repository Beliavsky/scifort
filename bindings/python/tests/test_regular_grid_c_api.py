# SPDX-License-Identifier: MIT
"""Native/C/Python real and complex rectilinear interpolation agreement."""
import copy
import os
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.interpolate import RegularGridInterpolator as ReferenceGrid
from scipy.sparse.linalg import spsolve
from scifort import _generated
from scifort.interpolate import Interpolation
from scifort._regular_grid import REGULAR_GRID_GROUPS, _axis_handles
import test_quadrature_c_api as fixture

GROUPS = ('interpolate_polynomial_ownership',)+REGULAR_GRID_GROUPS


class RegularGridTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('GRID_BUILD_LABEL', 'regular-grid-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def near(self, actual, expected, tolerance=3e-11):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def test_dimensions_channels_linear_nearest_and_layouts(self):
        for dimension in range(1,7):
            axes = [np.array([-1., .2, 1.3]) for _ in range(dimension)]
            axes[-1] = axes[-1][::-1]
            mesh = np.meshgrid(*axes,indexing='ij')
            base = sum((k+1)*x for k,x in enumerate(mesh))
            points = np.linspace(-.8,1.,6*dimension).reshape(2,3,dimension)
            for complex_ in (False,True):
                values = base*(1+2j) if complex_ else base
                for channels in (None,1,2):
                    data = values if channels is None else np.stack(
                        [values+k for k in range(channels)],axis=-1)
                    for method in ('linear','nearest'):
                        reference = ReferenceGrid(axes,data,method=method)
                        with self.api.regular_grid_interpolator(axes,data,method=method) as p:
                            self.assertTrue(p.valid)
                            self.assertEqual((p.dimensions,p.channels),(dimension,channels or 1))
                            self.near(p(points),reference(points))
                            self.near(self.api.interpn(axes,data,points,method=method),reference(points))
                            expected = reference(points[0,0][None,:])[0]
                            self.near(p(points[0,0]),expected)
                            self.assertEqual(p(np.empty((0,dimension))).shape,
                                             (0,)+(() if channels is None else (channels,)))
        x=np.linspace(-1,1,8)
        for data in (x.astype('>f8'),np.repeat(x,2)[::2]):
            with self.api.regular_grid_interpolator([x],data) as p:
                self.near(p(np.array([[.1],[.4]])),[.1,.4])

    def test_spline_derivatives_and_nonmutating_overrides(self):
        for method,degree in (('slinear',1),('cubic',3),('quintic',5)):
            for dimension in (1,2,3):
                axes = [np.linspace(-1,1,degree+2) for _ in range(dimension)]
                axes[-1] = axes[-1][::-1]
                mesh = np.meshgrid(*axes,indexing='ij')
                base = sum(x if degree==1 else x*x for x in mesh)
                points = np.array([[-.4]*dimension,[.3]*dimension])
                for complex_ in (False,True):
                    data = base*(1+.4j) if complex_ else base
                    with self.api.regular_grid_interpolator(axes,data,method=method) as p:
                        reference=ReferenceGrid(axes,data,method=method,solver=spsolve)
                        self.near(p(points),reference(points),3e-9)
                        nu=[1]+[0]*(dimension-1)
                        self.near(p(points,nu=nu),reference(points,nu=nu),3e-8)
                        self.near(p(points,nu=[degree+1]+[0]*(dimension-1)),0.,3e-9)
                        result,code=p(points,nu=[],return_status=True)
                        self.assertEqual(code,1)
                        self.assertTrue(np.isnan(result).all())
                        if dimension>1:
                            nu=[1,1]+[0]*(dimension-2)
                            self.near(p(points,nu=nu),0.,3e-8)
                    with self.api.regular_grid_interpolator(axes,data) as linear:
                        before=linear(points)
                        self.near(linear(points,method=method,nu=[0]*dimension),reference(points),3e-9)
                        self.near(linear(points),before)
                        value,code=linear(points,nu=[0]*dimension,return_status=True)
                        self.assertEqual(code,1)
                        self.assertTrue(np.isnan(value).all())

    def test_pchip_real_only_and_invalid_controls(self):
        for dimension in (1,2,3):
            axes=[np.linspace(-1,1,5) for _ in range(dimension)]
            mesh=np.meshgrid(*axes,indexing='ij')
            data=np.exp(sum((k+1)*x for k,x in enumerate(mesh)))
            q=np.array([[-.7]*dimension,[.4]*dimension])
            with self.api.regular_grid_interpolator(axes,data,method='pchip') as p:
                self.near(p(q),ReferenceGrid(axes,data,method='pchip')(q),2e-10)
            with self.assertRaises(ValueError):
                self.api.regular_grid_interpolator(axes,data.astype(complex),method='pchip')
        for axes,data,options in (([[0,0]],[1,2],{}),([[0,np.nan]],[1,2],{}),
                                 ([[]],[],{}),([[0,1]],[1,2],dict(method='cubic')),
                                 ([[0,1]],[1,2],dict(method='unknown'))):
            with self.assertRaises(ValueError):
                self.api.regular_grid_interpolator(axes,data,**options)
        with self.api.regular_grid_interpolator([[0,1]],[0,1]) as p:
            for nu in ([],[-1],[0,0]):
                values,code=p([[.2]],nu=nu,return_status=True)
                self.assertEqual(code,1)
                self.assertTrue(np.isnan(values).all())
            with self.assertRaises((TypeError,ValueError)):
                p([[.2]],nu=[.5])

    def test_bounds_partial_results_nan_infinity_and_singletons(self):
        for complex_ in (False,True):
            data=np.array([0.,2.])*(1+2j if complex_ else 1)
            with self.api.regular_grid_interpolator([[0,1]],data) as p:
                values,code=p([[.2],[2.],[.4]],return_status=True)
                self.assertEqual(code,2)
                self.near(values[[0,2]],data[1]*np.array([.2,.4]))
                self.assertTrue(np.isnan(values[1]))
                with self.assertRaises(ValueError):p([[.2],[2.]])
                nan,code=p([[np.nan]],return_status=True)
                self.assertEqual(code,0)
                self.assertTrue(np.isnan(nan).all())
            fill=8+3j if complex_ else 8
            with self.api.regular_grid_interpolator([[0,1]],data,bounds_error=False) as p:
                values,code=p([[2.]],return_status=True)
                self.assertEqual(code,0)
                self.assertTrue(np.isnan(values).all())
            with self.api.regular_grid_interpolator([[0,1]],data,bounds_error=False,fill_value=fill) as p:
                self.near(p([[-1.],[np.inf]]),[fill,fill])
            with self.api.regular_grid_interpolator([[0,1]],data,bounds_error=False,
                    fill_value=fill,extrapolate=True) as p:
                self.near(p([[2.]]),[2*data[1]])
            with self.api.regular_grid_interpolator([[0],[0,1]],data.reshape(1,2),
                    bounds_error=False,extrapolate=True) as p:
                self.near(p([[100.,2.],[-3.,-.5]]),data[1]*np.array([2.,-.5]))

    def test_all_raw_methods_axis_records_capacities_and_failure_preservation(self):
        axes=[np.array([0.,1.])]
        for complex_ in (False,True):
            data=np.array([0.,2.])*(1+1j if complex_ else 1)
            with self.api.regular_grid_interpolator(axes,data) as p:
                raw=p._raw
                for name,x,counts in (('evaluate_one',[.3],{}),
                    ('evaluate_channels',[.3],dict(n_result1=1)),
                    ('evaluate_values',[[.3],[.6]],dict(n_result1=2)),
                    ('evaluate_many',[[.3],[.6]],dict(n_result1=2,n_result2=1))):
                    result=getattr(raw,name)(p._handle,x,**counts)
                    self.assertEqual((result.status,result.outputs['native_code']),(0,0))
                    self.near(np.asarray(result.outputs['values']).ravel(),
                              data[1]*np.array([.3] if name in ('evaluate_one','evaluate_channels') else [.3,.6]))
                probe=raw.evaluate_many(p._handle,[[.3],[.6]])
                self.assertEqual(probe.status,9)
                self.assertEqual((probe.outputs['used_result1'],probe.outputs['used_result2']),(2,1))
                before=p([[.2]])
                with _axis_handles(self.groups,[[0.,0.]]) as handles:
                    result=raw.construct(axes=handles,values=data,values_shape=[2],destination=p._handle)
                    self.assertEqual((result.status,result.outputs['native_code']),(1,1))
                self.near(p([[.2]]),before)
        with _axis_handles(self.groups,[[0.,np.nan]]) as handles:
            raw=self.groups['interpolate_grid_axis']
            probe=raw.points(handles[0])
            self.assertEqual((probe.status,probe.outputs['used']),(9,2))
            result=raw.points(handles[0],p=2)
            self.assertEqual(result.status,0)
            self.assertEqual(result.outputs['values'][0],0.)
            self.assertTrue(np.isnan(result.outputs['values'][1]))
        owner=self.groups['interpolate_polynomial_ownership'].grid_axis_create().outputs['handle']
        try:
            empty=self.groups['interpolate_grid_axis'].points(owner)
            self.assertEqual(empty.status,0)
            self.assertEqual(empty.outputs['values'].size,0)
        finally:owner.close()
        with self.api.regular_grid_interpolator([[0,1]],[[0,2],[1,3]]) as p:
            for name,x,counts in (('evaluate_one',[.3],{}),
                                  ('evaluate_values',[[.3]],dict(n_result1=1))):
                result=getattr(p._raw,name)(p._handle,x,**counts)
                self.assertEqual((result.status,result.outputs['native_code']),(0,1))
                self.assertTrue(np.isnan(result.outputs['values']).all())

    def test_interpn_copying_shapes_aliasing_and_lifetimes(self):
        x=np.linspace(-1,1,7)
        for complex_ in (False,True):
            data=x*(1+2j if complex_ else 1)
            q=np.array([[.2],[.6]])
            self.near(self.api.interpn([x],data,q),q[:,0]*(1+2j if complex_ else 1))
            values,code=self.api.interpn([x],data,[[.2],[2.]],return_status=True)
            self.assertEqual(code,2)
            self.near(values[0],.2*(1+2j if complex_ else 1))
            self.assertTrue(np.isnan(values[1]))
            result,code=self.api.interpn([[0,0]],[1+1j,2+2j] if complex_ else [1,2],
                                         [[.2]],return_status=True)
            self.assertEqual((code,result.shape),(1,(1,0)))
        # Query/data share storage; the high-level layer supplies distinct buffers.
        self.near(self.api.interpn([x],x,x.reshape(-1,1)),x)
        axes=x.copy();data=x.copy()
        with self.api.regular_grid_interpolator([axes],data) as p:
            axes[:]=99;data[:]=88
            self.near(p([[.2],[.6]]),[.2,.6])
            with ThreadPoolExecutor(max_workers=4) as pool:
                values=list(pool.map(lambda q:p([q]),np.linspace(-.8,.8,12)))
            self.near(values,np.linspace(-.8,.8,12))
            with self.assertRaises(TypeError):copy.copy(p)
        self.assertFalse(p.valid)
        with self.assertRaises(ValueError):p([.2])

    def test_native_provider_programs(self):
        for stem in ('test_interpolate_regular_grid','test_interpolate_tensor_grid',
                     'test_interpolate_regular_grid_optional_nu'):
            exe=self.folder/(stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,
                fixture.ROOT/('test/'+stem+'.f90'),*self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        headers=['scifort_generated_'+g+'.h' for g in GROUPS]
        text='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)

        def call(group,name,**changes):
            symbol=('scifort_interpolate_'+name if group=='interpolate_polynomial_ownership'
                    else 'scifort_'+group+'_'+name)
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',text)[1]
            names=re.findall(r'\barg_(\w+)\b',parameters)
            args=dict(handle='&a',points='axis',n='2',destination='g',state='a',self='g',
                axes='axes',n_axes1='1',values='out',values_shape='shape',n_values1='2',n_shape1='1',
                x='point',n_x1='1',n_x2='1',n_result1='1',n_result2='1',
                has_method='0',method='0',has_bounds_error='0',bounds_error='0',
                has_fill_value='0',fill_value='0',has_extrapolate='0',extrapolate='0',
                has_nu='0',nu='nu',n_nu1='1',status='&status',native_code='&code',
                used_result1='&rows',used_result2='&columns')
            args.update(changes)
            return symbol+'('+','.join(args[n] for n in names)+');'

        owner='interpolate_polynomial_ownership';real='interpolate_regular_grid_real'
        comp='interpolate_regular_grid_complex'
        lines=['\n'.join('#include "'+h+'"' for h in headers),'int main(void){',
            'void *a=0,*g=0,*z=0,*axes[1];int status,code,rows,columns,shape[1]={2},nu[1]={0};',
            'double axis[2]={0,1},data[2]={0,2},complexdata[4]={0,0,2,4},point[1]={.25},out[2];',
            call(owner,'grid_axis_create'), 'if(status)return 1;',
            call('interpolate_grid_axis','from_values',destination='a'), 'if(status)return 2;',
            'axes[0]=a;',call(owner,'regular_grid_real_create',handle='&g'),
            call(real,'construct',values='data'), 'if(status||code)return 3;',
            call(real,'evaluate_one'), 'if(status||code||out[0]!=.5)return 4;',
            'out[0]=1234;',call(real,'evaluate_many',n_result1='0',n_result2='0'),
            'if(status!=9||rows!=1||columns!=1||out[0]!=1234)return 5;',
            'axes[0]=0;',call(real,'construct',values='data'), 'if(status!=9)return 6;',
            'axes[0]=a;',call(real,'evaluate_one'), 'if(status||code||out[0]!=.5)return 7;',
            call(owner,'regular_grid_complex_create',handle='&z'),
            call(comp,'construct',destination='z',values='complexdata',fill_value='complexdata'),
            'if(status||code)return 8;',call(comp,'evaluate_one',self='z'),
            'if(status||code||out[0]!=.5||out[1]!=1)return 9;',
            call(owner,'regular_grid_complex_destroy',handle='&z'),
            call(owner,'regular_grid_real_destroy',handle='&g'),
            call(owner,'grid_axis_destroy'),'return 0;}']
        source=self.folder/'regular-grid-client.c'
        source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler)
            if tool:
                exe=self.folder/(compiler+'-regular-grid.exe')
                fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)
