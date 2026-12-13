# SPDX-License-Identifier: MIT
"""Generated ND-spline interfaces and shared plan ownership."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage
from build_library import ROOT
from scifort import _generated
from scifort.ndimage import NDImage
import test_quadrature_c_api as fixture

GROUPS=('spline_nd_ownership','spline_nd','spline_nd_plan','spline_nd_tensor')


class RecordingGroup:
    def __init__(self,group,name,called):self.group,self.name,self.called=group,name,called

    def __getattr__(self,name):
        method=getattr(self.group,name)
        def invoke(*args,**kwargs):
            self.called.add((self.name,name))
            return method(*args,**kwargs)
        return invoke


class NDSplineTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label='nd-spline-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.called=set()
        cls.groups={g:RecordingGroup(getattr(_generated,g[0].upper()+g[1:])(cls.library),g,cls.called)
                    for g in GROUPS}
        cls.nd=NDImage(cls.groups)

    def assert_values(self,actual,expected,atol=3e-11):
        np.testing.assert_allclose(actual,expected,atol=atol,rtol=3e-11)

    def test_initial_plan_and_rank_dispatch(self):
        x=np.arange(12.).reshape((3,4),order='F')
        raw=self.groups['spline_nd']
        r=raw.cubic_real(x=x.ravel(order='F'),x_shape=np.array(x.shape,np.intc),
            y_shape=np.array(x.shape,np.intc),n_y=x.size)
        self.assertEqual(r.status,0)
        self.assert_values(r.outputs['y'].reshape(x.shape,order='F'),ndimage.spline_filter(x,order=3))
        made=self.groups['spline_nd_ownership'].plan_create()
        self.assertEqual(made.status,0)
        owner=made.outputs['handle']
        try:
            plans=self.groups['spline_nd_plan']
            r=plans.prepare_real(x=x.ravel(order='F'),x_shape=np.array(x.shape,np.intc),
                plan=owner,order=1,prefilter=False)
            self.assertEqual(r.status,0)
            coords=np.array([[1.25],[2.5]])
            r=plans.real(plan=owner,coords=coords,n_values1=1)
            self.assertEqual(r.status,0)
            self.assert_values(r.outputs['values'],[4.75])
        finally:owner.close()

    def test_stateless_real_complex_scipy(self):
        base=np.sin(np.arange(42.).reshape(6,7)/4)
        coords=np.array([[[.2,1.3],[2.1,3.4]],[[1.4,2.2],[3.1,4.5]]])
        for complex_data in (False,True):
            x=base*(1+.3j) if complex_data else base
            with self.subTest(complex=complex_data):
                for order in (2,3):
                    self.assert_values(self.nd.spline_filter(x,order),ndimage.spline_filter(x,order))
                    self.assert_values(self.nd.spline_filter1d(x,order,axis=-1),
                                       ndimage.spline_filter1d(x,order,axis=-1))
                self.assert_values(self.nd.cubic_coefficients(x),ndimage.spline_filter(x,3))
                self.assert_values(self.nd.quadratic_coefficients(x),ndimage.spline_filter(x,2))
                self.assert_values(self.nd.map_coordinates(x,coords),ndimage.map_coordinates(x,coords))
                self.assert_values(self.nd.map_coordinates_grid(x,coords,order=3,mode='constant',prefilter=True),
                                   ndimage.map_coordinates(x,coords))
                self.assert_values(self.nd.shift(x,[.25,-.3]),ndimage.shift(x,[.25,-.3]))
                matrix=np.array([[.8,.1],[.2,.7]])
                self.assert_values(self.nd.affine_transform(x,matrix,[.4,.6],(3,4)),
                                   ndimage.affine_transform(x,matrix,[.4,.6],output_shape=(3,4)))
                for zoom in (.8,[.7,1.2]):
                    self.assert_values(self.nd.zoom(x,zoom),ndimage.zoom(x,zoom))
                self.assert_values(self.nd.rotate(x,17),ndimage.rotate(x,17))
                mapping=lambda p:(.7*p[0]+.3,.8*p[1]+.4)
                self.assert_values(self.nd.geometric_transform(x,mapping,(3,4)),
                                   ndimage.geometric_transform(x,mapping,output_shape=(3,4)))

    def test_plan_values_and_coordinate_derivatives(self):
        u,v=np.indices((6,7));base=u*v+2*u+3*v
        coords=np.array([[[1.2,2.3],[2.4,3.1]],[[1.4,2.2],[3.3,4.2]]])
        expected=coords[0]*coords[1]+2*coords[0]+3*coords[1]
        gradient=np.array([coords[1]+2,coords[0]+3])
        hessian=np.zeros((2,2,2,2));hessian[0,1]=1;hessian[1,0]=1
        for scale in (1.,1+.3j):
            with self.nd.plan(base*scale,order=1,prefilter=False) as plan:
                for derivative in range(3):
                    for method in (plan.evaluate,plan.evaluate_grid):
                        got=method(coords,derivatives=derivative)
                        self.assert_values(got if derivative==0 else got.values,expected*scale)
                        if derivative:self.assert_values(got.gradient,gradient*scale)
                        if derivative==2:self.assert_values(got.hessian,hessian*scale)
                axes=([1.2,2.3],[1.4,2.2,3.3]);a,b=np.meshgrid(*axes,indexing='ij')
                self.assert_values(plan.tensor_grid(axes),(a*b+2*a+3*b)*scale)
                self.assertEqual(plan.evaluate(np.empty((2,0))).shape,(0,))
                self.assert_values(plan.evaluate([1.2,1.4]),(1.2*1.4+2*1.2+3*1.4)*scale)

    def test_plan_affine_and_displacement_derivatives(self):
        u,v=np.indices((6,7));base=u*v+2*u+3*v
        matrix=np.array([[.7,.2],[.1,.6]]);offset=np.array([1.2,1.4]);shape=(2,3)
        p=np.indices(shape).astype(float);coords=np.einsum('ij,jab->iab',matrix,p)+offset[:,None,None]
        values=coords[0]*coords[1]+2*coords[0]+3*coords[1]
        gradient=np.array([coords[1]+2,coords[0]+3]);hessian=np.zeros((2,2,*shape))
        hessian[0,1]=1;hessian[1,0]=1
        for scale in (1.,1+.3j):
            with self.nd.plan(base*scale,order=1,prefilter=False) as plan:
                for derivative in range(3):
                    got=plan.affine(matrix,offset,shape,derivatives=derivative,batch_size=2)
                    self.assert_values(got if not derivative else got.values,values*scale)
                    if derivative:
                        self.assert_values(got.doffset,gradient*scale)
                        self.assert_values(got.dmatrix,np.einsum('iab,jab->ijab',gradient,p)*scale)
                    if derivative==2:
                        self.assert_values(got.hoffset,hessian*scale)
                        self.assert_values(got.hcross,np.einsum('ikab,jab->ijkab',hessian,p)*scale)
                        self.assert_values(got.hmatrix,np.einsum('ikab,jab,lab->ijklab',hessian,p,p)*scale)
                    for grid in (False,True):
                        field=coords-p
                        got=(plan.displacement_grid(field,derivatives=derivative,batch_size=2) if grid else
                             plan.displacement(field.reshape(2,-1,order='F'),shape,derivatives=derivative,batch_size=2))
                        self.assert_values(got if not derivative else got.values,values*scale)
                        if derivative:self.assert_values(got.gradient,gradient*scale)
                        if derivative==2:self.assert_values(got.hessian,hessian*scale)
                    # Optional affine arrays are independent of the field representation.
                    field=np.zeros((2,*shape))
                    got=plan.displacement_grid(field,matrix=matrix,offset=offset,derivatives=derivative)
                    self.assert_values(got if not derivative else got.values,values*scale)

    def test_callbacks_independent_ranks_and_plan_ownership(self):
        x=np.arange(30.).reshape(5,6)
        for scale in (1.,1+.3j):
            with self.nd.plan(x*scale,order=1,prefilter=False) as plan:
                expected=(6*(np.arange(4)*.3+1.2)+2.1)*scale
                self.assert_values(self.nd.geometric_transform(x*scale,lambda p:(p[0]*.3+1.2,2.1),
                                   (4,),order=1,prefilter=False),expected)
                self.assert_values(plan.geometric(lambda p:(p[0]*.3+1.2,2.1),(4,)),expected)
                self.assert_values(plan.geometric(lambda p:np.array([p[0]*.3+1.2,np.full(p.shape[1],2.1)]),
                                                 (4,),batch=True,batch_size=2),expected)
                before=plan.evaluate([1.2,2.1])
                with self.assertRaises(ValueError):plan.rebuild(x,order=7)
                self.assert_values(plan.evaluate([1.2,2.1]),before)
                with self.assertRaises(Exception):plan.geometric(lambda p:(_ for _ in ()).throw(RuntimeError('mapping failed')))
                self.assert_values(plan.evaluate([1.2,2.1]),before)
            with self.assertRaises(Exception):plan.evaluate([1.2,2.1])
        def task(i):
            with self.nd.plan(x+i,order=1,prefilter=False) as plan:return plan.evaluate([1.2,2.1])
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assert_values(list(pool.map(task,range(8))),np.arange(8)+9.3)

    def test_high_ranks_empty_queries_and_validation(self):
        for rank in (1,3,8,15):
            shape=(1,)*rank;x=np.full(shape,2.)
            self.assert_values(self.nd.spline_filter(x,order=3),x)
            with self.nd.plan(x,order=0,prefilter=False) as plan:
                self.assert_values(plan.evaluate(np.zeros((rank,1))),[2.])
                self.assert_values(plan.tensor_grid([np.array([0.])]*rank),x)
        self.assertEqual(self.nd.map_coordinates(np.arange(5.),np.empty((1,0))).size,0)
        for operation in (lambda:self.nd.spline_filter([1,2],order=7),
                          lambda:self.nd.map_coordinates([1,2],[[np.nan]]),
                          lambda:self.nd.zoom([1,2],-1),
                          lambda:self.nd.rotate(np.ones((2,3)),20,axes=(0,0))):
            with self.assertRaises(ValueError):operation()

    def test_transport_validation_protected_complex_outputs_and_reentry(self):
        with self.nd.plan(np.arange(12.).reshape(3,4)*(1+.2j),order=1,prefilter=False) as plan:
            raw=self.groups['spline_nd_tensor'];sentinel=np.full(4,19+7j)
            for lengths,coordinates in (([2,2],[1.,2.,1.]),([0,4],[1.,2.,3.,4.]),
                                        ([4],[1.,2.,3.,4.])):
                result=raw.tensor_complex(plan=plan._handle,lengths=np.array(lengths,np.intc),
                    coordinates=np.array(coordinates),y_shape=np.array([2,2],np.intc),n_y=4,
                    out={'y':sentinel})
                self.assertEqual(result.status,9);np.testing.assert_array_equal(sentinel,19+7j)
            result=self.groups['spline_nd_plan'].grid_complex(plan=plan._handle,
                coords=np.ones(8),coords_shape=np.array([2,2,2],np.intc),
                y_shape=np.array([2,2],np.intc),n_y=3)
            self.assertEqual(result.status,9)
            value=plan.evaluate([1.2,1.4])
            def mapping(p):
                self.assert_values(plan.evaluate([1.2,1.4]),value)
                return (p[0]*.1+1.2,p[1]*.1+1.4)
            expected=self.nd.map_coordinates(np.arange(12.).reshape(3,4)*(1+.2j),
                np.indices((2,2))*.1+np.array([1.2,1.4])[:,None,None],order=1,prefilter=False,mode='mirror')
            self.assert_values(plan.geometric(mapping,(2,2)),expected)

    def test_all_production_independent_rank_pairs(self):
        for source_rank in range(1,16):
            x=np.full((1,)*source_rank,2.)
            for output_rank in range(1,16):
                shape=(1,)*output_rank
                if output_rank<=14:
                    coords=np.zeros((source_rank,*shape))
                    self.assert_values(self.nd.map_coordinates_grid(x,coords,order=0,prefilter=False),
                                       np.full(shape,2.))
                self.assert_values(self.nd.geometric_transform(x,lambda p:np.zeros(source_rank),shape,
                                   order=0,prefilter=False),np.full(shape,2.))
            with self.nd.plan(x,order=0,prefilter=False) as plan:
                coords=np.zeros((source_rank,*(1,)*13))
                result=plan.evaluate_grid(coords,derivatives=2)
                self.assert_values(result.values,np.full((1,)*13,2.))
                self.assert_values(result.gradient,0.)
                self.assert_values(result.hessian,0.)

    def test_native_regressions(self):
        names=('nd','plan','plan_gradients','plan_transforms','plan_batch_mapping',
               'plan_displacements','displacement_gradients','grid_affine_gradients',
               'hessians','parameter_hessians','periodic_grid','tensor','modes_transform')
        for suffix in names:
            name='test_signal_spline_'+suffix
            with self.subTest(program=name):
                text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii');lines=[];skip=False
                for line in text.splitlines():
                    if skip:skip=line.rstrip().endswith('&');continue
                    if re.match(r'\s*use scifort_(signal|ndimage)\s*,',line,re.I):
                        skip=line.rstrip().endswith('&')
                        lines+=['    use scifort_signal_spline_nd']
                        if 'use scifort_kinds' not in text:lines+=['    use scifort_kinds, only: dp']
                        if 'use scifort_signal_spline,' not in text:
                            lines+=['    use scifort_signal_spline, only: spline_status_success, spline_status_invalid_input']
                    else:lines.append(line)
                source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n')
                exe=self.folder/(name+'.exe')
                fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in GROUPS)
        text+='''
#include <math.h>
static int mapping(int q,const int *p,int d,double *x,void *context){
    const double *shift=(const double *)context;
    if(q!=1 || d!=1)return 1;
    x[0]=(double)p[0]+*shift;return 0;
}
int main(void){
    int status=0,shape[1]={4},outshape[1]={2};void *plan=NULL;
    double x[4]={0,1,2,3},coords[2]={1.5,2.5},y[2]={-99,-99},shift=.5;
    scifort_spline_nd_create_plan(&plan,&status);
    if(status || !plan)return 1;
    scifort_spline_nd_plan_prepare_real(4,1,shape,x,plan,1,1,&status,0,0,1,0,0,0.);
    if(status)return 2;
    scifort_spline_nd_plan_real(1,2,2,plan,coords,y,&status);
    if(status || fabs(y[0]-.5)>1e-12 || fabs(y[1]-1.5)>1e-12)return 3;
    scifort_spline_nd_plan_geometric_real(2,1,outshape,plan,mapping,&shift,y,&status,1,1);
    if(status || fabs(y[0]-.5)>1e-12 || fabs(y[1]-1.5)>1e-12)return 4;
    y[0]=19.;
    scifort_spline_nd_plan_real(-1,2,2,plan,coords,y,&status);
    if(status!=9 || y[0]!=19.)return 5;
    scifort_spline_nd_destroy_plan(&plan,&status);
    if(status || plan)return 6;
    scifort_spline_nd_destroy_plan(&plan,&status);
    if(status)return 7;
    return 0;
}
'''
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_nd_spline.c');source.write_text(text)
            exe=self.folder/(compiler+'_nd_spline.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_zz_complete_numerical_overload_exercise(self):
        # This suite intentionally exercises every registered numerical overload.
        expected=set()
        for group in GROUPS:
            if group.endswith('_ownership'):continue
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            expected.update((group,entry['name']) for entry in recipe['entries'])
        self.assertEqual(len(expected),65)
        self.assertEqual(expected-self.called,set())


if __name__=='__main__':unittest.main()
