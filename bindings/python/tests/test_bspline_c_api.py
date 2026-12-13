# SPDX-License-Identifier: MIT
"""Complete native B-spline overloads, shared ownership and Python conveniences."""
import copy
import pickle
import shutil
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import BSPLINE_GROUPS, POLYNOMIAL_GROUPS, Interpolation
import test_quadrature_c_api as fixture


GROUPS = POLYNOMIAL_GROUPS + BSPLINE_GROUPS


class BSplineTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',) + tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = 'bspline-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def outputs(self, result):
        self.assertEqual(result.status, 0)
        return result.outputs

    def handle(self, label):
        h = self.outputs(getattr(self.groups[POLYNOMIAL_GROUPS[0]],label+'_create')())['handle']
        self.addCleanup(h.close)
        return h

    def assert_close(self, actual, expected, tolerance=4e-11):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def test_explicit_coefficients_layouts_calculus_and_insertion(self):
        t = [0.,0.,0.,1.,2.,3.,3.,3.]
        base = np.arange(1.,21.).reshape(5,2,2)/7
        q = np.linspace(-.3,3.3,20).reshape(4,5)
        for c in (base[:,0,0],base):
            want = reference.BSpline(t,c,2)
            for data in (c,c.astype('>f8')):
                with self.api.bspline(t,data,2) as s:
                    self.assertTrue(s.valid)
                    self.assertEqual(s.k,2)
                    self.assert_close(s.t,t);self.assert_close(s.c,c)
                    for nu in (0,1,2,3):self.assert_close(s(q,nu),want(q,nu))
                    self.assert_close(s.integrate(-.2,3.2),want.integrate(-.2,3.2))
                    for nu in (0,1,2):
                        with s.derivative(nu) as d, s.antiderivative(nu) as a:
                            self.assert_close(d(q),want.derivative(nu)(q))
                            self.assert_close(a(q),want.antiderivative(nu)(q))
                    with s.insert_knot(.8,2) as inserted:
                        self.assert_close(inserted(q),want(q))
                        self.assert_close(inserted.t,want.insert_knot(.8,2).t)
                    with s.to_ppoly() as p:self.assert_close(p(q),want(q))
                    self.assertEqual(s(np.empty((2,0))).shape,(2,0)+c.shape[1:])
                    self.assert_close(s(.4),want(.4))
                    saved=s.c;saved[...] = 777
                    self.assert_close(s.c,c)
        with self.api.bspline(t,[1.,2.,3.,4.,5.,np.nan],2) as s:
            self.assert_close(s.c,[1.,2.,3.,4.,5.])

    def test_interpolating_degrees_boundaries_channels_and_knots(self):
        x=np.linspace(0,3,17)**1.2;y=np.sin(x)
        for k in (0,1,2,3,4,5,7,15):
            for data in (y,np.stack((y,2*y),axis=1)):
                want=reference.make_interp_spline(x,data,k=k)
                with self.api.make_interp_spline(x,data,k=k) as s:
                    self.assert_close(s(x),data,1e-8 if k==15 else 4e-11)
                    self.assert_close(s.t,want.t)
                    self.assert_close(s.c,want.c,1e-7 if k==15 else 4e-10)
                    query=(x[:-1]+x[1:])/2
                    self.assert_close(s(query),want(query),1e-7 if k==15 else 4e-10)
                if k>=2:
                    with self.api.make_interp_spline(x,data,k=k,knots=want.t) as s:
                        self.assert_close(s(query),want(query),1e-7 if k==15 else 4e-10)
        for bc in ('natural','clamped'):
            with self.api.make_interp_spline(x,y,bc_type=bc) as s:
                want=reference.make_interp_spline(x,y,bc_type=bc)
                self.assert_close(s(x),want(x));self.assert_close(s.c,want.c)

    def test_periodic_flags_conversion_and_owned_calculus(self):
        x=np.linspace(0,2*np.pi,13);y=np.sin(x);y[-1]=y[0]
        q=np.linspace(-3,11,35)
        for k in (2,3,4,5):
            for data in (y,y[:,None,None]*np.arange(1.,5.).reshape(1,2,2)):
                want=reference.make_interp_spline(x,data,k=k,bc_type='periodic')
                with self.api.make_interp_spline(x,data,k=k,bc_type='periodic') as s:
                    self.assert_close(s(q),want(q),3e-9)
                    with s.to_ppoly() as p:self.assert_close(p(q),want(q),3e-9)
                    with s.derivative() as d:self.assert_close(d(q),want.derivative()(q),3e-9)
                    with s.antiderivative() as a:
                        self.assert_close(a(x),want.antiderivative()(x),3e-9)
                        self.assertTrue(np.isnan(a(-1)).all())
                with self.api.make_interp_spline(x,data,k=k,bc_type='periodic',
                                                  extrapolate=False) as s:
                    self.assertTrue(np.isnan(s(-1)).all())
                    with s.to_ppoly() as p:
                        self.assert_close(p(x),want(x),3e-9)
                        self.assertTrue(np.isnan(p(-1)).all())

    def test_complete_and_interior_least_squares_and_interpolated(self):
        x=np.linspace(0,3,31);y=np.sin(x)+.01*np.cos(7*x)
        w=np.linspace(.3,1.1,len(x));interior=[.6,1.4,2.1]
        for data in (y,np.column_stack((y,2*y+1))):
            for k in (1,2,3,4,5):
                t=np.r_[np.repeat(x[0],k+1),interior,np.repeat(x[-1],k+1)]
                want=reference.make_lsq_spline(x,data,t,k=k,w=w)
                for method in ('make_lsq_spline','lsq_univariate_spline'):
                    knots=t if method=='make_lsq_spline' else interior
                    options={'method':'qr'} if method=='make_lsq_spline' else {'bbox':[0.,3.]}
                    with getattr(self.api,method)(x,data,knots,k=k,w=w,**options) as s:
                        self.assert_close(s.c,want.c,2e-10)
                        self.assert_close(s(x),want(x),2e-10)
                with self.api.interpolated_univariate_spline(x,data,k=k) as s:
                    self.assert_close(s(x),data,2e-10)
        # Nondecreasing samples, repeated interior knots, zero weights and degree zero.
        for k in (0,2,3):
            xx=np.repeat(x,2);yy=np.repeat(y,2);weights=np.tile([0.,1.],len(x))
            middle=[1.,1.] if k>=2 else [1.]
            t=np.r_[np.repeat(0.,k+1),middle,np.repeat(3.,k+1)]
            want=reference.make_lsq_spline(xx,yy,t,k=k,w=weights)
            with self.api.make_lsq_spline(xx,yy,t,k=k,w=weights) as s:
                self.assert_close(s.c,want.c,2e-10)

    def test_dense_design_matrix_capacities_and_raw_methods(self):
        x=np.linspace(0,3,15);t=[0.,0.,0.,1.,2.,3.,3.,3.];c=np.arange(1.,6.)
        matrix=self.api.bspline_design_matrix(x,t,2)
        self.assert_close(matrix,reference.BSpline.design_matrix(x,t,2).toarray())
        self.assert_close(matrix@c,reference.BSpline(t,c,2)(x))
        self.assertEqual(self.api.bspline_design_matrix([],t,2).shape,(0,5))
        raw=self.groups['interpolate_bspline']
        self.assertEqual(raw.design_matrix(x,t,2).status,9)
        for channels in (False,True):
            label='bspline_channels' if channels else 'bspline_scalar'
            methods=self.groups['interpolate_'+label];h=self.handle(label)
            self.assertFalse(self.outputs(methods.valid(h))['values'])
            data=np.column_stack((c,2*c)) if channels else c
            self.outputs(getattr(raw,'from_coefficients_'+('channels' if channels else 'scalar'))(
                t,data,2,destination=h))
            want=reference.BSpline(t,data,2)
            options={'n_values1':2} if channels else {}
            self.assert_close(self.outputs(methods.evaluate_scalar(h,.7,**options))['values'],want(.7))
            self.assert_close(self.outputs(methods.derivative_values_scalar(h,.7,**options))['values'],want(.7,1))
            self.assertEqual(self.outputs(getattr(methods,'channels' if channels else 'degree')(h))['values'],2)
            before=self.outputs(methods.evaluate_scalar(h,.7,**options))['values']
            for k in (2**31-1,-2**31,-1):
                result=getattr(raw,'from_coefficients_'+('channels' if channels else 'scalar'))(
                    t,data,k,destination=h)
                self.assertEqual(result.status,1)
                self.assert_close(self.outputs(methods.evaluate_scalar(h,.7,**options))['values'],before)

    def test_failures_preserve_destinations_and_reject_invalid_calls(self):
        raw=self.groups['interpolate_bspline'];methods=self.groups['interpolate_bspline_scalar']
        h=self.handle('bspline_scalar');dest=self.handle('bspline_scalar')
        t=[0.,0.,1.,1.];c=[3.,5.]
        for handle in (h,dest):self.outputs(raw.from_coefficients_scalar(t,c,1,destination=handle))
        for method,options in (('derivative_spline',{'nu':2}),('antiderivative',{'nu':21}),
                               ('insert_knot',{'x':2.}),('insert_knot',{'x':.3,'m':-1})):
            self.assertEqual(getattr(methods,method)(h,destination=dest,**options).status,1)
            self.assert_close(self.outputs(methods.evaluate_scalar(dest,.5))['values'],4.)
        for options in ({'w':[1.]},{'w':[-1.,1.]},{'k':2**31-1}):
            self.assertEqual(raw.make_lsq_spline_scalar([0.,1.],[1.,2.],t,
                                                      destination=dest,**options).status,1)
        self.assertEqual(raw.make_lsq_spline_scalar([0.,1.],[1.,2.],t,k=1,
                                                  w=[0.,0.],destination=dest).status,2)
        for k in (2**31-1,-2**31):self.assertEqual(raw.design_matrix([.5],t,k).status,1)
        for k in (True,1.5):
            with self.assertRaises(TypeError):self.api.bspline(t,c,k)
        with self.assertRaises((TypeError,ValueError)):self.api.bspline(t,np.array(c)+1j,1)
        with self.assertRaises((TypeError,ValueError)):
            raw.make_interp_spline_scalar([0.,1.],[3.,5.],bc_type='first',destination=dest)

    def test_lifetimes_threads_and_channel_shapes(self):
        with self.api.bspline([0.,0.,1.,1.],[3.,5.],1) as s:
            for operation in (copy.copy,copy.deepcopy,pickle.dumps):
                with self.assertRaises(TypeError):operation(s)
            with ThreadPoolExecutor(max_workers=4) as pool:
                self.assert_close(list(pool.map(lambda i:s(i/20),range(20))),3+np.arange(20)/10)
        self.assertFalse(s.valid);s.close()
        with self.assertRaises(ValueError):s(.4)
        for data in (np.empty((2,0)),np.ones(3),1.):
            with self.assertRaises(ValueError):self.api.make_interp_spline([0.,1.],data)

    def test_native_programs(self):
        names=['test_interpolate_bspline','test_interpolate_periodic_bspline',
               'test_interpolate_make_lsq_spline','test_interpolate_bspline_invalid',
               'test_interpolate_bspline_conversion']
        for name in names:
            source=fixture.ROOT/'test'/(name+'.f90');exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],
                        cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_and_cpp_clients(self):
        source=self.folder/'bspline_client.c'
        source.write_text(C_CLIENT,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):self.skipTest(compiler+' required')
            exe=self.folder/(compiler+'_bspline_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


C_CLIENT = r'''
#include <limits.h>
#include <math.h>
#include "scifort_generated_interpolate_polynomial_ownership.h"
#include "scifort_generated_interpolate_bspline.h"
#include "scifort_generated_interpolate_bspline_scalar.h"
#include "scifort_generated_interpolate_bspline_conversion.h"
#include "scifort_generated_interpolate_ppoly_real.h"
int main(void) {
    void *s=0, *d=0, *p=0;
    double t[4]={0,0,1,1}, c[2]={3,5}, q[2]={.25,.75}, values[2]={777,777};
    double value=777;
    int status=-1;
    scifort_interpolate_bspline_scalar_create(&s,&status);
    if(status || !s) return 1;
    scifort_interpolate_bspline_scalar_create(&d,&status);
    if(status || !d) return 2;
    scifort_interpolate_ppoly_real_create(&p,&status);
    if(status || !p) return 3;
    scifort_interpolate_bspline_from_coefficients_scalar(4,2,t,c,1,&status,0,0,0,0,s);
    if(status) return 4;
    scifort_interpolate_bspline_from_coefficients_scalar(4,2,t,c,INT_MAX,&status,0,0,0,0,s);
    if(status!=1) return 5;
    scifort_interpolate_bspline_scalar_evaluate_vector(2,s,q,values,&status);
    if(status || fabs(values[0]-3.5)>1e-13 || fabs(values[1]-4.5)>1e-13) return 6;
    scifort_interpolate_bspline_scalar_derivative_spline(s,0,0,&status,d);
    if(status) return 7;
    scifort_interpolate_bspline_scalar_evaluate_scalar(d,.5,&value,&status);
    if(status || fabs(value-2)>1e-13) return 8;
    scifort_interpolate_bspline_scalar_insert_knot(s,.25,0,0,&status,d);
    if(status) return 9;
    scifort_interpolate_bspline_scalar_evaluate_scalar(d,.75,&value,&status);
    if(status || fabs(value-4.5)>1e-13) return 10;
    scifort_interpolate_bspline_conversion_ppoly_from_scalar(s,0,0,0,0,&status,p);
    if(status) return 11;
    scifort_interpolate_ppoly_real_value(p,.5,0,0,0,0,&value,&status);
    if(status || fabs(value-4)>1e-13) return 12;
    scifort_interpolate_bspline_scalar_destroy(&s,&status);
    if(status || s) return 13;
    scifort_interpolate_bspline_scalar_destroy(&d,&status);
    if(status || d) return 14;
    scifort_interpolate_ppoly_real_destroy(&p,&status);
    if(status || p) return 15;
    scifort_interpolate_bspline_scalar_destroy(&s,&status);
    return status;
}
'''


if __name__ == '__main__':
    unittest.main()
