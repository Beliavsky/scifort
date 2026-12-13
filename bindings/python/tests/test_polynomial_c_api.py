# SPDX-License-Identifier: MIT
"""Owned cubic and power/Bernstein polynomial interface contracts."""
import copy
import pickle
import shutil
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import POLYNOMIAL_GROUPS, Interpolation
import test_quadrature_c_api as fixture


class PolynomialTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',) + tuple(
        'src/c_api/generated/' + group + '_generated.f90' for group in POLYNOMIAL_GROUPS)
    build_label = 'polynomial-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
                      for g in POLYNOMIAL_GROUPS}
        cls.api = Interpolation(cls.groups)

    def outputs(self, result):
        self.assertEqual(result.status, 0)
        return result.outputs

    def handle(self, label):
        h = self.outputs(getattr(self.groups[POLYNOMIAL_GROUPS[0]], label+'_create')())['handle']
        self.addCleanup(h.close)
        return h

    def assert_close(self, actual, expected):
        np.testing.assert_allclose(actual, expected, rtol=3e-11, atol=3e-12)

    def test_cubic_constructors_and_calculus(self):
        x = np.array([0., .3, .8, 1.4, 2., 3.])
        y = np.sin(x)
        query = np.linspace(-.2, 3.2, 31).reshape(1,31)
        cases = [
            (self.api.cubic_spline, reference.CubicSpline, {}, {}),
            (self.api.cubic_spline, reference.CubicSpline, {'bc_type':'natural'}, {'bc_type':'natural'}),
            (self.api.cubic_spline, reference.CubicSpline, {'bc_type':'clamped'}, {'bc_type':'clamped'}),
            (self.api.cubic_spline, reference.CubicSpline,
             {'bc_left':'first','bc_right':'second','left_value':1.,'right_value':2.},
             {'bc_type':((1,1.),(2,2.))}),
            (self.api.pchip_interpolator, reference.PchipInterpolator, {}, {}),
            (self.api.akima1d_interpolator, reference.Akima1DInterpolator, {}, {}),
            (self.api.akima1d_interpolator, reference.Akima1DInterpolator,
             {'method':'makima'}, {'method':'makima'}),
            (self.api.cubic_hermite_spline, reference.CubicHermiteSpline,
             {'dydx':np.cos(x)}, {'dydx':np.cos(x)})]
        for make, oracle, options, scipy_options in cases:
            with self.subTest(options=options, method=make.__name__):
                with make(x,y,**options) as fit:
                    want = oracle(x,y,**scipy_options)
                    for nu in (0,1,2,3,4):
                        self.assert_close(fit(query,nu,extrapolate=True),
                                          want(query,nu,extrapolate=True))
                    self.assert_close(fit.c, want.c)
                    self.assert_close(fit.x,x)
                    self.assert_close(fit.integrate(.1,2.7),want.integrate(.1,2.7))
                    with fit.derivative() as d, fit.antiderivative() as a, fit.to_ppoly() as p:
                        self.assert_close(d(query),want.derivative()(query))
                        self.assert_close(a(query),want.antiderivative()(query))
                        self.assert_close(p(query),want(query))
                    self.assertEqual(fit(np.empty((2,0))).shape,(2,0))
        self.assert_close(self.api.pchip_interpolate(x,y,query),
                          reference.pchip_interpolate(x,y,query))
        raw = self.groups['interpolate_cubic']
        self.assert_close(self.outputs(raw.pchip_interpolate_scalar(x,y,.6))['values'],
                          reference.pchip_interpolate(x,y,.6))

    def test_cubic_channels_periodic_and_layouts(self):
        x = np.linspace(0,2*np.pi,9)
        base = np.sin(x);base[-1]=base[0]
        y = base[:,None,None]*np.arange(1.,5.).reshape(1,2,2)
        for periodic in (False,True):
            options = {'bc_type':'periodic'} if periodic else {
                'bc_left':'first','bc_right':'second',
                'left_values':np.ones((2,2)), 'right_values':np.zeros((2,2))}
            bc = 'periodic' if periodic else ((1,np.ones((2,2))),(2,np.zeros((2,2))))
            want = reference.CubicSpline(x,y,bc_type=bc)
            with self.api.cubic_spline(x.astype('>f8'),y,**options) as fit:
                z = np.linspace(-1,8,27)[::2]
                self.assert_close(fit(z),want(z))
                self.assert_close(fit(z,2),want(z,2))
                self.assert_close(fit.c,want.c)
                self.assert_close(fit.integrate(-1,8),want.integrate(-1,8))
                with fit.to_ppoly() as p:
                    self.assert_close(p(z),want(z))
                self.assertEqual(fit(np.empty(0)).shape,(0,2,2))

    def test_raw_cubic_scalar_and_channel_methods(self):
        constructors=self.groups['interpolate_cubic']
        x=np.array([0.,.5,1.5,2.]);y=x*x
        for channels in (False,True):
            label='cubic_channels' if channels else 'cubic_scalar'
            raw=self.groups['interpolate_'+label];h=self.handle(label)
            self.assertFalse(self.outputs(raw.valid(h))['values'])
            data=np.column_stack((y,2*y)) if channels else y
            make=constructors.spline_channels if channels else constructors.spline_scalar
            self.outputs(make(x,data,destination=h))
            self.assertTrue(self.outputs(raw.valid(h))['values'])
            options={'n_values1':2} if channels else {}
            self.assert_close(self.outputs(raw.evaluate_scalar(h,.3,**options))['values'],
                              [.09,.18] if channels else .09)
            self.assert_close(self.outputs(raw.derivative_scalar(h,.3,**options))['values'],
                              [.6,1.2] if channels else .6)
            if not channels:
                self.assert_close(self.outputs(raw.knots(h,n_values1=4))['values'],x)
        # Optional flag and shape failures are call-level errors.
        with self.assertRaises((TypeError,ValueError)):
            constructors.pchip(x,y,extrapolate=2,destination=self.handle('cubic_scalar'))

    def test_all_polynomial_types_shapes_calculus_and_conversions(self):
        x = np.array([0.,.7,2.])
        base = np.arange(1.,25.).reshape(3,2,2,2)/10
        for family in ('ppoly','bpoly'):
            make = getattr(self.api,family)
            oracle = reference.PPoly if family=='ppoly' else reference.BPoly
            for complex_data in (False,True):
                for channels in (False,True):
                    c = base if channels else base[:,:,0,0]
                    if complex_data:c=c*(1+2j)
                    want = oracle(c,x)
                    with make(c,x) as p:
                        self.assertTrue(p.valid)
                        self.assert_close(p.c,c);self.assert_close(p.x,x)
                        q = np.linspace(-.2,2.3,21).reshape(3,7)
                        for nu in (0,1,2,3):self.assert_close(p(q,nu),want(q,nu))
                        self.assert_close(p.integrate(-.1,2.2),want.integrate(-.1,2.2))
                        for nu in (-1,0,1,2):
                            with p.derivative(nu) as d, p.antiderivative(nu) as a:
                                self.assert_close(d(q),want.derivative(nu)(q))
                                self.assert_close(a(q),want.antiderivative(nu)(q))
                        other = p.to_bernstein() if family=='ppoly' else p.to_power()
                        with other:
                            self.assert_close(other(q),want(q))
                        self.assertEqual(p(np.empty((2,0))).shape,(2,0)+c.shape[2:])
                        copied = p.c;copied[...] = 99
                        self.assert_close(p.c,c)
                        for operation in (copy.copy,copy.deepcopy,pickle.dumps):
                            with self.assertRaises(TypeError):operation(p)
                    self.assertFalse(p.valid)
                    p.close()
                    with self.assertRaises(ValueError):p(0.)

    def test_raw_methods_capacities_and_owners(self):
        for family in ('ppoly','bpoly'):
            for kind in ('real','complex'):
                label=family+'_'+kind;raw=self.groups['interpolate_'+label]
                h=self.handle(label);d=self.handle(label)
                self.assertFalse(self.outputs(raw.valid(h))['values'])
                c=np.array([[1.,2.],[3.,4.]])*(1+2j if kind=='complex' else 1)
                self.outputs(raw.from_scalar(c,[0.,1.,2.],destination=h))
                self.assertTrue(self.outputs(raw.valid(h))['values'])
                self.assertEqual(self.outputs(raw.channels(h))['values'],1)
                oracle=(reference.PPoly if family=='ppoly' else reference.BPoly)(c,[0,1,2])
                self.assert_close(self.outputs(raw.value(h,.4))['values'],oracle(.4))
                self.assert_close(self.outputs(raw.integral(h,0.,2.))['values'],oracle.integrate(0,2))
                self.assert_close(self.outputs(raw.values_single_channel(h,[.2,.8],
                    n_values1=2))['values'],oracle([.2,.8]))
                self.assert_close(self.outputs(raw.evaluate_scalar(h,.4,n_values1=1))['values'],
                                  [oracle(.4)])
                probe=raw.coefficients(h)
                self.assertEqual(probe.status,9)
                self.assertEqual(tuple(probe.outputs['used_values'+str(i)] for i in (1,2,3)),(2,2,1))
                self.assertEqual(raw.evaluate_array(h,[.2,.8],n_values1=1,n_values2=1).status,9)
                for method in ('derivative','antiderivative'):
                    self.outputs(getattr(raw,method)(h,destination=d))
                    before=self.outputs(raw.value(d,.4))['values']
                    self.assertEqual(getattr(raw,method)(h,nu=-2**31,destination=d).status,1)
                    self.assertEqual(self.outputs(raw.value(d,.4))['values'],before)
                self.assertEqual(raw.antiderivative(h,nu=2**31-1,destination=d).status,1)
                self.assertEqual(raw.from_scalar(c,[0.,1.],destination=h).status,1)
                self.assert_close(self.outputs(raw.value(h,.4))['values'],oracle(.4))
                self.outputs(raw.extend_scalar(h,c[:,:1],[3.]))
                self.assertEqual(raw.extend_scalar(h,c[:,:1],[1.5]).status,1)
                cube=np.stack((c,2*c),axis=2)
                self.outputs(raw.from_channel(cube,[0.,1.,2.],destination=h))
                self.assertTrue(np.isnan(self.outputs(raw.value(h,.4))['values']))
                self.assertTrue(np.isnan(self.outputs(raw.integral(h,0.,2.))['values']))
                self.assertTrue(np.isnan(self.outputs(raw.values_single_channel(
                    h,[.4],n_values1=1))['values']).all())
                with self.assertRaises((TypeError,ValueError)):
                    raw.valid(self.handle('cubic_scalar'))

    def test_extension_repeated_descending_and_periodic(self):
        for family in ('ppoly','bpoly'):
            oracle=reference.PPoly if family=='ppoly' else reference.BPoly
            make=getattr(self.api,family)
            for complex_data in (False,True):
                for x in ([0.,1.,2.],[2.,1.,0.],[0.,1.,1.,2.]):
                    c=np.arange(1.,2* (len(x)-1)+1).reshape(2,len(x)-1)
                    if complex_data:c=c*(1+1j)
                    q=np.linspace(-.2,2.2,21)
                    with make(c,x) as p:
                        self.assert_close(p(q),oracle(c,x)(q))
                c=np.array([[1.,2.],[3.,4.]])*(1+1j if complex_data else 1)
                with make(c,[0.,1.,2.],periodic=True) as p:
                    self.assert_close(p(q),oracle(c,[0,1,2],extrapolate='periodic')(q))
                    other=p.to_bernstein() if family=='ppoly' else p.to_power()
                    with other:self.assert_close(other(q),p(q))
                with make(c,[0.,1.,2.]) as p:
                    want=oracle(c,[0,1,2]);extra=np.array([[2.],[5.]])*c[0,0]
                    p.extend(extra,[3.]);want.extend(extra,[3.])
                    self.assert_close(p(q),want(q))
                    self.assert_close(p.c,want.c)
                    before=p.c
                    with self.assertRaises(ValueError):p.extend(extra,[1.5])
                    self.assert_close(p.c,before)

    def test_bernstein_derivative_data_and_native_roots(self):
        x=[0.,1.,2.];rows=[[0.,0.],[1.,2.],[4.,4.]]
        for data in (rows,[np.array(row)[:,None]*np.array([1.,2.]) for row in rows]):
            with self.api.bpoly_from_derivatives(x,data) as p:
                want=reference.BPoly.from_derivatives(x,data)
                self.assert_close(p(np.linspace(0,2,20)),want(np.linspace(0,2,20)))
        raw=self.groups['interpolate_bpoly_real'];h=self.handle('bpoly_real')
        self.outputs(raw.from_derivatives_scalar(x,rows,[2,2,2],destination=h))
        with self.api.ppoly([[1.],[0.],[-1.]],[-2.,2.]) as p:
            self.assert_close(p.roots(extrapolate=True),[-3.,-1.])
            self.assert_close(p.solve(3.,extrapolate=True),[-4.,0.])
        raw=self.groups['interpolate_ppoly_real']
        for coeff,lo,hi,want in (([1.,0.,-1.],-2.,2.,[-1.,1.]),([],0.,1.,[]),
                                  ([np.nan],0.,1.,[]),([1.],np.inf,2.,[])):
            result=raw.native_real_roots(coeff,lo,hi,n_values1=2)
            self.assert_close(self.outputs(result)['values'][:len(want)],want)

    def test_validation_and_threaded_owners(self):
        for make in (self.api.ppoly,self.api.bpoly):
            for c,x in (([[1.]], [0.]),([[np.nan]],[0.,1.]),([],[])):
                with self.assertRaises(ValueError):make(c,x)
        for make in (self.api.pchip_interpolator,self.api.akima1d_interpolator):
            with self.assertRaises(ValueError):make([0.,1.],[[0.],[1.]])
        def work(i):
            with self.api.ppoly([[1.],[float(i)]],[0.,1.]) as p:
                with p.derivative() as d:return p(.5),d(.5)
        with ThreadPoolExecutor(max_workers=4) as pool:
            values=list(pool.map(work,range(20)))
        self.assert_close(values,[(i+.5,1.) for i in range(20)])

    def test_native_polynomial_programs(self):
        paths = sorted([*(fixture.ROOT/'test').glob('test_interpolate_cubic*.f90'),
                        *(fixture.ROOT/'test').glob('test_interpolate_piecewise*.f90')])
        for source in paths:
            exe = self.folder/(source.stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,
                         *self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_and_cpp_clients(self):
        source = self.folder/'polynomial_client.c'
        source.write_text(C_CLIENT,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_polynomial_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


C_CLIENT = r'''
#include <math.h>
#include <limits.h>
#include "scifort_generated_interpolate_polynomial_ownership.h"
#include "scifort_generated_interpolate_ppoly_real.h"
#include "scifort_generated_interpolate_ppoly_complex.h"
int main(void) {
    void *p=0, *d=0, *z=0;
    int status=-1;
    double c[2]={2,3}, x[2]={0,1}, value=777, cx[4]={2,4,3,6}, answer[2]={777,777};
    double extra[2]={2,5}, knot=2;
    scifort_interpolate_ppoly_real_create(&p,&status);
    if(status || !p) return 1;
    scifort_interpolate_ppoly_real_create(&d,&status);
    if(status || !d) return 2;
    scifort_interpolate_ppoly_complex_create(&z,&status);
    if(status || !z) return 3;
    scifort_interpolate_ppoly_real_from_scalar(2,1,2,c,x,0,0,0,0,&status,p);
    if(status) return 4;
    scifort_interpolate_ppoly_real_from_scalar(2,1,2,c,x,2,0,0,0,&status,p);
    if(status!=9) return 16;
    scifort_interpolate_ppoly_complex_from_scalar(2,1,2,cx,x,0,0,0,0,&status,z);
    if(status) return 5;
    scifort_interpolate_ppoly_real_value(p,.5,0,0,0,0,&value,&status);
    if(status || fabs(value-4)>1e-13) return 6;
    scifort_interpolate_ppoly_complex_value(z,.5,0,0,0,0,answer,&status);
    if(status || fabs(answer[0]-4)>1e-13 || fabs(answer[1]-8)>1e-13) return 7;
    scifort_interpolate_ppoly_real_derivative(p,0,0,d,&status);
    if(status) return 8;
    scifort_interpolate_ppoly_real_derivative(p,1,INT_MIN,d,&status);
    if(status!=1) return 9;
    scifort_interpolate_ppoly_real_value(d,.5,0,0,0,0,&value,&status);
    if(status || fabs(value-2)>1e-13) return 10;
    scifort_interpolate_ppoly_real_extend_scalar(2,1,1,p,extra,&knot,&status);
    if(status) return 11;
    scifort_interpolate_ppoly_real_value(p,1.5,0,0,0,0,&value,&status);
    if(status || fabs(value-6)>1e-13) return 12;
    scifort_interpolate_ppoly_real_destroy(&p,&status);
    if(status || p) return 13;
    scifort_interpolate_ppoly_real_destroy(&d,&status);
    if(status || d) return 14;
    scifort_interpolate_ppoly_complex_destroy(&z,&status);
    if(status || z) return 15;
    scifort_interpolate_ppoly_real_destroy(&p,&status);
    return status;
}
'''


if __name__ == '__main__':
    unittest.main()
