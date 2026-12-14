# SPDX-License-Identifier: MIT
"""Generated bivariate/spherical spline contracts and independent references."""
import copy
import itertools
import os
import re
import shutil
import unittest
import warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import Interpolation, BIVARIATE_GROUPS
import test_quadrature_c_api as fixture

GROUPS = ('interpolate_polynomial_ownership',)+BIVARIATE_GROUPS


class BivariateTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('BIVARIATE_BUILD_LABEL', 'bivariate-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def near(self, actual, expected, tolerance=3e-10):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def test_rectangular_fits_degrees_layouts_and_derivatives(self):
        x = np.linspace(-1, 2, 7)
        y = np.linspace(-2, 1, 8)
        z = np.sin(x[:, None])*np.cos(y[None, :])+x[:, None]*y[None, :]
        qx, qy = np.linspace(-1.4, 2.3, 5), np.linspace(-2.2, 1.1, 6)
        for kx, ky in ((1, 1), (2, 4), (3, 3), (4, 2), (5, 5)):
            for data in (z, z.astype('>f8'), np.asfortranarray(z)):
                with self.api.rect_bivariate_spline(x, y, data, kx=kx, ky=ky) as p:
                    self.assertTrue(p.valid)
                    self.near(p(x, y), z)
                    tck = p.as_tuple()
                    self.assertEqual(tck[3:], (kx, ky))
                    for dx, dy in ((0, 0), (kx-1, ky-1)):
                        self.near(p(qx, qy, dx=dx, dy=dy),
                                  reference.bisplev(qx, qy, tck, dx=dx, dy=dy), 3e-8)
        with self.api.rect_bivariate_spline(x, y, z) as p:
            want = reference.RectBivariateSpline(x, y, z)
            self.near(p(qx, qy), want(qx, qy))

    def test_tuple_copies_padding_and_overflowing_coefficient_count(self):
        x, y = np.linspace(0, 1, 6), np.linspace(-1, 1, 7)
        z = x[:, None]**2+y[None, :]
        with self.api.rect_bivariate_spline(x, y, z) as p:
            tx, ty, c, kx, ky = p.as_tuple()
            padded = np.r_[c, np.nan, np.inf]
            with self.api.bivariate_tck(tx.astype('>f8'), ty, padded, kx, ky) as q:
                padded[:] = 99
                tx[:] = 99
                self.near(q.ev(.3, .2), .29)
                self.assertTrue(np.isnan(q.c[-2]))
                changed = q.c
                changed[:] = -22
                self.near(q.ev(.3, .2), .29)
                self.near(q.get_knots()[1], p.ty)
        raw = self.groups['interpolate_tck_bivariate']
        with self.api.rect_bivariate_spline(x, y, z) as p:
            knots = np.r_[np.zeros(50000), np.ones(4)]
            bad = raw.from_values(knots, knots.copy(), [0.], kx=3, ky=3, destination=p._handle)
            self.assertEqual(bad.status, 1)
            self.near(p.ev(.3, .2), .29)
            for field in ('knots', 'coefficients'):
                tx, ty, c, kx, ky = p.as_tuple()
                (tx if field == 'knots' else c)[0] = np.nan
                bad = raw.from_values(tx, ty, c, kx=kx, ky=ky, destination=p._handle)
                self.assertEqual(bad.status, 1)
                self.near(p.ev(.3, .2), .29)
            for degree in (-1, 0, 6, np.iinfo(np.intc).max):
                bad = raw.from_values([0, 0, 1, 1], [0, 0, 1, 1], [0.],
                                      kx=degree, ky=degree, destination=p._handle)
                self.assertEqual(bad.status, 1)

    def test_broadcast_empty_and_raw_scalar_queries(self):
        x, y = np.linspace(0, 2, 7), np.linspace(-1, 1, 8)
        z = x[:, None]**2+3*y[None, :]**2+x[:, None]*y[None, :]
        with self.api.rect_bivariate_spline(x, y, z) as p:
            a, b = np.array([[.2], [1.3]]), np.array([[-.4, .3, .8]])
            expected = a*a+3*b*b+a*b
            self.near(p.ev(a, b), expected)
            self.near(self.api.bisplev_points(a, b, p), expected)
            self.assertEqual(p([], [0, 1]).shape, (0, 2))
            self.assertEqual(p([0, 1], []).shape, (2, 0))
            self.assertEqual(p.ev(np.empty((2, 0)), 1).shape, (2, 0))
            self.assertEqual(p(.2, .3).shape, (1, 1))
            raw = self.groups['interpolate_tck_bivariate']
            r = raw.evaluate_scalar(.2, .3, p._handle)
            self.assertEqual(r.status, 0)
            self.near(r.outputs['values'], p.ev(.2, .3))
            for a, b in ((np.nan, 0), (0, np.inf)):
                self.assertEqual(raw.evaluate_scalar(a, b, p._handle).status, 1)
            self.assertEqual(raw.evaluate_points([.2], [], p._handle, n_values1=1).status, 1)
            self.assertEqual(raw.derivative(p._handle, 0, 0, destination=p._handle).status, 9)
            with self.assertRaises(TypeError):
                p.ev(.2, .3, dx=True)

    def test_object_layer_copies_shared_coordinate_inputs(self):
        x = np.linspace(0, 1, 6)
        with self.api.rect_bivariate_spline(x, x, x[:, None]+x[None, :]) as p:
            self.near(p.ev(x, x), 2*x)
            knots = np.r_[np.zeros(4), np.ones(4)]
            coefficients = np.arange(4)[:, None]/3+np.arange(4)[None, :]/3
            with self.api.bivariate_tck(knots, knots, coefficients.ravel(order='C'), 3, 3) as q:
                self.near(q.ev(x, x), 2*x)

    def test_calculus_refinement_lifetimes_and_threads(self):
        x, y = np.linspace(-1, 2, 8), np.linspace(-2, 1, 9)
        z = 1+x[:, None]**2*y[None, :]+x[:, None]*y[None, :]**2
        with self.api.rect_bivariate_spline(x, y, z) as p:
            with p.partial_derivative(1, 1) as d:
                self.near(d.ev(.4, .2), 1.2)
                self.near(d.ev(.4, .2), p.ev(.4, .2, dx=1, dy=1))
            with p.insert_knot(1, .23, m=2) as q:
                with q.insert_knot(2, -.31) as r:
                    self.near(r([-.8, .1, 1.4], [-1.5, -.1, .8]),
                              p([-.8, .1, 1.4], [-1.5, -.1, .8]))
            want = reference.RectBivariateSpline(x, y, z)
            for bounds in ((-.5, 1.4, -1., .7), (-5., 5., -5., 5.),
                           (1.4, -.5, -1., .7), (-5., -3., -1., .7)):
                expected = want.integral(*bounds)
                # FITPACK's integral reference does not orient reversed bounds.
                if bounds[0] > bounds[1]:
                    expected = -want.integral(bounds[1], bounds[0], *bounds[2:])
                self.near(p.integral(*bounds), expected)
                self.near(self.api.bispline_integral(*bounds, p), expected)
            for operation in (lambda: p.partial_derivative(3, 0),
                              lambda: p.insert_knot(3, .2), lambda: p.insert_knot(1, 99)):
                with self.assertRaises(ValueError):
                    operation()
            with self.assertRaises(TypeError):
                copy.copy(p)
            with ThreadPoolExecutor(max_workers=4) as pool:
                values = list(pool.map(lambda a: p.ev(a, .3), np.linspace(0, 1, 12)))
            self.near(values, p.ev(np.linspace(0, 1, 12), .3))
        self.assertFalse(p.valid)
        with self.assertRaises(ValueError):
            p.ev(.2, .3)

    @staticmethod
    def sphere_data():
        u = np.arange(1, 7)*np.pi/7
        v = -.7+np.arange(8)*2*np.pi/8
        t = u/np.pi
        r = np.broadcast_to((1+2*t*t*(3-2*t))[:, None], (6, 8)).copy()
        return u, v, r

    def test_rectangular_sphere_pole_presence_and_periodicity(self):
        u, v, r = self.sphere_data()
        # All sixteen combinations retain independent PRESENT semantics,
        # including a present pole_values vector containing only NaNs.
        names = ('pole_continuity', 'pole_exact', 'pole_flat', 'pole_values')
        for flags in itertools.product((False, True), repeat=4):
            options = {name: ([np.nan, np.nan] if name == 'pole_values' else [False, False])
                       for name, present in zip(names, flags) if present}
            with self.api.rect_sphere_bivariate_spline(u, v, r, **options) as p:
                self.assertTrue(p.valid)
                self.near(p(u, v), r)
                self.assertEqual(p.rank, -1)
                self.assertGreater(p.degrees_of_freedom, 0)
                self.assertEqual(p.native_code, 0)
                self.near(p.ev(.9, .3), p.ev(.9, .3+8*np.pi))
        options = dict(pole_continuity=True, pole_values=[1, 3],
                       pole_exact=[True, True], pole_flat=True)
        with self.api.rect_sphere_bivariate_spline(u, v, r, **options) as p:
            q = np.array([0, .91, np.pi])
            t = q/np.pi
            self.near(p.ev(q, .3), 1+2*t*t*(3-2*t))
            self.near(p.ev(q, .3, dx=1), 12*t*(1-t)/np.pi)
            self.near(p.ev(q, .3, dy=1), 0, 2e-10)
            self.near(p.get_residual(), 0)
            self.assertEqual(p.get_coeffs().shape, (110,))
            tx, ty = p.get_knots()
            self.assertEqual((len(tx), len(ty)), (14, 15))
            self.near(ty[3], v[0])
            self.assertEqual(p([], [1]).shape, (0, 1))
            self.assertEqual(p.ev([], []).shape, (0,))

    def test_sphere_tuple_evaluation_and_scipy_grid_reference(self):
        u, v, r = self.sphere_data()
        r += .08*np.sin(u[:, None])*np.cos(v[None, :])
        with self.api.rect_sphere_bivariate_spline(u, v, r) as p:
            q = np.array([.2, .8, 1.9, 2.9])
            phi = np.array([-.6, .4, 3., 4.8])
            want = reference.RectSphereBivariateSpline(u, v, r)
            self.near(p(q, phi), want(q, phi), 2e-8)
            tx, ty = p.get_knots()
            tck = (tx, ty, p.get_coeffs(), 3, 3)
            self.near(p(q, phi, dx=1, dy=1),
                      reference.bisplev(q, phi, tck, dx=1, dy=1), 2e-8)
            self.near(p.ev(q[:, None], phi[None, :]), p(q, phi))
            raw = self.groups['interpolate_sphere']
            result = raw.evaluate_scalar(p._handle, .8, .4)
            self.assertEqual(result.status, 0)
            self.near(result.outputs['values'], p.ev(.8, .4))

    def test_sphere_fixed_knots_weights_rank_warning_and_scale(self):
        i = np.arange(1, 109)
        theta = np.pi*np.mod(i*.618033988749895, 1)
        phi = 2*np.pi*np.mod(i*.414213562373095, 1)
        t = theta/np.pi
        r = 1+2*t*t*(3-2*t)
        tt, tp = [np.pi/2], np.pi*np.array([.5, 1, 1.5])
        with self.api.lsq_sphere_bivariate_spline(theta, phi, r, tt, tp) as p:
            self.assertEqual(p.native_code, 0)
            self.assertEqual(p.rank, p.degrees_of_freedom)
            self.near(p.ev(theta, phi), r)
            for scale in (1e150, 1e-150):
                with self.api.lsq_sphere_bivariate_spline(theta, phi, r*scale, tt, tp,
                                                         w=np.ones(108)*scale) as q:
                    self.near(q.ev(.8, .2)/scale, p.ev(.8, .2), 3e-9)
        with self.api.lsq_sphere_bivariate_spline(theta, phi, r, [], tp) as p:
            self.assertEqual((p.rank, p.degrees_of_freedom), (6, 6))
            self.near(p.ev(theta, phi), r)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with self.api.lsq_sphere_bivariate_spline([0, 0], [0, 1], [2, 4], tt, tp,
                                                     w=[1, 2]) as p:
                self.assertEqual(p.native_code, 2)
                self.assertTrue(p.valid)
                self.assertEqual(p.rank, 1)
                self.near(p.ev(0, 2), 3.6)
                self.near(p.residual, 3.2)
            self.assertEqual(len(caught), 1)
            self.assertTrue(issubclass(caught[0].category, RuntimeWarning))

    def test_scattered_spherical_smoothing_and_weighted_residual(self):
        i = np.arange(1, 121)
        theta = np.pi*np.mod(i*.618033988749895, 1)
        phi = 2*np.pi*np.mod(i*.414213562373095, 1)
        t = theta/np.pi
        cubic = 1+2*t*t*(3-2*t)
        with self.api.smooth_sphere_bivariate_spline(theta, phi, cubic, s=1e-12) as p:
            q = np.array([0, .8, np.pi])
            t = q/np.pi
            self.near(p.ev(q, .3), 1+2*t*t*(3-2*t), 3e-11)
            self.assertEqual(p.degrees_of_freedom, 2)
            self.assertEqual(p.rank, -1)
        with self.api.smooth_sphere_bivariate_spline(theta, phi, cubic, w=cubic, s=1e-12) as p:
            self.near(p.ev(theta, phi), cubic, 3e-11)
        r = np.cos(theta)+.7*np.sin(theta)*np.cos(phi)+.04*np.sin(17*theta+5*phi)
        w = 1+.4*np.sin(i)
        with self.api.smooth_sphere_bivariate_spline(theta, phi, r, w=w, s=.1) as p:
            self.near(p.residual, np.sum((w*(r-p.ev(theta, phi)))**2), 4e-10)
            self.assertLessEqual(p.residual, .10011)
            self.assertGreaterEqual(p.residual, .09989)
            self.assertTrue(np.isfinite(p.ev(.8, .3, dx=2, dy=1)))

    def test_spherical_rank_warning_survives_both_fit_paths(self):
        theta = np.full(40, np.pi/2)
        phi = np.arange(40)*2*np.pi/40
        r = 2+np.sin(phi)
        tt, tp = [np.pi/2], np.pi*np.array([.5, 1., 1.5])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with self.api.lsq_sphere_bivariate_spline(theta, phi, r, tt, tp) as fixed:
                with self.api.smooth_sphere_bivariate_spline(
                        theta, phi, r, s=fixed.residual*1.00001) as smooth:
                    self.assertEqual((fixed.native_code, smooth.native_code), (2, 2))
                    self.assertEqual((smooth.rank, smooth.degrees_of_freedom), (4, 10))
                    q, p = [.3, np.pi/2, 2.6], [.2, .7, 4.1]
                    self.near(smooth.ev(q, p), fixed.ev(q, p), 4e-9)
            self.assertEqual(len(caught), 2)

    def test_invalid_shapes_parameters_and_failed_replacement(self):
        raw = self.groups['interpolate_sphere']
        u, v, r = self.sphere_data()
        with self.api.rect_sphere_bivariate_spline(u, v, r) as p:
            before = p.ev(.8, .3)
            for options, status in ((dict(pole_continuity=np.empty(0, dtype=int)), 1),
                                    (dict(pole_values=[]), 1),
                                    (dict(pole_continuity=[1]), 1),
                                    (dict(pole_continuity=[2, 0]), 9),
                                    (dict(pole_flat=[1, 0]), 1),
                                    (dict(s=-1.), 1), (dict(pole_values=[np.inf, np.nan]), 1)):
                result = raw.rect_fit(u, v, r, destination=p._handle, **options)
                self.assertEqual(result.status, status)
                self.near(p.ev(.8, .3), before)
            for options in (dict(eps=0.), dict(w=[1.]), dict(ntest=7), dict(npest=7)):
                result = raw.smooth_fit([.2, .8], [.3, .5], [1, 2],
                                        destination=p._handle, **options)
                self.assertEqual(result.status, 1)
                self.near(p.ev(.8, .3), before)
            for options in (dict(dtheta=3), dict(dphi=-1)):
                self.assertEqual(raw.evaluate_scalar(p._handle, .8, .3, **options).status, 1)
            self.assertEqual(raw.evaluate_scalar(p._handle, np.nan, .3).status, 1)
            self.assertEqual(raw.evaluate_points(p._handle, [1], [], n_values1=1).status, 1)
            result = raw.knots(p._handle)
            self.assertEqual(result.status, 9)
            self.assertGreater(result.outputs['used_tt1'], 0)
            self.assertGreater(result.outputs['used_tp1'], 0)
            first = np.full(result.outputs['used_tt1'], 17.)
            second = np.full(1, 19.)
            result = raw.knots(p._handle, n_tt1=len(first), n_tp1=1,
                               out={'tt': first, 'tp': second})
            self.assertEqual(result.status, 9)
            required_tp = result.outputs['used_tp1']
            self.assertGreater(required_tp, 1)
            self.assertEqual(result.outputs['used_tt1'], len(first))
            # Numeric buffers are unreadable on error; counts permit a retry.
            second = np.empty(required_tp)
            result = raw.knots(p._handle, n_tt1=len(first), n_tp1=len(second),
                               out={'tt': first, 'tp': second})
            self.assertEqual(result.status, 0)
            self.near(first, p.get_knots()[0])
            self.near(second, p.get_knots()[1])
            self.near(p.ev(.8, .3), before)
        for bad in ([True], [1, 2], [True, False, True], ['true', 'false']):
            with self.assertRaises((TypeError, ValueError)):
                self.api.rect_sphere_bivariate_spline(u, v, r, pole_exact=bad)

    def test_strict_c_and_cpp_clients(self):
        headers = '\n'.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text()
                            for g in GROUPS)

        def call(name, **overrides):
            symbol = 'scifort_'+name
            declaration = re.search(r'void '+symbol+r'\(([^;]+)\);', headers)[1]
            args = re.findall(r'\barg_(\w+)\b', declaration)
            values = dict(n_x1='4', n_y1='4', n_z1='4', n_z2='4', n_tx1='8', n_ty1='8',
                n_c1='16', x='x', y='x', z='z', tx='t', ty='t', c='c', kx='3', ky='3',
                has_kx='0', has_ky='0', has_dx='0', has_dy='0', dx='0', dy='0',
                has_m='0', m='1', axis='1', tck='p', spline='p', self='p', destination='q',
                handle='&p', status='&status', values='values', n_values1='64', n_values2='4',
                used_values1='&used1', used_values2='&used2', xa='-1.', xb='4.',
                ya='-1.', yb='4.', n_theta1='2', n_phi1='2', n_r1='2', n_tt1='1',
                n_tp1='3', n_w1='2', theta='theta', phi='phi', r='r', tt='tt', tp='tp',
                w='w', has_w='1', has_eps='0', eps='1e-16', native_code='&code',
                has_dtheta='0', has_dphi='0', dtheta='0', dphi='0',
                used_tt1='&used1', used_tp1='&used2')
            values.update(overrides)
            return symbol+'('+','.join(values[arg] for arg in args)+');'

        client = '\n'.join([
            *['#include "scifort_generated_'+g+'.h"' for g in GROUPS], '#include <math.h>',
            'int main(void){void *p=0,*q=0,*s=0;',
            'int status=-1,used1=-1,used2=-1,k=-1,code=-1,rank=-1;',
            'double x[4]={0,1,2,3},t[8]={0,0,0,0,3,3,3,3},z[16],c[16],values[256];',
            'double theta[2]={0,0},phi[2]={0,1},r[2]={2,4},w[2]={1,2};',
            'double tt[1]={1.5707963267948966},tp[3]={1.5707963267948966,',
            '3.141592653589793,4.71238898038469},ttbuf[32],tpbuf[32],value=-1;',
            'for(int j=0;j<4;j++)for(int i=0;i<4;i++){z[i+4*j]=2*i+3*j;c[4*i+j]=2*i+3*j;}',
            call('interpolate_tck_bivariate_create'), 'if(status||!p)return 1;',
            call('interpolate_tck_bivariate_create', handle='&q'), 'if(status||!q)return 2;',
            call('interpolate_tck_bivariate_from_values', destination='p'), 'if(status)return 3;',
            call('interpolate_tck_bivariate_evaluate_scalar', x='.5', y='.25', values='&value'),
            'if(status||fabs(value-1.75)>1e-11)return 4;',
            call('interpolate_tck_bivariate_degree_x', values='&k'), 'if(status||k!=3)return 5;',
            call('interpolate_tck_bivariate_degree_y', values='&k'), 'if(status||k!=3)return 6;',
            call('interpolate_tck_bivariate_derivative', dx='1'), 'if(status)return 7;',
            call('interpolate_tck_bivariate_evaluate_scalar', tck='q', x='.5', y='.25', values='&value'),
            'if(status||fabs(value-2)>1e-11)return 8;',
            call('interpolate_tck_bivariate_insert_knot', x='.7'), 'if(status)return 9;',
            call('interpolate_tck_bivariate_evaluate_grid', n_values1='4'),
            'if(status||used1!=4||used2!=4||fabs(values[15]-15)>1e-11)return 10;',
            call('interpolate_tck_bivariate_evaluate_points'),
            'if(status||used1!=4||fabs(values[3]-15)>1e-11)return 11;',
            call('interpolate_tck_bivariate_integral', values='&value'),
            'if(status||fabs(value-67.5)>1e-10)return 12;',
            'values[0]=17;', call('interpolate_tck_bivariate_knots_x', n_values1='0'),
            'if(status!=9||used1!=8||values[0]!=17)return 13;',
            call('interpolate_tck_bivariate_knots_y'), 'if(status||used1!=8)return 14;',
            call('interpolate_tck_bivariate_coefficients'), 'if(status||used1!=16)return 15;',
            call('interpolate_tck_bivariate_rect_fit', destination='p'), 'if(status)return 16;',
            call('interpolate_sphere_create', handle='&s'), 'if(status||!s)return 17;',
            call('interpolate_sphere_lsq_fit', destination='s'),
            'if(status||code!=2)return 18;',
            call('interpolate_sphere_evaluate_scalar', self='s', theta='0.', phi='2.', values='&value'),
            'if(status||fabs(value-3.6)>1e-11)return 19;',
            call('interpolate_sphere_rank', self='s', values='&rank'),
            'if(status||rank!=1)return 20;',
            call('interpolate_sphere_dimension', self='s', values='&k'),
            'if(status||k<=rank)return 21;',
            call('interpolate_sphere_residual', self='s', values='&value'),
            'if(status||fabs(value-3.2)>1e-11)return 22;',
            call('interpolate_sphere_evaluate_points', self='s'),
            'if(status||used1!=2||fabs(values[1]-3.6)>1e-11)return 23;',
            call('interpolate_sphere_evaluate_grid', self='s', n_values1='2', n_values2='2'),
            'if(status||used1!=2||used2!=2||fabs(values[3]-3.6)>1e-11)return 24;',
            call('interpolate_sphere_coefficients', self='s'), 'if(status||used1!=35)return 25;',
            call('interpolate_sphere_knots', self='s', n_tt1='32', n_tp1='32', tt='ttbuf', tp='tpbuf'),
            'if(status||used1!=9||used2!=11)return 26;',
            call('interpolate_tck_bivariate_destroy'),
            call('interpolate_tck_bivariate_destroy', handle='&q'),
            call('interpolate_sphere_destroy', handle='&s'),
            'return status||p||q||s;}'])+'\n'
        source = self.folder/'bivariate_client.c'
        source.write_text(client, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_bivariate_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', fixture.ROOT/'include', source, self.path, '-o', exe],
                        cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)

    def test_native_provider_programs(self):
        for stem in ('bivariate_fitpack', 'bivariate_calculus', 'rect_bivariate',
                     'sphere', 'smooth_sphere', 'rect_sphere', 'rect_sphere_smoothing'):
            source = fixture.ROOT/('test/test_interpolate_'+stem+'.f90')
            exe = self.folder/('test_'+stem+'.exe')
            fixture.run([self.compiler, *self.flags, '-I', self.folder, source,
                         *self.objects, '-o', exe], cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
