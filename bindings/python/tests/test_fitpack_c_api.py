# SPDX-License-Identifier: MIT
"""Native FITPACK tuple, modern-fit and continuation interfaces."""
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import Interpolation, POLYNOMIAL_GROUPS, BSPLINE_GROUPS, FITPACK_GROUPS
import test_quadrature_c_api as fixture

GROUPS = POLYNOMIAL_GROUPS+BSPLINE_GROUPS+FITPACK_GROUPS


class FitpackTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = 'fitpack-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated, g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def assert_close(self, actual, expected, tolerance=4e-9):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def assert_tuple_evaluation(self, actual, p, q, der, ext=0):
        # Compare the same coefficients: high derivatives amplify tiny fitting
        # differences. Bound evaluation roundoff by the derivative basis norm.
        t, c, k = p.as_tuple()
        sites = np.asarray(q).ravel(order='F')
        lo, hi = t[k], t[-k-1]
        evaluated = np.clip(sites, lo, hi) if ext == 3 else sites
        spline = reference.BSpline(t, c, k)
        expected = spline(evaluated, nu=der)
        n = len(t)-k-1
        basis = reference.BSpline(t, np.eye(n), k)(evaluated, nu=der)
        if ext == 1:
            outside = (sites < lo) | (sites > hi)
            expected[outside] = 0
            basis[outside] = 0
        flat_c = c[:n].reshape((n, -1), order='F')
        budget = 3e-12 + 16*(k+1)*np.finfo(float).eps*(np.abs(basis)@np.abs(flat_c))
        flat_actual = np.asarray(actual).reshape((len(sites), -1), order='F')
        flat_expected = expected.reshape((len(sites), -1), order='F')
        np.testing.assert_array_less(np.abs(flat_actual-flat_expected), budget)

    def test_scalar_tuple_construction_copying_degrees_and_validation(self):
        for k in (0, 1, 3, 6):
            t = np.r_[np.zeros(k+1), np.ones(k+1)]
            c = np.full(k+1, 2.)
            with self.api.fitpack_tck(t.astype('>f8'), c, k) as p:
                self.assertTrue(p.valid)
                self.assertEqual(p.k, k)
                self.assert_close(p([-.1, .2, .9, 1.1]), 2.)
                self.assertEqual(p(np.empty((2, 0))).shape, (2, 0))
                self.assertEqual(self.groups['interpolate_tck_scalar'].ncoeff(
                    p._handle).outputs['values'], k+1)
                c[:] = 777
                self.assert_close(p.c, 2.)
                tcopy, ccopy, degree = p.as_tuple()
                tcopy[:] = 99; ccopy[:] = 99
                self.assert_close(p([.2, .9]), 2.)
                self.assertEqual(degree, k)
                with p.to_bspline() as b: self.assert_close(b([.2, .9]), 2.)
        with self.api.fitpack_tck([0, 0, 1, 1], [0, 1, np.nan], 1) as p:
            self.assert_close(p([.25, .75]), [.25, .75])
            raw = self.groups['interpolate_tck_scalar']
            before = p.as_tuple()
            for degree in (-1, np.iinfo(np.intc).max):
                result = raw.from_values([0, 0, 1, 1], [9, 9], degree, destination=p._handle)
                self.assertEqual(result.status, 1)
                self.assert_close(p.t, before[0]); self.assert_close(p.c, before[1])
            self.assertEqual(raw.from_values([0, 0, 0, 0], [1, 2], 1,
                                             destination=p._handle).status, 1)
        with self.assertRaises(TypeError): self.api.fitpack_tck([0, 1], [1], True)
        with self.assertRaises(ValueError): self.api.fitpack_tck([0, 1], [[1]], 0)

    def test_scalar_fits_queries_derivatives_and_boundary_policies(self):
        x = np.linspace(0, 3, 21)**1.1
        y = np.sin(x)
        q = np.linspace(-.1, 3.4, 21).reshape(3, 7)
        for k in range(1, 6):
            want = reference.splrep(x, y, k=k, s=0)
            with self.api.splrep(x.astype('>f8'), y, k=k) as p:
                self.assert_close(p.t, want[0], 4e-11); self.assert_close(p.c, want[1], 4e-11)
                for der in range(k+1):
                    for ext in (0, 1, 3):
                        self.assert_tuple_evaluation(p(q, der, ext=ext), p, q, der, ext)
                self.assert_close(self.api.splev(.3, p), reference.splev(.3, want))
                with self.assertRaises(ValueError): p(q, ext=2)
                with self.assertRaises(ValueError): p(np.nan)
                with self.assertRaises(ValueError): p(.2, k+1)
                raw = self.groups['interpolate_tck_scalar']
                self.assert_close(raw.evaluate_scalar(.4, p._handle).outputs['values'], p(.4))

    def test_scalar_calculus_and_fixed_knot_fits(self):
        x = np.linspace(0, 3, 31); y = np.sin(x)+.01*np.cos(7*x)
        w = np.linspace(.4, 1.2, len(x)); interior = [.6, 1.5, 2.3]
        with self.api.splrep(x, y, w=w, task=-1, t=interior) as p:
            want = reference.splrep(x, y, w=w, task=-1, t=interior)
            self.assert_close(p(x), reference.splev(x, want))
            self.assert_close(self.api.splint(-1., 4., p), reference.splint(-1., 4., want))
            self.assert_close(self.api.spalde(.7, p), reference.spalde(.7, want))
            for n in (0, 1, 2, 3):
                with self.api.splder(p, n) as d, self.api.splantider(p, n) as a:
                    self.assert_close(d(x), reference.splev(x, reference.splder(want, n)))
                    self.assert_close(a(x), reference.splev(x, reference.splantider(want, n)))
            with self.assertRaises(ValueError): p.derivatives(-1)
            with self.assertRaises(ValueError): p.derivative(4)

    def test_smoothing_and_periodic_scalar_fits(self):
        x = np.linspace(0, 2*np.pi, 33); y = np.sin(x)+.02*np.cos(11*x)
        w = np.linspace(.5, 1.2, len(x))
        with self.api.splrep(x, y, w=w, s=.02) as p:
            self.assertLessEqual(np.sum((w*(p(x)-y))**2), .0201)
        for k in (1, 3, 5):
            data = y.copy(); data[-1] = 999  # Legacy periodic fitting ignores the closing ordinate.
            want = reference.splrep(x, data, s=0, per=True, k=k)
            with self.api.splrep(x, data, per=True, k=k) as p:
                self.assert_close(p(x), reference.splev(x, want), 2e-8)

    def test_continuation_commit_matching_reset_and_failure_preservation(self):
        x = np.linspace(0, 4, 41); y = np.sin(x)+.02*np.cos(13*x)
        with self.api.fitpack_continuation() as a, self.api.fitpack_continuation() as b:
            self.assertFalse(a.valid)
            with self.api.splrep(x, y, s=.1, state=a) as initial:
                self.assertTrue(a.valid)
                with self.api.splrep(x, y, s=.1, state=b): pass
                before = initial.as_tuple()
                raw = self.groups['interpolate_fitpack']
                bad = raw.splrep_stateful(x, y+1, state=a._handle, task=1, s=.01,
                                         destination=initial._handle)
                self.assertEqual(bad.status, 1)
                self.assert_close(initial.t, before[0]); self.assert_close(initial.c, before[1])
                with self.api.splrep(x, y, state=a, task=1, s=.01) as first:
                    with self.api.splrep(x, y, state=b, task=1, s=.01) as control:
                        self.assert_close(first.t, control.t, 0)
                        self.assert_close(first.c, control.c, 0)
            a.reset(); self.assertFalse(a.valid); a.reset()
            with self.assertRaises(ValueError): self.api.splrep(x, y, state=a, task=1)
            with self.assertRaises(ValueError): self.api.splrep(x, y, task=1)
            with self.assertRaises(ValueError): self.api.splrep(x, y, state=b, task=-1, t=[1, 2])

    def test_parametric_fits_components_and_query_channel_shapes(self):
        u = np.linspace(0, 1, 17)
        data = np.stack((np.sin(u), np.cos(u), u*u, u*u*u), axis=1).reshape(17, 2, 2)
        for k in (1, 2, 3, 5):
            want, parameters = reference.splprep(data.reshape(17, 4, order='F').T, u=u, k=k, s=0)
            with self.api.splprep(data.astype('>f8'), u=u, k=k) as p:
                self.assert_close(p.parameters, parameters)
                self.assert_close(p.t, want[0])
                self.assert_close(p.c.reshape(-1, 4, order='F'), np.asarray(want[1]).T, 4e-11)
                q = np.linspace(.03, .97, 12).reshape(3, 4)
                for der in range(k+1):
                    self.assert_tuple_evaluation(p(q, der), p, q, der)
                self.assertEqual(p(np.empty((2, 0))).shape, (2, 0, 2, 2))
                with self.api.fitpack_tck(p.t, p.c, p.k, parameters=p.parameters) as copied:
                    self.assert_close(copied(q), p(q))
                raw = self.groups['interpolate_tck_parametric']
                self.assertEqual(raw.channels(p._handle).outputs['values'], 4)
                result = raw.evaluate_scalar(.4, p._handle, n_values1=4)
                self.assertEqual(result.status, 0)
                self.assert_close(result.outputs['values'].reshape(2, 2, order='F'), p(.4))
                with self.assertRaises(TypeError): p.integrate(0, 1)

    def test_parametric_chords_smoothing_and_continuation(self):
        x = np.linspace(0, 2*np.pi, 25)
        data = np.column_stack((np.cos(x), np.sin(x)))
        with self.api.splprep(data) as p:
            lengths = np.r_[0., np.cumsum(np.linalg.norm(np.diff(data, axis=0), axis=1))]
            self.assert_close(p.parameters, lengths/lengths[-1])
            self.assert_close(p(p.parameters), data)
        with self.api.fitpack_continuation() as state:
            with self.api.splprep(data, per=True, s=.03, state=state) as p:
                self.assertTrue(state.valid)
                self.assertLessEqual(np.sum((p(p.parameters)[:-1]-data[:-1])**2), .0302)
            with self.api.splprep(data, per=True, s=.01, task=1, state=state) as p:
                self.assertLessEqual(np.sum((p(p.parameters)[:-1]-data[:-1])**2), .0102)

    def test_modern_fits_parameters_supplied_knots_and_calculus(self):
        x = np.linspace(0, 3, 21); y = np.sin(x)
        coordinates = np.stack((y, 2*y+1), axis=1)[:, :, None]
        for k in (1, 2, 3, 5):
            with self.api.make_splrep(x, y, k=k) as fit:
                self.assert_close(fit(x), y)
                self.assert_close(fit(x+.03), reference.make_interp_spline(x, y, k=k)(x+.03))
            fit, parameters = self.api.make_splprep(coordinates, u=x, k=k)
            with fit:
                self.assert_close(parameters, x)
                self.assert_close(fit(x), coordinates)
                with fit.derivative() as d:
                    self.assert_close(d(x), reference.make_interp_spline(x, coordinates, k=k)(x, 1))
        w = np.linspace(.5, 1.2, len(x))
        with self.api.make_splrep(x, y, w=w, s=.02) as fit:
            knots = fit.t
            self.assertLessEqual(np.sum((w*(fit(x)-y))**2), .0201)
        with self.api.make_splrep(x, y, w=w, s=.02, t=knots) as fit:
            self.assertTrue(fit.valid)
        fit, parameters = self.api.make_splprep(coordinates, u=x, w=w, s=.02)
        with fit:
            knots = fit.t
            self.assertLessEqual(np.sum((w[:, None, None]*(fit(parameters)-coordinates))**2), .0201)
        fit, parameters = self.api.make_splprep(coordinates, u=x, w=w, s=.02, t=knots)
        with fit: self.assertTrue(fit.valid)

    def test_lifetimes_threads_and_invalid_options(self):
        def worker(i):
            with self.api.splrep([0, 1, 2, 3], np.arange(4.)+i) as p:
                return p([.3, .7])
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assert_close(list(pool.map(worker, range(8))), np.arange(8.)[:, None]+[.3, .7])
        p = self.api.splrep([0, 1, 2, 3], [0, 1, 2, 3]); p.close(); p.close()
        self.assertFalse(p.valid)
        with self.assertRaises(ValueError): p(.3)
        for options in (dict(k=0), dict(s=-1), dict(task=99), dict(w=[1, 2])):
            with self.assertRaises(ValueError): self.api.splrep([0, 1, 2, 3], [0, 1, 2, 3], **options)
        with self.assertRaises(ValueError): self.api.make_splrep([0, 1, 2, 3], [0, 1, 2, 3], w=[1]*4)
        with self.assertRaises(TypeError): self.api.splprep(np.ones((5, 2))+1j)

    def test_modern_periodic_flags_and_owned_transformations(self):
        x = np.linspace(0, 2*np.pi, 25)
        y = np.sin(x); y[-1] = y[0]
        coordinates = np.column_stack((y, np.cos(x)))
        coordinates[-1] = coordinates[0]
        q = np.linspace(-.3, 7., 21)
        for s in (0., .02):
            for parametric in (False, True):
                if parametric:
                    fit, parameters = self.api.make_splprep(
                        coordinates, u=x, s=s, bc_type='periodic')
                    self.assert_close(parameters, x)
                else:
                    fit = self.api.make_splrep(x, y, s=s, bc_type='periodic')
                with fit:
                    want = reference.BSpline(fit.t, fit.c, fit.k,
                                              extrapolate='periodic' if s == 0 else True)
                    self.assert_close(fit(q), want(q))
                    with fit.to_ppoly() as polynomial:
                        self.assert_close(polynomial(q), fit(q))
                    with fit.derivative() as derivative:
                        self.assert_close(derivative(q), want(q, 1))
                    with fit.antiderivative() as integral:
                        self.assert_close(integral(x), want.antiderivative()(x))
                        if s == 0: self.assertTrue(np.all(np.isnan(integral(-1.))))

    def test_native_extreme_degree_program(self):
        source = fixture.ROOT/'test/test_interpolate_tck_validation.f90'
        exe = self.folder/'test_interpolate_tck_validation.exe'
        fixture.run([self.compiler, *self.flags, '-I', self.folder, source, *self.objects, '-o', exe],
                    cwd=self.folder)
        fixture.run([exe], cwd=self.folder, env=self.environment)

    def test_strict_c_and_cpp_clients(self):
        headers = ('interpolate_polynomial_ownership', 'interpolate_fitpack',
                   'interpolate_tck_scalar', 'interpolate_tck_parametric',
                   'interpolate_tck_state', 'interpolate_bspline_channels')
        text = '\n'.join((fixture.ROOT/'include'/('scifort_generated_'+h+'.h')).read_text()
                         for h in headers)
        def call(name, **changes):
            symbol = 'scifort_'+name
            declaration = re.search(r'void '+symbol+r'\(([^;]+)\);', text)[1]
            args = re.findall(r'\barg_(\w+)\b', declaration)
            values = dict(n_x1='6', n_x2='2', n_y1='6', n_w1='0', n_t1='0', n_u1='0',
                n_bbox1='0', n_c1='2', n_c2='2', n_values1='2', n_parameters1='0',
                x='x', y='x', w='x', t='t', u='x', bbox='x', c='c', k='1',
                state='state', self='state', tck='tuple', destination='tuple', handle='&tuple',
                status='&status', values='values', used_values1='&used', parameters='parameters',
                used_parameters1='&used')
            for arg in args:
                if arg.startswith('has_'): values[arg] = '0'
                elif arg not in values: values[arg] = '0'
            values.update(changes)
            return symbol+'('+','.join(values[arg] for arg in args)+');'
        client = '\n'.join(['#include <limits.h>', '#include <math.h>', *[
            '#include "scifort_generated_'+h+'.h"' for h in headers], 'int main(void){',
            'void *tuple=0,*state=0,*parametric=0,*spline=0;',
            'int status=-1,used=-1,valid=-1;',
            'double x[6]={0,1,2,3,4,5},t[4]={0,0,1,1},c[4]={0,1,0,2};',
            'double u[2]={0,1},points[12]={0,1,2,3,4,5,0,2,4,6,8,10};',
            'double values[2]={777,777},parameters[6]={777,777,777,777,777,777};',
            call('interpolate_tck_scalar_create'), 'if(status)return 1;',
            call('interpolate_tck_state_create', handle='&state'), 'if(status)return 2;',
            call('interpolate_tck_parametric_create', handle='&parametric'), 'if(status)return 3;',
            call('interpolate_bspline_channels_create', handle='&spline'), 'if(status)return 4;',
            call('interpolate_tck_scalar_from_values', n_t1='4'), 'if(status)return 5;',
            call('interpolate_tck_scalar_from_values', n_t1='4', k='INT_MAX'),
            'if(status!=1)return 6;', call('interpolate_tck_scalar_evaluate_scalar', x='.5'),
            'if(status||fabs(values[0]-.5)>1e-12)return 7;',
            call('interpolate_tck_state_valid', values='&valid'), 'if(status||valid)return 8;',
            call('interpolate_fitpack_splrep_stateful'), 'if(status)return 9;',
            call('interpolate_tck_state_valid', values='&valid'), 'if(status||!valid)return 10;',
            call('interpolate_tck_scalar_evaluate_scalar', x='.5'),
            'if(status||fabs(values[0]-.5)>1e-12)return 11;',
            call('interpolate_tck_state_reset'), 'if(status)return 12;',
            call('interpolate_fitpack_splrep_stateful', has_task='1', task='1'),
            'if(status!=1)return 13;',
            call('interpolate_tck_parametric_from_values', n_t1='4', n_u1='2', u='u', destination='parametric'),
            'if(status)return 14;',
            call('interpolate_tck_parametric_evaluate_scalar', x='.5', tck='parametric'),
            'if(status||used!=2||fabs(values[0]-.5)>1e-12||fabs(values[1]-1)>1e-12)return 15;',
            call('interpolate_fitpack_make_splprep', x='points', destination='spline'),
            'if(status!=9||used!=6)return 16;',
            call('interpolate_bspline_channels_valid', self='spline', values='&valid'),
            'if(status||valid)return 17;',
            call('interpolate_fitpack_make_splprep', x='points', destination='spline', n_parameters1='6'),
            'if(status||used!=6||fabs(parameters[0])>1e-12||fabs(parameters[5]-1)>1e-12)return 18;',
            call('interpolate_bspline_channels_evaluate_scalar', self='spline', x='.5'),
            'if(status||used!=2||fabs(values[0]-2.5)>1e-11||fabs(values[1]-5)>1e-11)return 19;',
            call('interpolate_tck_scalar_destroy'), call('interpolate_tck_state_destroy', handle='&state'),
            call('interpolate_tck_parametric_destroy', handle='&parametric'),
            call('interpolate_bspline_channels_destroy', handle='&spline'),
            'return status || tuple!=0 || state!=0 || parametric!=0 || spline!=0;}'])+'\n'
        source = self.folder/'fitpack_client.c'; source.write_text(client, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler): self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_fitpack_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', fixture.ROOT/'include', source, self.path, '-o', exe], cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)


if __name__ == '__main__': unittest.main()
