# SPDX-License-Identifier: MIT
"""Legacy interpolation, smoothing and snapshot polynomial-root callbacks."""
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import (Interpolation, POLYNOMIAL_GROUPS,
                                 LEGACY_INTERPOLATION_GROUPS)
import test_quadrature_c_api as fixture

GROUPS = POLYNOMIAL_GROUPS + LEGACY_INTERPOLATION_GROUPS


def real_roots(coefficients, lower, upper):
    roots = np.roots(coefficients)
    return np.sort(roots.real[(np.abs(roots.imag) < 1e-12) &
                              (roots.real >= lower) & (roots.real <= upper)])


class LegacySmoothingTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',) + tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = 'legacy-smoothing-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def assert_close(self, actual, expected, tolerance=3e-10):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def test_all_legacy_modes_real_complex_layouts_and_shapes(self):
        x = np.linspace(0, 3, 9)
        query = np.linspace(.03, 2.98, 20).reshape(4, 5)
        kinds = ('linear', 'nearest', 'nearest-up', 'previous', 'next', 'zero',
                 'slinear', 'quadratic', 'cubic')
        for kind in kinds:
            for complex_data in (False, True):
                y = np.sin(x) + (1j*np.cos(x) if complex_data else 0)
                for data in (y, np.stack((y, 2*y+1), axis=1)[:, :, None]):
                    want = reference.interp1d(x, data, kind=kind, axis=0)
                    for values in (data, data.astype('>c16' if complex_data else '>f8')):
                        with self.api.interp1d(x[::-1], values[::-1], kind=kind) as f:
                            self.assertTrue(f.valid)
                            self.assert_close(f(query), want(query))
                            self.assert_close(f(.4), want(.4))
                            self.assertEqual(f(np.empty((2, 0))).shape, (2, 0)+data.shape[1:])
                    with self.api.interp1d(x, data, kind=kind, assume_sorted=True) as f:
                        self.assert_close(f(query), want(query))

    def test_legacy_bounds_fills_extrapolation_and_invalid_inputs(self):
        x = np.arange(5.)
        for data in (x*x, x*x+1j*x):
            with self.api.interp1d(x, data) as f:
                with self.assertRaises(ValueError): f(-1)
                with self.assertRaises(ValueError): f(np.nan)
            with self.api.interp1d(x, data, bounds_error=False) as f:
                self.assertTrue(np.isnan(f(-1)))
            with self.api.interp1d(x, data, bounds_error=False,
                                   fill_below=-7, fill_above=12) as f:
                self.assert_close(f([-1, 5]), [-7, 12])
            for kind in ('linear', 'quadratic', 'cubic'):
                want = reference.interp1d(x, data, axis=0, kind=kind, fill_value='extrapolate')
                with self.api.interp1d(x, data, kind=kind, extrapolate=True) as f:
                    self.assert_close(f([-1, 5]), want([-1, 5]))
        for xx, yy, options in (([0], [0], {}), ([0, 0], [1, 2], {}),
                                ([1, 0], [0, 1], {'assume_sorted': True}),
                                ([0, 1], [0, 1], {'kind': 'cubic'}),
                                ([0, 1], [0, np.inf], {}),
                                ([0, 1], [0, 1], {'bounds_error': True, 'extrapolate': True})):
            with self.assertRaises(ValueError): self.api.interp1d(xx, yy, **options)
        f = self.api.interp1d([0, 1], [0, 1]); f.close(); f.close()
        self.assertFalse(f.valid)
        with self.assertRaises(ValueError): f(.5)

    def test_smoothing_fixed_penalties_weights_and_shapes(self):
        x = np.linspace(0, 3, 19)**1.1
        y = np.sin(x)+.02*np.cos(11*x)
        w = np.linspace(.4, 1.7, len(x))
        q = np.linspace(-.1, 3, 33).reshape(3, 11)
        for data in (y, y[:, None, None]*np.arange(1., 5.).reshape(1, 2, 2)):
            for lam in (0., .02, 3.):
                for weights in (None, w):
                    result, penalties = self.api.make_smoothing_spline(
                        x, data.astype('>f8'), w=weights, lam=lam, return_penalty=True)
                    with result:
                        flat = data.reshape((len(x), -1), order='F')
                        expected = np.column_stack([
                            reference.make_smoothing_spline(x, flat[:, j], w=weights, lam=lam)(q.ravel(order='F'))
                            for j in range(flat.shape[1])]).reshape(q.shape+data.shape[1:], order='F')
                        self.assert_close(result(q), expected, 2e-8)
                        self.assert_close(penalties, np.full(data.shape[1:], lam))
                        self.assertEqual(result(np.empty((0, 2))).shape, (0, 2)+data.shape[1:])
                        with result.derivative() as derivative:
                            self.assertTrue(np.all(np.isfinite(derivative(x))))

    def test_smoothing_gcv_independent_channels_and_invalid_requests(self):
        x = np.linspace(0, 4, 31)
        y = np.column_stack((np.sin(x)+.1*np.cos(17*x), x*x+.05*np.sin(21*x)))
        fit, penalties = self.api.make_smoothing_spline(x, y, return_penalty=True)
        with fit:
            for j in range(2):
                scalar, penalty = self.api.make_smoothing_spline(x, y[:, j], return_penalty=True)
                with scalar:
                    self.assert_close(fit(x)[:, j], scalar(x))
                    self.assert_close(penalties[j], penalty)
            self.assertTrue(np.all(penalties >= 0))
        for xx, yy, opts in ((x[:4], y[:4], {}), (x[::-1], y, {}),
                             (x, y, {'lam': -1}), (x, y, {'lam': np.nan}),
                             (x, y, {'w': np.zeros(len(x))}), (x, y, {'w': [1]})):
            with self.assertRaises(ValueError): self.api.make_smoothing_spline(xx, yy, **opts)
        with self.assertRaises(TypeError): self.api.make_smoothing_spline(x, y+1j)

    def test_root_callbacks_channels_descending_and_solve(self):
        for x, c in (([0, 2], [[1], [-1]]), ([2, 0], [[1], [1]])):
            with self.api.ppoly(c, x) as p:
                self.assert_close(p.roots(root_solver=real_roots), p.roots())
                self.assert_close(p.solve(.5, root_solver=real_roots), p.solve(.5))
                self.assertEqual(p.roots(root_solver=lambda *args: np.array([])).size, 0)
        c = np.array([[[1., 2.]], [[-1., -3.]]])
        with self.api.ppoly(c, [0, 2]) as p:
            for channel in (0, 1):
                self.assert_close(p.roots(channel=channel, root_solver=real_roots),
                                  p.roots(channel=channel))
        with self.api.ppoly([[1., 1.], [-.5, -.5]], [0, 1, 2]) as p:
            self.assert_close(p.roots(root_solver=real_roots), p.roots())
        for c in ([[0., 0.]], [[-1., 1.]]):
            with self.api.ppoly(c, [0, 1, 2]) as p:
                self.assert_close(p.roots(root_solver=real_roots), p.roots())

    def test_root_callback_snapshot_lifetime_exceptions_and_reentry(self):
        p = self.api.ppoly([[1., 1.], [-.5, -.5]], [0, 1, 2])
        calls = []
        def closing(c, lo, hi):
            self.assertFalse(c.flags.writeable)
            p.close()
            calls.append(c.copy())
            with self.api.ppoly([[1.], [-.25]], [0, 1]) as nested:
                self.assert_close(nested.roots(root_solver=real_roots), [.25])
            return real_roots(c, lo, hi)
        self.assert_close(p.roots(root_solver=closing, discontinuity=False), [.5, 1.5])
        self.assertTrue(p.closed); self.assertEqual(len(calls), 2)
        with self.api.ppoly([[1.], [-.5]], [0, 1]) as p:
            marker = RuntimeError('callback failure')
            def fail(*args): raise marker
            with self.assertRaises(RuntimeError) as caught: p.roots(root_solver=fail)
            self.assertIs(caught.exception, marker)
            for callback in (lambda *a: [[.5]], lambda *a: [.5+0j], lambda *a: ['.5']):
                with self.assertRaises((TypeError, ValueError)): p.roots(root_solver=callback)
            self.assert_close(p.roots(), [.5])
        def worker(i):
            with self.api.ppoly([[1.], [-i/10]], [0, 1]) as p:
                return p.roots(root_solver=real_roots)[0]
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assert_close(list(pool.map(worker, range(1, 9))), np.arange(1, 9)/10)
        with self.api.ppoly([[1.], [-.5]], [0, 1]) as p:
            def extending(c, lo, hi):
                p.extend([[1.], [-.25]], [2.])
                return real_roots(c, lo, hi)
            self.assert_close(p.roots(root_solver=extending, discontinuity=False,
                                      extrapolate=False), [.5])
            self.assert_close(p.roots(discontinuity=False), [.5, 1.25])

    def test_native_programs(self):
        for name in ('test_interpolate_legacy', 'test_interpolate_smoothing',
                     'test_interpolate_piecewise', 'test_interpolate_piecewise_roots_complex'):
            source = fixture.ROOT/'test'/(name+'.f90')
            if not source.exists():
                self.fail('missing native regression: '+name)
            exe = self.folder/(name+'.exe')
            fixture.run([self.compiler, *self.flags, '-I', self.folder, source,
                         *self.objects, '-o', exe], cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)

    def test_raw_capacities_and_failed_constructor_preservation(self):
        owner = self.groups['interpolate_polynomial_ownership']
        h = owner.legacy_real_create().outputs['handle']
        self.addCleanup(h.close)
        ctor = self.groups['interpolate_legacy']
        raw = self.groups['interpolate_legacy_real']
        self.assertEqual(ctor.from_real_vector([0, 1], [0, 2], destination=h).status, 0)
        request = raw.evaluate_many(h, [.25, .75])
        self.assertEqual(request.status, 9)
        self.assertEqual(request.outputs['used_values1'], 2)
        self.assertEqual(request.outputs['used_values2'], 1)
        self.assertEqual(ctor.from_real_vector([0, 0], [9, 9], destination=h).status, 1)
        self.assert_close(raw.evaluate_many(h, [.25, .75], n_values1=2,
                                           n_values2=1).outputs['values'][:, 0], [.5, 1.5])
        for kind, data in (('real', [0., 2.]), ('complex', [0., 2.+1j])):
            handle = getattr(owner, 'legacy_'+kind+'_create')().outputs['handle']
            self.addCleanup(handle.close)
            self.assertEqual(getattr(ctor, 'from_'+kind+'_vector')(
                [0, 1], data, destination=handle).status, 0)
            methods = self.groups['interpolate_legacy_'+kind]
            self.assertEqual(methods.channels(handle).outputs['values'], 1)
            self.assert_close(methods.value(handle, .5).outputs['values'], data[1]/2)
            self.assert_close(methods.evaluate_one(handle, .5, n_values1=1).outputs['values'],
                              [data[1]/2])
        p = self.api.make_smoothing_spline(np.arange(6.), np.arange(6.), lam=.1)
        self.addCleanup(p.close)
        before = p([.5, 2.5])
        self.assertEqual(self.groups['interpolate_smoothing'].scalar(
            np.arange(4.), np.arange(4.), destination=p._handle).status, 1)
        self.assert_close(p([.5, 2.5]), before)

    def test_strict_c_and_cpp_clients(self):
        source = self.folder/'legacy_smoothing_client.c'
        source.write_text(C_CLIENT, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler): self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_legacy_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', fixture.ROOT/'include', source, self.path,
                         '-o', exe], cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)


C_CLIENT = r'''
#include <math.h>
#include "scifort_generated_interpolate_polynomial_ownership.h"
#include "scifort_generated_interpolate_legacy.h"
#include "scifort_generated_interpolate_legacy_real.h"
#include "scifort_generated_interpolate_smoothing.h"
#include "scifort_generated_interpolate_ppoly_real.h"
#include "scifort_generated_interpolate_piecewise_callbacks.h"
struct context { int mode, calls; double result; void **owner; };
static int solver(int n, const double *c, double lo, double hi,
                  int *count, const double **values, void *context) {
    struct context *ctx=(struct context *)context;
    int status=0;
    ++ctx->calls;
    if(n!=2 || c[0]==0) return 3;
    ctx->result=-c[1]/c[0];
    *count=(ctx->result>=lo && ctx->result<=hi)?1:0;
    *values=&ctx->result;
    if(ctx->mode==1) return 4;
    if(ctx->mode==2) *count=-1;
    if(ctx->mode==3) { *count=1; *values=0; }
    if(ctx->mode==4) { *count=0; *values=0; }
    if(ctx->mode==5) scifort_interpolate_ppoly_real_destroy(ctx->owner,&status);
    return status;
}
int main(void) {
    void *f=0, *p=0;
    int status=-1, used=-1, u2=-1, mode;
    double x[6]={0,1,2,3,4,5}, y[6]={0,2,4,6,8,10}, v[2]={777,777};
    double c[2]={1,-.5}, breaks[2]={0,1}, penalty=-1;
    struct context ctx={0,0,0,&p};
    scifort_interpolate_legacy_real_create(&f,&status);
    if(status || !f) return 1;
    scifort_interpolate_ppoly_real_create(&p,&status);
    if(status || !p) return 2;
    scifort_interpolate_legacy_from_real_vector(6,6,x,y,0,0,0,0,0,0,0,0,0,0,0,0,0,0,&status,f);
    if(status) return 3;
    scifort_interpolate_legacy_real_evaluate_many(2,0,0,f,x,&status,&used,&u2,v);
    if(status!=9 || used!=2 || u2!=1 || v[0]!=777) return 4;
    scifort_interpolate_legacy_real_evaluate_many(2,2,1,f,x,&status,&used,&u2,v);
    if(status || v[0]!=0 || v[1]!=2) return 5;
    scifort_interpolate_smoothing_scalar(6,6,0,x,y,0,x,1,.1,&status,&penalty,p);
    if(status || fabs(penalty-.1)>1e-15) return 6;
    scifort_interpolate_ppoly_real_from_scalar(2,1,2,c,breaks,0,0,0,0,&status,p);
    if(status) return 7;
    for(mode=0;mode<=5;++mode) {
        ctx.mode=mode; ctx.calls=0; v[0]=777;
        scifort_interpolate_piecewise_callbacks_roots_with_solver(
            2,p,1,0,1,0,0,0,&status,solver,&ctx,&used,v);
        if(ctx.calls!=1) return 8;
        if(mode>=1 && mode<=3) { if(status!=9 || v[0]!=777) return 9; }
        else if(mode==4) { if(status || used!=0) return 10; }
        else if(status || used!=1 || fabs(v[0]-.5)>1e-14) return 11;
    }
    if(p) return 12;
    scifort_interpolate_legacy_real_destroy(&f,&status);
    return status || f!=0;
}
'''


if __name__ == '__main__':
    unittest.main()
