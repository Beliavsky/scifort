# SPDX-License-Identifier: MIT
"""Full native least-squares result/callback agreement through generated interfaces."""
import ctypes as C
import importlib
import json
import os
import re
import shutil
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import unittest
import numpy as np
from scifort.least_squares import NonlinearLeastSquares
import test_quadrature_c_api as fixture


class LeastSquaresTests(unittest.TestCase):
    roots = tuple('src/c_api/generated/'+name+'_generated.f90' for name in
                  ('least_squares_ownership', 'least_squares_solvers', 'least_squares_results'))
    build_label = os.environ.get('SCIFORT_LEAST_SQUARES_BUILD_LABEL', 'least-squares')

    @classmethod
    def setUpClass(cls):
        package = os.environ.get('SCIFORT_LEAST_SQUARES_PACKAGE', 'scifort')
        generated = importlib.import_module(package+'._generated')
        original, plan = fixture._generated, fixture.PLAN
        fixture._generated = SimpleNamespace(Quadrature=generated.Least_squares)
        selected = os.environ.get('SCIFORT_LEAST_SQUARES_PLAN')
        if selected:
            fixture.PLAN = json.loads((fixture.ROOT/selected).read_text())
        try:
            fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:
            fixture._generated, fixture.PLAN = original, plan
        cls.api = NonlinearLeastSquares(SimpleNamespace(least_squares=cls.raw))
        reference = cls.folder/('least-squares-reference'+('.dll' if os.name == 'nt' else '.so'))
        fixture.run([cls.compiler, *cls.flags, '-shared', '-fPIC', '-I', cls.folder,
            '-J', cls.folder, fixture.ROOT/'test/least_squares_reference.f90',
            *cls.objects, '-o', reference], cwd=cls.folder)
        cls.reference_library = C.CDLL(str(reference))
        cls.reference = cls.reference_library.least_squares_reference
        cls.reference.argtypes = [C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS')]
        cls.reference.restype = None

    @staticmethod
    def residual(x):
        if x.flags.writeable:
            raise AssertionError('callback arrays must be read-only')
        return x[0]+x[1]*np.arange(3.)-np.array([1., 3., 5.])

    @staticmethod
    def jacobian(x):
        return np.column_stack((np.ones(3), np.arange(3.)))

    def compare_native(self, actual, which, label):
        data = np.zeros(100)
        counts = np.zeros(50, dtype=np.intc)
        text = np.zeros(176, dtype=np.intc)
        self.reference(which, data, counts, text)
        k = d = 0
        for field, rank in NonlinearLeastSquares._fields[label].items():
            value = getattr(actual, field)
            if rank:
                shape = tuple(counts[d:d+rank])
                size = int(np.prod(shape))
                expected = data[k:k+size].reshape(shape, order='F')
                np.testing.assert_allclose(value, expected, rtol=3e-12, atol=4e-14, err_msg=field)
                self.assertFalse(value.flags.writeable)
                k += size
                d += rank
            else:
                if field in ('nfev', 'njev', 'status', 'success', 'jac_is_operator'):
                    self.assertEqual(value, data[k], field)
                else:
                    np.testing.assert_allclose(value, data[k], rtol=3e-12, atol=4e-14, err_msg=field)
                k += 1
        self.assertEqual(actual.message, ''.join(map(chr, text[:160])).rstrip())
        if label == 'least_squares':
            self.assertEqual(actual.method, ''.join(map(chr, text[160:])).rstrip())

    def test_all_fields_match_native_across_methods_and_callbacks(self):
        t = np.arange(3.)
        model = lambda t, p: p[0]+p[1]*t
        cases = [
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3)),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                x_scale='JAC', jac=self.jacobian, method='DOGBOX', loss='soft_l1',
                lower=[-1., -1.], upper=[3., 4.], callback=lambda *a: False)),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                method='lm', jac=self.jacobian)),
            ('leastsq', lambda: self.api.leastsq(self.residual, [0., 0.], 3,
                jac=self.jacobian, diag=[1., 2.])),
            ('curve_fit', lambda: self.api.curve_fit(model, t, [1., 3., 5.], [0., 0.],
                jac=lambda t, p: np.column_stack((np.ones(t.size), t)),
                sigma=[1., 2., 3.], absolute_sigma=True)),
            ('curve_fit', lambda: self.api.curve_fit(model, t, [1., 3., 5.], [0., 0.],
                method='trf', lower=[-1., -1.], upper=[3., 4.])),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                tr_solver='lsmr', jac_matvec=lambda x, v: v[0]+v[1]*t,
                jac_rmatvec=lambda x, v: np.array([np.sum(v), v[1]+2*v[2]]))),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                callback=lambda *a: True)),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                tr_solver='lsmr', jac_sparsity=np.ones((3, 2), dtype=bool))),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                loss_fun=lambda z: (z, np.ones(z.size), np.zeros(z.size)))),
            ('least_squares', lambda: self.api.least_squares(self.residual, [0., 0.], 3,
                diff_scheme='cs', complex_fun=self.residual)),
            ('curve_fit', lambda: self.api.curve_fit(model, t, [1., 3., 5.], [0., 0.],
                method='trf', diff_scheme='cs', complex_model=model)),
        ]
        for which, (label, call) in enumerate(cases):
            with self.subTest(case=which):
                self.compare_native(call(), which, label)

    def test_stop_scalars_numerical_failures_and_owned_rollback(self):
        seen = []
        def stop(x, f, cost, nit, nfev):
            self.assertIsInstance(cost, float)
            self.assertIsInstance(nit, int)
            self.assertIsInstance(nfev, int)
            self.assertFalse(x.flags.writeable)
            self.assertFalse(f.flags.writeable)
            seen.append((cost, nit, nfev))
            return True
        result = self.api.least_squares(self.residual, [0., 0.], 3, callback=stop)
        self.assertTrue(seen)
        self.assertFalse(result.success)
        self.compare_native(result, 7, 'least_squares')
        invalid = self.api.least_squares(self.residual, [0., 0.], 3, lower=[])
        self.assertFalse(invalid.success)
        self.assertIn('match', invalid.message)
        h = self.raw.least_squares_create().outputs['handle']
        try:
            method = self.raw.least_squares_numeric_scale
            self.assertEqual(method(self.residual, [0., 0.], 3, destination=h).status, 0)
            before = self.raw.least_squares_result_nfev(h).outputs['value']
            calls = []
            error = KeyboardInterrupt('exact least-squares callback failure')
            def fail(x):
                calls.append(1)
                raise error
            with self.assertRaises(KeyboardInterrupt) as caught:
                method(fail, [0., 0.], 3, destination=h)
            self.assertIs(caught.exception, error)
            self.assertEqual(calls, [1])
            self.assertEqual(self.raw.least_squares_result_nfev(h).outputs['value'], before)
            calls.clear()
            self.assertEqual(method(fail, [0., 0.], 3,
                jac_sparsity=np.full((3, 2), 4, dtype=np.intc), destination=h).status, 9)
            self.assertFalse(calls)
            self.assertEqual(self.raw.least_squares_result_nfev(h).outputs['value'], before)
        finally:
            h.close()
        with self.assertRaisesRegex(TypeError, 'boolean'):
            self.api.least_squares(self.residual, [0., 0.], 3, callback=lambda *a: None)

    def test_empty_present_arrays_reentry_and_independent_threads(self):
        def work(i):
            def callback(*args):
                inner = self.api.leastsq(self.residual, [0., 0.], 3)
                self.assertTrue(inner.success)
                return False
            result = self.api.least_squares(self.residual, [0., 0.], 3,
                jac=self.jacobian, x_scale=[1., 2.], lower=[-1., -1.], upper=[3., 4.],
                callback=callback)
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.x, [1., 2.], atol=2e-8)
            empty = self.api.least_squares(self.residual, [0., 0.], 3,
                jac_sparsity=np.empty((0, 2), dtype=np.intc))
            self.assertFalse(empty.success)
            self.assertIn('shape', empty.message)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work, range(8)))

    def test_strict_c_and_cpp_clients_call_all_four_variants(self):
        header = (fixture.ROOT/'include/scifort_generated_least_squares_solvers.h').read_text()
        lines = ['#include "scifort_generated_least_squares_ownership.h"',
                 '#include "scifort_generated_least_squares_solvers.h"',
                 '#include "scifort_generated_least_squares_results.h"',
                 '#include <stddef.h>', '#include <math.h>',
                 'static int residual(int n,const double*x,int m,double*y,void*context){',
                 '(void)context;if(n!=2||m!=3){return 17;}',
                 'for(int i=0;i<m;i++){y[i]=x[0]+x[1]*i-(1+2*i);}return 0;}',
                 'static int model(int m,const double*t,int n,const double*p,int k,double*y,void*context){',
                 '(void)context;if(n!=2||m!=k){return 18;}',
                 'for(int i=0;i<k;i++){y[i]=p[0]+p[1]*t[i];}return 0;}',
                 'int main(void){int status=0,success=0;void*handle=NULL;',
                 'double x[2]={0,0},t[3]={0,1,2},y[3]={1,3,5},dummy=0;int mask=0;',
                 '(void)dummy;(void)mask;']
        config = json.loads((fixture.ROOT/'bindings/cabi_config/least_squares_solvers.json').read_text())
        for name, policy in config['subroutines'].items():
            label = 'least_squares' if name.startswith('least_squares_') else name
            lines += ['scifort_'+label+'_result_create(&handle,&status);', 'if(status){return 1;}']
            declaration = re.search(r'void '+policy['symbol']+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', declaration)
            values = dict(destination='handle', status='&status', fun='residual', model='model',
                x0='x', p0='x', xdata='t', ydata='y', m='3', x_scale='1')
            for arg in names:
                if arg in values:
                    continue
                if arg in policy['shapes']:
                    values[arg] = '&mask' if arg == 'jac_sparsity' else '&dummy'
                elif arg in policy['callbacks'] or arg.endswith('_context'):
                    values[arg] = 'NULL'
                elif arg in ('n_x0', 'n_p0'):
                    values[arg] = '2'
                elif arg in ('n_xdata', 'n_ydata'):
                    values[arg] = '3'
                else:
                    values[arg] = '0'
            # The numeric-scale overload has a pointer input, unlike the selector overload.
            if name.endswith('numeric_scale'):
                values['x_scale'] = '&dummy'
            lines += [policy['symbol']+'('+','.join(values[arg] for arg in names)+');',
                      'if(status){return 2;}',
                      'scifort_'+label+'_result_success(handle,&success,&status);',
                      'if(status||!success){return 3;}',
                      'scifort_'+label+'_result_destroy(&handle,&status);',
                      'if(status||handle){return 4;}']
        lines += ['return 0;}']
        client = self.folder/'least-squares-client.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            executable = self.folder/('least-squares-'+compiler+('.exe' if os.name == 'nt' else ''))
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                '-I', fixture.ROOT/'include', client, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
