# SPDX-License-Identifier: MIT
"""Generated dense linear optimization, assignment and native BVLS integration."""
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
from scifort.linear_optimization import LinearOptimization
import test_quadrature_c_api as fixture


class LinearOptimizationTests(unittest.TestCase):
    build_label = os.environ.get('SCIFORT_LINEAR_OPTIMIZATION_BUILD_LABEL', 'linear-optimization')

    @classmethod
    def setUpClass(cls):
        package = os.environ.get('SCIFORT_LINEAR_OPTIMIZATION_PACKAGE', 'scifort')
        generated = importlib.import_module(package+'._generated')
        original, plan = fixture._generated, fixture.PLAN
        fixture._generated = SimpleNamespace(Quadrature=generated.Linear_optimization)
        selected = os.environ.get('SCIFORT_LINEAR_OPTIMIZATION_PLAN')
        if selected:
            fixture.PLAN = json.loads((fixture.ROOT/selected).read_text())
        cls.roots = tuple(s for s in fixture.PLAN['sources']
                          if s.startswith('src/c_api/generated/linear_optimization_') and s.endswith('_generated.f90'))
        try:
            fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:
            fixture._generated, fixture.PLAN = original, plan
        cls.api = LinearOptimization(SimpleNamespace(linear_optimization=cls.raw))
        reference = cls.folder/('linear-reference'+('.dll' if os.name == 'nt' else '.so'))
        fixture.run([cls.compiler, *cls.flags, '-shared', '-fPIC', '-I', cls.folder,
            '-J', cls.folder, fixture.ROOT/'test/linear_optimization_reference.f90',
            *cls.objects, '-o', reference], cwd=cls.folder)
        cls.reference_library = C.CDLL(str(reference))
        cls.reference = cls.reference_library.linear_optimization_reference
        cls.reference.argtypes = [C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS')]
        cls.reference.restype = None

    def test_all_native_fields_for_valid_and_failed_results(self):
        a = np.array([[1., 0.], [1., 0.], [0., 1.]])
        b = [2., 1., 1.]
        a3 = np.array([[0., 1., 2.], [3., 0., 4.], [5., 6., 0.]])
        b3 = a3[::-1, ::-1].copy()
        cases = [
            ('linear_lsq', lambda: self.api.lsq_linear(a, b, lower=[0., 0.], upper=[1., np.inf])),
            ('linear_lsq', lambda: self.api.lsq_linear_slsqp(a, b, [0., 0.], [1., np.inf])),
            ('isotonic', lambda: self.api.isotonic_regression([3., 1., 2., 4.], weights=[1., 2., 1., 3.])),
            ('qap', lambda: self.api.quadratic_assignment(a3, b3, method='faq', maximize=True,
                partial_match=[[0, 1]], p0=np.full((2, 2), .5))),
            ('qap', lambda: self.api.quadratic_assignment(a3, b3, method='2opt', maximize=True,
                partial_match=[[0, 1]], partial_guess=[[1, 2]])),
            ('linprog', lambda: self.api.linprog([-1., -1.], a_ub=[[1., 2.], [4., 2.]], b_ub=[4., 12.])),
            ('milp', lambda: self.api.milp([-1., -2.], integrality=[1, 1], a=[[1., 1.]],
                b_l=[-np.inf], b_u=[2.5], upper=[3., 3.])),
            ('linear_lsq', lambda: self.api.lsq_linear(a, b, lower=[0., 0.], upper=[1., np.inf], maxiter=0)),
            ('isotonic', lambda: self.api.isotonic_regression([1.], weights=[0.])),
            ('linprog', lambda: self.api.linprog([1., 1.], a_ub=[[1., 1.]])),
            ('milp', lambda: self.api.milp([1.], integrality=[4])),
            ('qap', lambda: self.api.quadratic_assignment(a3, b3, partial_match=[[0, 0], [0, 1]])),
        ]
        for which, (label, call) in enumerate(cases):
            with self.subTest(case=which):
                data = np.zeros(128)
                counts = np.zeros(32, dtype=np.intc)
                text = np.zeros(180, dtype=np.intc)
                self.reference(which, data, counts, text)
                actual = call()
                k = d = 0
                for field, rank in LinearOptimization._fields[label].items():
                    value = getattr(actual, field)
                    if rank:
                        size = int(counts[d])
                        expected = data[k:k+size]
                        if (label, field) in (('qap', 'col_ind'), ('isotonic', 'blocks')):
                            expected = expected-1
                        if value.dtype.kind in 'iu':
                            np.testing.assert_array_equal(value, expected, err_msg=field)
                        else:
                            np.testing.assert_allclose(value, expected, rtol=2e-12, atol=3e-13, err_msg=field)
                        self.assertFalse(value.flags.writeable)
                        k += size
                        d += 1
                    else:
                        if field in ('cost', 'optimality', 'fun', 'mip_gap', 'mip_dual_bound'):
                            np.testing.assert_allclose(value, data[k], rtol=2e-12, atol=3e-13, err_msg=field)
                        else:
                            self.assertEqual(value, data[k], field)
                        k += 1
                if label in ('linear_lsq', 'linprog', 'milp'):
                    self.assertEqual(actual.message, ''.join(map(chr, text)).rstrip())

    def test_native_and_dependency_linear_least_squares(self):
        a = np.array([[1., 0.], [1., 0.], [0., 1.]])
        b = np.array([2., 1., 1.])
        for name in ('nnls', 'nnls_slsqp'):
            for matrix in (a, a.astype('>f8'), np.repeat(a, 2, axis=0)[::2]):
                value = getattr(self.api, name)(matrix, b)
                self.assertEqual(value.status, 0)
                self.assertTrue(value.success)
                np.testing.assert_allclose(value.x, [1.5, 1.], atol=2e-13)
                self.assertAlmostEqual(value.rnorm, np.sqrt(.5), places=13)
                self.assertFalse(value.x.flags.writeable)
            value = getattr(self.api, name)(a, [1.])
            self.assertEqual(value.status, -1)
            self.assertFalse(value.success)
            np.testing.assert_array_equal(value.x, [0., 0.])
        for name in ('lsq_linear', 'lsq_linear_slsqp'):
            value = getattr(self.api, name)(a, b, lower=[0., 0.], upper=[1., np.inf])
            self.assertTrue(value.success)
            np.testing.assert_allclose(value.x, [1., 1.], atol=3e-13)
            np.testing.assert_allclose(value.fun, [-1., 0., 0.], atol=3e-13)
            np.testing.assert_allclose(value.grad, [-1., 0.], atol=3e-13)
            self.assertAlmostEqual(value.cost, .5, places=13)
            self.assertLessEqual(value.optimality, 2e-13)
            self.assertTrue(value.message)
            self.assertIn('active_mask', value.values)
        # The unmodified native reference links to the exact pinned BVLS dependency.
        program = self.folder/('bvls-native-reference'+('.exe' if os.name == 'nt' else ''))
        fixture.run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
            fixture.ROOT/'test/optimize_linear_least_squares_slsqp_reference.f90',
            *self.objects, '-o', program], cwd=self.folder)
        self.assertIn('passed', fixture.run([program], cwd=self.folder, env=self.environment))

    def test_isotonic_weights_blocks_empty_and_validation(self):
        value = self.api.isotonic_regression([3., 1., 2., 4.], weights=[1., 2., 1., 3.])
        self.assertEqual(value.status, 0)
        np.testing.assert_allclose(value.x, [5/3, 5/3, 2., 4.])
        np.testing.assert_array_equal(value.blocks, [0, 2, 3, 4])
        np.testing.assert_array_equal(value.weights, [3., 1., 3.])
        self.assertFalse(value.blocks.flags.writeable)
        empty = self.api.isotonic_regression([], weights=[])
        self.assertTrue(empty.success)
        np.testing.assert_array_equal(empty.blocks, [0])
        self.assertFalse(self.api.isotonic_regression([1.], weights=[]).success)
        self.assertFalse(self.api.isotonic_regression([1.], weights=[0.]).success)
        reverse = self.api.isotonic_regression([1., 2., 3.], increasing=False)
        np.testing.assert_array_equal(reverse.x, [2., 2., 2.])

    def test_linear_assignment_rectangles_forbidden_edges_and_empty(self):
        from scipy.optimize import linear_sum_assignment
        for a in (np.array([[4., 1.], [2., 0.], [3., 2.]]), np.empty((0, 2)), np.empty((3, 0))):
            for maximize in (False, True):
                value = self.api.linear_sum_assignment(a, maximize=maximize)
                self.assertEqual(value.status, 0)
                expected = linear_sum_assignment(a, maximize=maximize)
                self.assertEqual(a[value.row_ind, value.col_ind].sum(), a[expected].sum())
                self.assertEqual(value.row_ind.size, min(a.shape))
                self.assertFalse(value.row_ind.flags.writeable)
        value = self.api.linear_sum_assignment(np.full((2, 2), np.inf))
        self.assertEqual(value.status, 2)
        self.assertEqual(value.row_ind.size, 0)
        value = self.api.linear_sum_assignment([[np.nan]])
        self.assertEqual(value.status, 1)
        self.assertEqual(value.col_ind.size, 0)

    def test_quadratic_assignment_seeds_score_and_index_conversion(self):
        a = np.array([[0., 1., 2.], [3., 0., 4.], [5., 6., 0.]])
        b = a[::-1, ::-1].copy()
        for method in ('FAQ', '2OPT'):
            options = (dict(p0=np.full((2, 2), .5)) if method == 'FAQ'
                       else dict(partial_guess=np.array([[1, 2]], dtype=np.int64)))
            value = self.api.quadratic_assignment(a, b, method=method,
                partial_match=[[0, 1]], maximize=True, **options)
            self.assertTrue(value.success)
            self.assertEqual(value.col_ind[0], 1)
            np.testing.assert_array_equal(np.sort(value.col_ind), np.arange(3))
            expected = np.sum(a*b[np.ix_(value.col_ind, value.col_ind)])
            self.assertEqual(value.fun, expected)
            self.assertEqual(self.api.quadratic_assignment_score(a, b, value.col_ind), expected)
        self.assertTrue(np.isnan(self.api.quadratic_assignment_score(a, b, [0, 0, 1])))
        with self.assertRaises(TypeError):
            self.api.quadratic_assignment_score(a, b, [0., 1., 2.])
        with self.assertRaises(OverflowError):
            self.api.quadratic_assignment_score(a, b, np.array([2**64-1], np.uint64))

    def test_linear_and_mixed_integer_programming_diagnostics(self):
        value = self.api.linprog([-1., -1.], a_ub=[[1., 2.], [4., 2.]], b_ub=[4., 12.])
        self.assertTrue(value.success)
        self.assertAlmostEqual(value.fun, -10/3, places=10)
        np.testing.assert_allclose(value.x, [8/3, 2/3], atol=3e-10)
        np.testing.assert_allclose(value.slack, [0., 0.], atol=3e-10)
        self.assertEqual(value.con.size, 0)
        self.assertTrue(value.message)
        missing = self.api.linprog([1., 1.], a_ub=np.ones((1, 2)))
        self.assertEqual(missing.status, -1)
        self.assertFalse(missing.success)
        value = self.api.milp([-1., -2.], integrality=[1, 1], a=[[1., 1.]],
            b_l=[-np.inf], b_u=[2.5], upper=[3., 3.])
        self.assertTrue(value.success)
        self.assertAlmostEqual(value.fun, -4.)
        np.testing.assert_allclose(value.x, [0., 2.], atol=1e-9)
        self.assertGreaterEqual(value.mip_node_count, 1)
        self.assertLessEqual(value.mip_gap, 1e-4)
        self.assertEqual(value.mip_dual_bound, value.fun)
        bad = self.api.milp([1.], integrality=[4])
        self.assertEqual(bad.status, -1)
        self.assertFalse(bad.success)

    def test_independent_threads_and_empty_native_least_squares(self):
        def work(i):
            value = self.api.isotonic_regression([3., 1., 2.], increasing=bool(i % 2))
            self.assertTrue(value.success)
            result = self.api.lsq_linear(np.eye(2), [1., 2.], lower=[0., 0.])
            np.testing.assert_array_equal(result.x, [1., 2.])
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work, range(16)))
        self.assertTrue(self.api.lsq_linear(np.empty((0, 2)), []).success)
        self.assertFalse(self.api.lsq_linear_slsqp(np.empty((0, 2)), [], [0., 0.], [1., 1.]).success)

    def test_strict_c_and_cpp_clients_and_negative_nnls_diagnostics(self):
        groups = ['linear_optimization_'+suffix for suffix in
                  ('ownership', 'results', 'lsq', 'lsq_slsqp', 'isotonic',
                   'assignment', 'qap', 'linprog', 'milp')]
        lines = ['#include "scifort_generated_'+g+'.h"' for g in groups]
        lines += ['#include <math.h>', 'int main(void){',
            'int status=0,code=0;double a[6]={1,1,0,0,0,1},b[3]={2,1,1},x[2]={0},rnorm=0;']
        for name, group in (('nnls', 'linear_optimization_lsq'), ('nnls_slsqp', 'linear_optimization_lsq_slsqp')):
            config = json.loads((fixture.ROOT/'bindings/cabi_config'/ (group+'.json')).read_text())
            p = config['subroutines'][name]
            header = (fixture.ROOT/'include'/ ('scifort_generated_'+group+'.h')).read_text()
            names = re.findall(r'\barg_(\w+)\b', re.search(r'void '+p['symbol']+r'\(([^;]+)\);', header)[1])
            values = {n: '0' for n in names}
            values.update(a='a', b='b', x='x', rnorm='&rnorm', status='&status', native_code='&code',
                          n_a_1='3', n_a_2='2', n_b='3', n_x='2')
            def call():
                return p['symbol']+'('+','.join(values[n] for n in names)+');'
            lines += [call(), 'if(status||code||fabs(x[0]-1.5)>1e-12||fabs(x[1]-1)>1e-12){return 1;}']
            values['n_b'] = '1'
            lines += [call(), 'if(status||code!=-1||x[0]!=0||x[1]!=0||rnorm!=0){return 2;}']
        lines += ['return 0;}']
        client = self.folder/'linear-client.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            executable = self.folder/('linear-'+compiler+('.exe' if os.name == 'nt' else ''))
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                '-I', fixture.ROOT/'include', client, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
