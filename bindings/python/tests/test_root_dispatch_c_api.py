# SPDX-License-Identifier: MIT
"""Complete native root dispatch and higher-order Newton-Krylov callback integration."""
import inspect
import os
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import test_vector_roots_c_api as fixture


class RootDispatchTests(unittest.TestCase):
    roots = fixture.VectorRootsTests.roots
    build_label = os.environ.get('SCIFORT_ROOT_DISPATCH_BUILD_LABEL', 'root-dispatch')
    setUpClass = classmethod(fixture.VectorRootsTests.setUpClass.__func__)

    def compare_native(self, value, which, custom=0):
        data = np.zeros(15)
        counts = np.zeros(13, dtype=np.intc)
        text = np.zeros(176, dtype=np.intc)
        self.reference(which, custom, data, counts, text)
        for field, expected in zip(('nfev', 'njev', 'nit', 'status', 'success'), counts):
            self.assertEqual(getattr(value, field), expected, field)
        for field, start, shape in (
                ('x', 0, (counts[5],)), ('fun', 2, (counts[6],)),
                ('fjac', 4, tuple(counts[7:9])), ('r', 8, (counts[9],)),
                ('qtf', 11, (counts[10],)), ('ipvt', 13, (counts[11],))):
            expected = data[start:start+int(np.prod(shape))].reshape(shape, order='F')
            np.testing.assert_allclose(getattr(value, field), expected, rtol=2e-13, atol=3e-14)
            self.assertFalse(getattr(value, field).flags.writeable)
        self.assertEqual(value.method, ''.join(map(chr, text[:16])).rstrip())
        self.assertEqual(value.message, ''.join(map(chr, text[16:])).rstrip())

    @staticmethod
    def residual(x):
        return np.array([1., 2.])-x

    def test_ten_methods_and_newton_match_every_native_field(self):
        methods = ('hybr', 'broyden1', 'broyden2', 'anderson', 'linearmixing',
                   'diagbroyden', 'excitingmixing', 'lm', 'df-sane', 'krylov')
        for which, method in enumerate(methods):
            for custom in (0, 1):
                with self.subTest(method=method, custom=custom):
                    options = {} if which not in range(1, 7) else dict(
                        alpha=1., maxiter=100, fatol=1e-10)
                    if custom and method in ('hybr', 'lm'):
                        options['jac'] = lambda x: -np.eye(x.size)
                    elif custom and method != 'df-sane':
                        options['tol_norm'] = lambda x: np.max(np.abs(x))
                    value = self.api.root(self.residual, [0., 0.], method=method, **options)
                    self.compare_native(value, which, custom)
        for custom in (0, 1):
            options = dict(tol_norm=lambda x: np.max(np.abs(x))) if custom else {}
            self.compare_native(self.api.newton_krylov(self.residual, [0., 0.], **options), 10, custom)

    def test_custom_inner_solver_operator_lifetime_and_native_fields(self):
        held = []
        def inner(action, preconditioner, rhs, rtol, budget):
            self.assertFalse(rhs.flags.writeable)
            self.assertGreater(budget, 0)
            self.assertGreaterEqual(rtol, 0.)
            held.extend((action, preconditioner))
            _, ok = preconditioner(rhs)
            self.assertTrue(ok)
            columns = [action(e) for e in np.eye(rhs.size)]
            self.assertTrue(all(ok for _, ok in columns))
            matrix = np.column_stack([y for y, _ in columns])
            return np.linalg.solve(matrix, rhs), True
        for which, name in ((11, 'root'), (12, 'newton_krylov')):
            trace = []
            options = dict(method='krylov') if name == 'root' else {}
            value = getattr(self.api, name)(self.residual, [0., 0.], inner_solver=inner,
                inner_m=lambda v: v, inner_m_update=lambda x, f: trace.append(x.copy()),
                jacobian_product=lambda x, v: (-v, True), **options)
            self.compare_native(value, which)
            self.assertTrue(trace)
            for action in held:
                with self.assertRaisesRegex(RuntimeError, 'expired'):
                    action([1., 2.])
        def foreign_error(action, preconditioner, rhs, rtol, budget):
            return action(rhs)
        error = KeyboardInterrupt('actual native Jacobian callback exception')
        def fail(x, v):
            raise error
        for name in ('root', 'newton_krylov'):
            options = dict(method='krylov') if name == 'root' else {}
            try:
                getattr(self.api, name)(self.residual, [0., 0.], inner_solver=foreign_error,
                                       jacobian_product=fail, **options)
            except KeyboardInterrupt as caught:
                self.assertIs(caught, error)
            else:
                self.fail('nested actual-native callback exception was lost')

    def test_nonsymmetric_and_rectangular_lm_workspaces(self):
        def residual(x):
            return np.array([x[0]+2*x[1]-5, 3*x[0]+4*x[1]-11])
        value = self.api.root(residual, [0., 0.], method='lm',
                              jac=lambda x: np.array([[1., 2.], [3., 4.]]))
        self.compare_native(value, 13)
        matrix = np.array([[1., 2.], [3., 4.], [5., 6.]])
        rhs = matrix@np.array([1., 2.])
        value = self.api.root(lambda x: matrix@x-rhs, [0., 0.], method='lm', m=3,
                              jac=lambda x: matrix)
        self.assertTrue(value.success)
        np.testing.assert_allclose(value.x, [1., 2.], rtol=1e-12, atol=1e-12)
        self.assertEqual(value.fun.shape, (3,))
        self.assertEqual(value.fjac.shape, (2, 3))
        self.assertEqual(value.ipvt.shape, (2,))

    def test_large_matrix_free_call_hybrid_guard_and_optional_arrays(self):
        value = self.api.root(lambda x: -x, np.zeros(50000), method='krylov')
        self.assertTrue(value.success)
        self.assertEqual(value.x.size, 50000)
        for method in (None, 'hybr'):
            with self.assertRaisesRegex(ValueError, 'status 9'):
                self.api.root(lambda x: -x, np.zeros(50000), method=method)
        # Seven present arrays avoid exponential presence branches. Native validation
        # handles the incompatible option combination and retains its failure message.
        value = self.api.root(self.residual, [0., 0.], method='krylov',
            band=np.empty(0, dtype=np.intc), diag=[],
            inner_m_diag=[], inner_m_diag_rank_one_right=[],
            inner_m_diag_rank_two_right=np.empty((0, 2)),
            inner_m_diag_rank_two_symmetric_base=[], inner_m_diag_rank_two_nonsymmetric_base=[])
        self.assertFalse(value.success)
        self.assertTrue(value.message)
        for name in ('root', 'newton_krylov'):
            options = dict(method='krylov') if name == 'root' else {}
            value = getattr(self.api, name)(self.residual, [0., 0.], inner_m_diag=[1.], **options)
            self.assertFalse(value.success)
            self.assertTrue(value.message)

    def test_parameter_signatures_and_nested_concurrent_solves(self):
        self.assertEqual(len(inspect.signature(self.api.root).parameters), 87)
        self.assertEqual(len(inspect.signature(self.api.newton_krylov).parameters), 68)
        def nested(x):
            result = self.api.root(self.residual, [0., 0.], method='hybr')
            self.assertTrue(result.success)
            return result.x-x
        self.assertTrue(self.api.newton_krylov(nested, [0., 0.]).success)
        def work(index):
            if index % 2:
                value = self.api.newton_krylov(self.residual, [0., 0.],
                    inner_m_diag_auto=False, inner_check_residual=True,
                    inner_method='GMRES', jacobian_diff_scheme='3-point',
                    jacobian_step_mode='global', inner_orthogonalization='twice')
            else:
                value = self.api.root(self.residual, [0., 0.], method='HYBR',
                                      band=[0, 0], diag=[1., 1.], factor=1., eps=1e-8)
            self.assertTrue(value.success)
            np.testing.assert_allclose(value.x, [1., 2.], atol=1e-5)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work, range(12)))


if __name__ == '__main__':
    unittest.main()
