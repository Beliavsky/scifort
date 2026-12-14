# SPDX-License-Identifier: MIT
"""Generated sparse systems, factors, least squares and spectral interfaces."""
import copy
import os
import pickle
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from scipy.sparse import linalg as spla
from scifort import _generated
from scifort.sparse import Sparse, SPARSE_GROUPS, _owner, _checked
from scifort.sparse_solvers import SOLVER_GROUPS
import test_quadrature_c_api as fixture

GROUPS = SPARSE_GROUPS+SOLVER_GROUPS
A = np.diag(np.arange(4., 9.))+np.diag(np.ones(4), 1)+np.diag(np.ones(4), -1)
B = np.arange(1., 6.)


class SparseSolverTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('SOLVER_BUILD_LABEL', 'sparse-solvers-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated, g.capitalize())(cls.library) for g in GROUPS}
        cls.api = Sparse(cls.groups)
        cls.solvers = cls.api.linalg

    def near(self, actual, expected, rtol=2e-9, atol=2e-10):
        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)

    def test_all_iterative_solvers_and_diagnostics(self):
        with self.api.from_dense(A) as a:
            for method in ('cg', 'bicg', 'cgs', 'qmr', 'tfqmr', 'bicgstab', 'gmres', 'minres'):
                with self.subTest(method=method):
                    result = getattr(self.solvers, method)(a, B, rtol=1e-11, maxiter=200)
                    self.assertEqual(result.info, 0)
                    self.near(result.x, np.linalg.solve(A, B))
                    self.assertGreater(result.diagnostics['iterations'], 0)
                    self.near(result.diagnostics['residual_norm'], np.linalg.norm(B-A@result.x))
                    reference, info = getattr(spla, method)(sparse.csr_array(A), B, rtol=1e-11)
                    self.assertEqual(info, 0)
                    self.near(result.x, reference)

    def test_usable_nonconvergence_empty_and_invalid_transport(self):
        raw = self.groups['sparse_iterative']
        with self.api.from_dense(A) as a:
            result = self.solvers.cg(a, B, maxiter=0)
            self.assertEqual(result.info, 1)
            self.near(result.x, np.zeros(5))
            self.assertEqual(result.diagnostics['iterations'], 0)
            result = raw.cg(a._handle, B, n_x1=4)
            self.assertEqual(result.status, 9)
            self.assertEqual(result.outputs['used_x1'], 5)
            self.assertEqual(raw.cg(a._handle, B, maxiter=-1, n_x1=5).status, -1)
            self.assertEqual(raw.cg(a._handle, B, x0=[1., 2.], n_x1=5).status, -1)
            for value in (np.nan, np.inf, -np.inf):
                bad = B.copy(); bad[0] = value
                self.assertLess(raw.cg(a._handle, bad, n_x1=5).status, 0)
            self.near(a.toarray(), A)
            with self.assertRaises(TypeError):
                self.solvers.cg(a, B.astype(complex))
        with self.api.from_dense(np.empty((0, 0))) as a:
            for method in ('cg', 'bicgstab', 'gmres', 'minres'):
                result = getattr(self.solvers, method)(a, [])
                self.assertEqual(result.info, 0)
                self.assertEqual(result.x.size, 0)

    def test_direct_overloads_and_owned_factor_lifetimes(self):
        matrix = np.array([[0., 2., 1.], [3., 4., 1.], [1., 0., 5.]])
        rhs = np.array([[1., 2.], [3., 4.], [5., 6.]])
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(matrix, format=fmt) as a:
                for b in (rhs[:, 0], rhs, np.empty((3, 0))):
                    expected = np.linalg.solve(matrix, b)
                    self.near(self.solvers.spsolve(a, b).x, expected)
                    with self.solvers.factorize(a) as factor:
                        self.assertTrue(factor.valid)
                        self.near(factor.solve(b).x, expected)
                        with self.assertRaises(TypeError):copy.copy(factor)
                        with self.assertRaises(TypeError):pickle.dumps(factor)
                factor = self.solvers.factorize(a)
            # The factor owns its storage independently of the source matrix.
            self.near(factor.solve(rhs).x, np.linalg.solve(matrix, rhs))
            factor.close(); self.assertFalse(factor.valid)
            with self.assertRaises((ValueError, RuntimeError)):factor.solve(rhs)
            for lower in (True, False):
                triangle = np.tril(matrix+np.eye(3)) if lower else np.triu(matrix+np.eye(3))
                with self.api.from_dense(triangle, format=fmt) as a:
                    for b in (rhs[:, 0], rhs):
                        self.near(self.solvers.spsolve(a, b, triangular=True, lower=lower).x,
                                  np.linalg.solve(triangle, b))

    def test_factor_rollback_and_all_ilu_solver_options(self):
        raw = self.groups['sparse_factors']
        with self.api.from_dense(A) as a:
            for method in ('ilu0', 'spilu'):
                with self.solvers.factorize(a, method=method) as factor:
                    self.near(factor.solve(B).x, np.linalg.solve(A, B))
                    self.near(factor.solve(np.column_stack((B, 2*B))).x,
                              np.linalg.solve(A, np.column_stack((B, 2*B))))
                    for solver in ('cgs', 'tfqmr', 'bicgstab', 'gmres'):
                        result = getattr(self.solvers, solver)(a, B, ilu=factor, rtol=1e-11)
                        self.assertEqual(result.info, 0)
                        self.near(result.x, np.linalg.solve(A, B))
                    before = factor.solve(B).x
                    with self.api.from_dense(np.zeros_like(A)) as bad:
                        result = raw.ilu0(bad._handle, factor=factor._handle)
                        self.assertLess(result.status, 0)
                    self.near(factor.solve(B).x, before)
            with self.api.from_dense(A, format='csc') as csc:
                with self.solvers.factorize(csc, method='spilu') as factor:
                    self.near(factor.solve(B).x, np.linalg.solve(A, B))

    def test_least_squares_and_native_stop_codes(self):
        matrix = np.array([[1., 2., 0.], [0., 1., 3.], [2., 0., 1.], [1., 1., 1.]])
        b = np.array([1., 3., 2., -1.])
        with self.api.from_dense(matrix) as a:
            for damp in (0., .3):
                for method in ('lsmr', 'lsqr'):
                    kwargs = dict(damp=damp, atol=1e-12, btol=1e-12)
                    result = getattr(self.solvers, method)(a, b, **kwargs)
                    reference = getattr(spla, method)(sparse.csr_array(matrix), b, **kwargs)
                    self.assertGreaterEqual(result.info, 0)
                    self.near(result.x, reference[0])
                    self.assertGreaterEqual(result.diagnostics['itn'], 0)
            result = self.solvers.lsqr(a, b, calc_var=True, atol=1e-12, btol=1e-12)
            reference = spla.lsqr(matrix, b, calc_var=True, atol=1e-12, btol=1e-12)
            self.near(result.diagnostics['var'], reference[9])
            self.assertGreater(self.solvers.lsqr(a, b, iter_lim=0).info, 0)
        for m, n in ((0, 0), (0, 3), (3, 0)):
            with self.api.from_dense(np.empty((m, n))) as a:
                for method in ('lsmr', 'lsqr'):
                    result = getattr(self.solvers, method)(a, np.zeros(m))
                    self.assertGreaterEqual(result.info, 0)
                    self.assertEqual(result.x.shape, (n,))

    def test_eigenpairs_and_singular_triplets(self):
        matrix = np.diag(np.arange(1., 7.))
        with self.api.from_dense(matrix) as a:
            for method in ('eigsh', 'eigsh_lanczos', 'eigs', 'eigs_arnoldi'):
                result = self.solvers.eigen(method, a, 2, which='LM', ncv=6, tol=1e-10)
                self.assertEqual(result.info, 0)
                self.near(np.sort(result.values.real), [5., 6.])
                self.near(matrix@result.vectors, result.vectors*result.values)
                self.assertEqual(result.diagnostics['residual_norms'].shape, (2,))
            with self.assertRaises(TypeError):
                self.solvers.eigen('eigsh', a, 2, v0=np.ones(6, dtype=complex))
        matrix = np.diag([1., 2., 4.]); matrix = np.vstack((matrix, np.zeros((1, 3))))
        with self.api.from_dense(matrix) as a:
            result = self.groups['sparse_spectral'].svds(a._handle, 2, ncv=3,
                n_u1=4, n_u2=2, n_s1=2, n_vt1=2, n_vt2=3, n_residual_norms1=2)
            out = _checked(result)
            self.assertEqual(out['native_info'], 0)
            self.near(out['s'], [2., 4.])
            self.near(matrix@out['vt'].T, out['u']*out['s'])
            result = self.solvers.svds(a, 2, ncv=3)
            self.near(result.s, out['s'])
            self.near(result.u@np.diag(result.s)@result.vt,
                      out['u']@np.diag(out['s'])@out['vt'])
            with self.assertRaises(TypeError):
                self.solvers.svds(a, 2, v0=np.ones(3, dtype=complex))

    def test_all_lobpcg_operator_variants(self):
        matrix = np.diag(np.arange(1., 7.))
        x0 = np.eye(6)[:, :2]
        with self.api.from_dense(matrix) as a, self.api.from_dense(2*np.eye(6)) as b, \
                self.api.from_dense(np.eye(6)) as m:
            for generalized in (False, True):
                for preconditioned in (False, True):
                    result = self.solvers.lobpcg(a, x0, largest=False,
                        b=b if generalized else None, m=m if preconditioned else None,
                        y=np.eye(6)[:, 2:3], tol=1e-10)
                    self.assertEqual(result.info, 0)
                    self.near(result.values, np.array([1., 2.])/(2 if generalized else 1))
                    metric = 2*np.eye(6) if generalized else np.eye(6)
                    self.near(matrix@result.vectors, (metric@result.vectors)*result.values)
                    self.near(result.vectors.T@metric@result.vectors, np.eye(2))

    def test_norms_matrix_functions_and_format_overloads(self):
        raw = self.groups['sparse_norms']
        matrix = np.array([[2., 1., 0.], [0., 3., 1.], [1., 0., 4.]])
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(matrix, format=fmt) as a:
                self.near(self.solvers.norm(a), np.linalg.norm(matrix))
                self.near(self.solvers.norm(a, ord='fro'), np.linalg.norm(matrix))
                self.near(self.solvers.norm(a, ord=1, axis=0), np.linalg.norm(matrix, ord=1, axis=0))
                for suffix, order in (('', None), ('_int', 1), ('_named', 'fro')):
                    kw = {} if order is None else dict(ord=order)
                    out = _checked(getattr(raw, 'norm_'+fmt+suffix)(a._handle, **kw))
                    self.near(out['values_out'], np.linalg.norm(matrix, ord=order))
                for axis in (0, 1):
                    for suffix, order in (('', 2.), ('_int', 1)):
                        out = _checked(getattr(raw, 'norm_axis_'+fmt+suffix)(a._handle,
                            axis+1, ord=order, n_values_out1=3))
                        self.near(out['values_out'], np.linalg.norm(matrix, ord=order, axis=axis))
                out = _checked(getattr(raw, 'spbandwidth_'+fmt)(a._handle))
                self.assertEqual((out['below'], out['above']), (2, 1))
                out = _checked(getattr(raw, 'is_sptriangular_'+fmt)(a._handle))
                self.assertFalse(out['lower']); self.assertFalse(out['upper'])
                for method in ('matrix_power', 'inv'):
                    dest = _owner(self.groups, fmt)
                    try:
                        options = dict(power=2) if method == 'matrix_power' else {}
                        _checked(getattr(self.groups['sparse_matrix_functions'], method+'_'+fmt)(
                            a._handle, destination=dest, **options))
                        value = self.api._value(fmt, dest)
                        self.near(value.toarray(), matrix@matrix if method == 'matrix_power'
                                  else np.linalg.inv(matrix))
                        if method == 'matrix_power':
                            result = getattr(self.groups['sparse_matrix_functions'], method+'_'+fmt)(
                                a._handle, power=-1, destination=dest)
                            self.assertLess(result.status, 0)
                            self.near(value.toarray(), matrix@matrix)
                            result = getattr(self.groups['sparse_matrix_functions'], method+'_'+fmt)(
                                a._handle, power=2, destination=a._handle)
                            self.assertEqual(result.status, 9)
                            self.near(a.toarray(), matrix)
                    finally:dest.close()
                with self.solvers.inv(a) as inverse, self.solvers.matrix_power(a, 2) as square:
                    self.near(inverse.toarray(), np.linalg.inv(matrix))
                    self.near(square.toarray(), matrix@matrix)

    def test_concurrent_independent_solver_workflows(self):
        def work(i):
            with self.api.from_dense(A) as a:
                rhs = B+i
                result = self.solvers.cg(a, rhs, rtol=1e-12)
                with self.solvers.factorize(a) as factor:
                    return result.x, factor.solve(rhs).x, np.linalg.solve(A, rhs)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for x, y, expected in pool.map(work, range(12)):
                self.near(x, expected); self.near(y, expected)

    def test_strict_c_cpp_clients(self):
        headers = ['scifort_generated_'+g+'.h' for g in GROUPS]
        declarations = '\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
        def call(name, **overrides):
            symbol = ('scifort_sparse_core_' if name == 'csr_from_dense' else 'scifort_sparse_')+name
            params = re.search(r'void '+symbol+r'\(([^;]+)\);', declarations)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            args = dict(handle='&a', destination='a', a='a', factor='factor',
                status='&status', info='&status', native_info='&native_info',
                n_dense1='2', n_dense2='2', dense='dense', n_b1='2', b='b',
                n_x1='2', x='x', n_x01='0', x0='unused', has_x0='0',
                has_rtol='0', rtol='0.0', has_atol='0', atol='0.0',
                has_maxiter='0', maxiter='0', has_jacobi='0', jacobi='0',
                iterations='&iterations', residual_norm='&residual', used_x1='&used',
                has_pivot_tol='0', pivot_tol='0.0', values_out='&valid')
            args.update(overrides)
            return symbol+'('+','.join(args[n] for n in names)+');'
        lines = ['\n'.join('#include "'+h+'"' for h in headers), '#include <math.h>',
            'int main(void){void *a=NULL,*factor=NULL;',
            'int status,native_info,iterations,used,valid;',
            'double dense[4]={4.0,1.0,1.0,3.0},b[2]={1.0,2.0},x[2],unused[1]={0.0},residual;',
            call('csr_create'), 'if(status||!a)return 1;',
            call('csr_from_dense'), 'if(status)return 2;',
            call('cg'),
            'if(status||native_info||used!=2||fabs(x[0]-1.0/11.0)>1e-12||fabs(x[1]-7.0/11.0)>1e-12)return 3;',
            call('cg', has_maxiter='1'),
            'if(status||native_info!=1||iterations||x[0]!=0.0||x[1]!=0.0)return 4;',
            call('cg', n_x1='1'), 'if(status!=9||used!=2)return 5;',
            call('cg', has_x0='2'), 'if(status!=9)return 6;',
            call('cg', a='NULL'), 'if(status!=9)return 14;',
            call('lu_create', handle='&factor'), 'if(status||!factor)return 7;',
            call('splu_csr'), 'if(status)return 8;',
            call('valid_splu'), 'if(status||!valid)return 9;',
            call('splu_solve_vector'), 'if(status||native_info||fabs(x[1]-7.0/11.0)>1e-12)return 10;',
            'dense[0]=0.0;dense[1]=0.0;dense[2]=0.0;dense[3]=0.0;',
            call('csr_from_dense'), call('splu_csr'), 'if(status!=-4)return 11;',
            call('splu_solve_vector'), 'if(status||fabs(x[0]-1.0/11.0)>1e-12)return 12;',
            call('lu_destroy', handle='&factor'), call('csr_destroy'),
            'if(status||a||factor)return 13;', 'return 0;}']
        source = self.folder/'solver-client.c'
        source.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            tool = (str(self.compiler).replace('gfortran.exe', compiler+'.exe') if os.name == 'nt'
                    else shutil.which(compiler))
            if tool:
                exe = self.folder/(compiler+'-solvers.exe')
                fixture.run([tool, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                             '-I', fixture.ROOT/'include', source, self.path, '-o', exe], cwd=self.folder)
                fixture.run([exe], cwd=self.folder, env=self.environment)

    def test_documented_example(self):
        guide = fixture.ROOT/'docs/sparse_solver_c_api.md'
        code = re.search(r'```python\n(.*?)```', guide.read_text(), re.S)[1]
        exec(compile(code, str(guide), 'exec'), {'api':SimpleNamespace(sparse=self.api)})
