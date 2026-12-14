# SPDX-License-Identifier: MIT
"""Compiled complex sparse forwarding with independent NumPy/SciPy references."""
import copy
import os
import pickle
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
from scipy.sparse.linalg import lsmr, lsqr
from scifort import _generated
from scifort.sparse import Sparse, SPARSE_GROUPS
from scifort.sparse_complex_solvers import COMPLEX_SOLVER_GROUPS
import test_quadrature_c_api as fixture

GROUPS = SPARSE_GROUPS+('sparse_iterative',)+COMPLEX_SOLVER_GROUPS
A = np.array([[5., 1.+.3j, 0.], [1.-.3j, 6., .4j], [0., -.4j, 7.]])
B = np.array([1.+2j, 3.-1j, .5j])


class ComplexSparseSolverTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('COMPLEX_BUILD_LABEL', 'complex-sparse-solvers')
    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated, g.capitalize())(cls.library) for g in GROUPS}
        cls.api = Sparse(cls.groups)
        cls.solvers = cls.api.linalg
    def near(self, actual, expected):
        np.testing.assert_allclose(actual, expected, rtol=2e-9, atol=2e-10)
    def test_all_iterative_overloads_and_preconditioners(self):
        with self.api.from_dense(A) as csr, self.solvers.factorize(csr, method='ilu0') as ilu:
            self.assertTrue(ilu.valid)
            self.near(ilu.solve(B).x, np.linalg.solve(A, B))
            self.near(ilu.solve(B, adjoint=True).x, np.linalg.solve(A.conj().T, B))
            for fmt in ('csr', 'csc'):
                with self.api.from_dense(A, format=fmt) as a:
                    for method in ('cg', 'bicg', 'bicgstab', 'gmres', 'qmr'):
                        for factor in ((None,) if method == 'cg' else (None, ilu)):
                            with self.subTest(fmt=fmt, method=method, ilu=factor is not None):
                                result = getattr(self.solvers, method)(a, B, ilu=factor, rtol=1e-11, maxiter=100)
                                self.assertEqual(result.info, 0)
                                self.near(result.x, np.linalg.solve(A, B))
                                self.near(result.diagnostics['residual_norm'], np.linalg.norm(B-A@result.x))
    def test_direct_triangular_transposes_and_lifetimes(self):
        rhs = np.column_stack((B, 2*B))
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(A, format=fmt) as a:
                factor = self.solvers.factorize(a)
                self.assertTrue(factor.valid)
                for b in (B, rhs, np.empty((3, 0), complex)):
                    self.near(self.solvers.spsolve(a, b).x, np.linalg.solve(A, b))
                    for trans, matrix in (('N', A), ('T', A.T), ('H', A.conj().T)):
                        self.near(factor.solve(b, trans=trans).x, np.linalg.solve(matrix, b))
            self.near(factor.solve(B).x, np.linalg.solve(A, B))
            with self.assertRaises(TypeError):copy.copy(factor)
            with self.assertRaises(TypeError):pickle.dumps(factor)
            factor.close(); self.assertFalse(factor.valid)
            with self.assertRaises((ValueError, RuntimeError)):factor.solve(B)
            for lower in (True, False):
                t = np.tril(A) if lower else np.triu(A)
                with self.api.from_dense(t, format=fmt) as a:
                    for trans, matrix in (('N', t), ('T', t.T), ('H', t.conj().T), ('C', t.conj().T)):
                        for b in (B, rhs):
                            self.near(self.solvers.spsolve(a, b, triangular=True, lower=lower, trans=trans).x,
                                      np.linalg.solve(matrix, b))
    def test_rectangular_least_squares_and_variances(self):
        matrix = np.vstack((A, np.array([1.j, 2., -1.j])))
        b = np.append(B, 2.-.5j)
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(matrix, format=fmt) as a:
                for method, reference in (('lsmr', lsmr), ('lsqr', lsqr)):
                    for damp in (0., .2):
                        options = dict(atol=1e-12, btol=1e-12, damp=damp)
                        result = getattr(self.solvers, method)(a, b, **options)
                        self.assertGreaterEqual(result.info, 0)
                        self.near(result.x, reference(matrix, b, **options)[0])
                result = self.solvers.lsqr(a, b, calc_var=True, atol=1e-12, btol=1e-12)
                self.near(result.diagnostics['var'], np.diag(np.linalg.inv(matrix.conj().T@matrix)).real)
    def test_failures_empty_extents_and_factor_rollback(self):
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(A, format=fmt) as a:
                raw = self.groups['sparse_complex_iterative']
                self.assertEqual(getattr(raw, 'cg_'+fmt)(a._handle, B, n_x1=2).status, 9)
                self.assertLess(getattr(raw, 'cg_'+fmt)(a._handle, B, n_x1=3, x0=[1.j]).status, 0)
                result = self.solvers.cg(a, B, maxiter=0)
                self.assertGreater(result.info, 0);self.near(result.x, np.zeros(3))
                with self.solvers.factorize(a) as factor, self.api.from_dense(np.zeros((3, 3), complex), format=fmt) as bad:
                    result = getattr(self.groups['sparse_complex_direct'], 'splu_'+fmt)(bad._handle, factor=factor._handle)
                    self.assertLess(result.status, 0)
                    self.near(factor.solve(B).x, np.linalg.solve(A, B))
            for m, n in ((0, 0), (0, 3), (3, 0)):
                with self.api.from_dense(np.empty((m, n), complex), format=fmt) as a:
                    for method in ('lsmr', 'lsqr'):
                        result = getattr(self.solvers, method)(a, np.zeros(m, complex))
                        self.assertEqual(result.x.shape, (n,))
                        self.assertGreaterEqual(result.info, 0)
    def test_concurrent_independent_factors(self):
        def run(i):
            with self.api.from_dense(A+i*np.eye(3)) as a, self.solvers.factorize(a) as factor:
                return factor.solve(B).x
        with ThreadPoolExecutor(max_workers=4) as pool:
            for i, x in enumerate(pool.map(run, range(16))):
                self.near(x, np.linalg.solve(A+i*np.eye(3), B))
    def test_nonfinite_values_and_invalid_presence_flags(self):
        raw = self.groups['sparse_complex_iterative']
        with self.api.from_dense(A) as a:
            for value in (complex(np.nan, 0.), complex(0., np.nan),
                          complex(np.inf, 0.), complex(0., -np.inf)):
                b = B.copy(); b[0] = value
                self.assertLess(raw.cg_csr(a._handle, b, n_x1=3).status, 0)
            # The low-level C client checks invalid flags; Python rejects them
            # before a foreign call rather than interpreting arbitrary integers.
            with self.assertRaises((TypeError, ValueError)):
                self.solvers.cg(a, B, jacobi=2)
            with self.assertRaises(ValueError):
                self.solvers.cg(a, B, recycle=object())
            self.near(a.toarray(), A)
    def test_documented_example(self):
        guide = fixture.ROOT/'docs/sparse_complex_solver_c_api.md'
        code = re.search(r'```python\n(.*?)```', guide.read_text(), re.S)[1]
        exec(compile(code, str(guide), 'exec'), {'api':SimpleNamespace(sparse=self.api)})
    def test_strict_c_cpp_clients(self):
        headers = ['scifort_generated_'+g+'.h' for g in GROUPS]
        declarations = '\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
        def call(symbol, **overrides):
            params = re.search(r'void '+symbol+r'\(([^;]+)\);', declarations)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            args = dict(handle='&a', destination='a', a='a', factor='factor',
                status='&status', info='&status', native_info='&native_info',
                n_dense1='2', n_dense2='2', dense='dense', n_b1='2', b='b',
                n_x1='2', x='x', n_x01='0', x0='unused', has_x0='0',
                has_rtol='0', rtol='0.0', has_atol='0', atol='0.0',
                has_maxiter='0', maxiter='0', has_jacobi='0', jacobi='0',
                iterations='&iterations', residual_norm='&residual', used_x1='&used',
                has_pivot_tol='0', pivot_tol='0.0', has_trans='0', trans='0')
            args.update(overrides)
            return symbol+'('+','.join(args[n] for n in names)+');'
        owner = 'scifort_sparse_'
        direct = 'scifort_sparse_complex_direct_'
        cg = 'scifort_sparse_complex_iterative_cg_csr'
        residual = ('if(fabs(4*x[0]-x[3]-b[0])>1e-11||fabs(4*x[1]+x[2]-b[1])>1e-11'
                    '||fabs(x[1]+3*x[2]-b[2])>1e-11||fabs(-x[0]+3*x[3]-b[3])>1e-11)return 20;')
        lines = ['\n'.join('#include "'+h+'"' for h in headers), '#include <math.h>',
            'int main(void){void *a=NULL,*factor=NULL;',
            'int status,native_info,iterations,used;',
            'double dense[8]={4,0,0,-1,0,1,3,0},b[4]={1,2,3,-1},x[4],unused[2]={0,0},residual;',
            call(owner+'csr_complex_create'), 'if(status||!a)return 1;',
            call('scifort_sparse_complex_csr_complex_from_dense'), 'if(status)return 2;',
            call(cg), 'if(status||native_info||used!=2)return 3;', residual,
            call(cg, n_x1='1'), 'if(status!=9||used!=2)return 4;',
            call(cg, a='NULL'), 'if(status!=9)return 5;',
            call(cg, has_jacobi='1', jacobi='2'), 'if(status!=9)return 12;',
            call(owner+'lu_complex_create', handle='&factor'), 'if(status||!factor)return 6;',
            call(direct+'splu_csr'), 'if(status||native_info)return 7;',
            call(direct+'splu_solve_vector', has_trans='1', trans='2'),
            'if(status||native_info)return 8;', residual,
            'dense[0]=0;dense[3]=0;dense[5]=0;dense[6]=0;',
            call('scifort_sparse_complex_csr_complex_from_dense'),
            call(direct+'splu_csr'), 'if(status!=-4)return 9;',
            call(direct+'splu_solve_vector'), 'if(status)return 10;', residual,
            call(owner+'lu_complex_destroy', handle='&factor'), call(owner+'csr_complex_destroy'),
            'if(status||a||factor)return 11;', 'return 0;}']
        source = self.folder/'complex-solver-client.c'
        source.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            tool = (str(self.compiler).replace('gfortran.exe', compiler+'.exe') if os.name == 'nt'
                    else shutil.which(compiler))
            if tool:
                exe = self.folder/(compiler+'-complex-solvers.exe')
                fixture.run([tool, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                             '-I', fixture.ROOT/'include', source, self.path, '-o', exe], cwd=self.folder)
                fixture.run([exe], cwd=self.folder, env=self.environment)
