# SPDX-License-Identifier: MIT
"""Generated complex spectra and analytic actions, including matrix-free callbacks."""
import copy
import os
import pickle
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
from scipy.linalg import expm
from scifort import _generated
from scifort.sparse import Sparse, SPARSE_GROUPS, _owner, _checked
from scifort.sparse_complex_actions import ACTION_GROUPS
import test_quadrature_c_api as fixture

GROUPS = SPARSE_GROUPS+('sparse_iterative',)+ACTION_GROUPS
D = np.diag([1.+.1j, 2.+.2j, 4.-.3j, 7.+.5j])+np.diag([.2, .1j, .2], 1)
H = np.array([[4., 1.j, 0., 0.], [-1.j, 5., .3, 0.], [0., .3, 6., .2j], [0., 0., -.2j, 8.]])
B = np.array([1.+.5j, 2.-1.j, -.2j, 3.+1.j])


class ComplexSparseActionTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('ACTION_BUILD_LABEL', 'complex-sparse-actions')
    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated, g.capitalize())(cls.library) for g in GROUPS}
        cls.api = Sparse(cls.groups); cls.solvers = cls.api.linalg
    def near(self, actual, expected, rtol=2e-8, atol=2e-10):
        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)
    def eigenpairs(self, matrix, result, expected):
        self.assertEqual(result.info, 0)
        self.near(np.sort_complex(result.values), np.sort_complex(expected))
        self.near(matrix@result.vectors, result.vectors*result.values)
        self.near(np.linalg.norm(result.vectors, axis=0), 1.)
    def test_spectral_overloads_and_copied_results(self):
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(H, format=fmt) as a:
                result = self.solvers.eigsh(a, 2, which='LA', ncv=4, tol=1e-10)
                self.eigenpairs(H, result, np.linalg.eigvalsh(H)[-2:])
                before = result.values.copy();result.values[:] = -99
                self.near(self.solvers.eigsh(a, 2, which='LA', ncv=4).values, before)
            with self.api.from_dense(D, format=fmt) as a:
                self.eigenpairs(D, self.solvers.eigs(a, 2, ncv=4, tol=1e-10), np.diag(D)[-2:])
            matrix = np.vstack((H, np.array([[1.j, 0., 1., -.2j]])))
            with self.api.from_dense(matrix, format=fmt) as a:
                result = self.solvers.svds(a, 2, ncv=4, tol=1e-10)
                self.assertEqual(result.info, 0)
                self.near(result.s, np.sort(np.linalg.svd(matrix, compute_uv=False))[-2:])
                self.near(matrix@result.vt.conj().T, result.u*result.s)
    def test_cached_shifts_validity_and_failure_preservation(self):
        raw = self.groups['sparse_complex_shift']
        empty = _owner(self.groups, 'shift_complex')
        try:self.assertFalse(_checked(raw.valid(empty))['values_out'])
        finally:empty.close()
        sigma = 2.3+.25j
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(D, format=fmt) as a:
                cache = self.solvers.shift_cache(a, sigma)
            with cache, self.api.from_dense(D, format=fmt) as a:
                self.assertTrue(cache.valid)
                self.eigenpairs(D, self.solvers.eigs(a, 2, cache=cache, ncv=4, tol=1e-10), np.diag(D)[:2])
                with self.assertRaises(ValueError):cache.prepare(a, D[0, 0])
                self.assertTrue(cache.valid);self.assertEqual(cache.sigma, sigma)
                self.eigenpairs(D, self.solvers.eigs(a, 2, cache=cache, ncv=4), np.diag(D)[:2])
                with self.api.from_dense(D+np.eye(4), format=fmt) as stale:
                    with self.assertRaises(ValueError):self.solvers.eigs(stale, 2, cache=cache)
                with self.assertRaises(TypeError):copy.copy(cache)
                with self.assertRaises(TypeError):pickle.dumps(cache)
            self.assertFalse(cache.valid)
    def test_matrix_free_eigen_and_inverse_callbacks(self):
        calls=[]
        def apply(x):
            self.assertFalse(x.flags.writeable);calls.append(x)
            return D@x
        result = self.solvers.eigs_operator(4, 2, apply, ncv=4, tol=1e-10)
        self.eigenpairs(D, result, np.diag(D)[-2:]);self.assertTrue(calls)
        sigma = 2.3+.25j
        result = self.solvers.eigs_operator(4, 2, apply, sigma=sigma,
            inverse_matvec=lambda x:np.linalg.solve(D-sigma*np.eye(4), x), ncv=4, tol=1e-10)
        self.eigenpairs(D, result, np.diag(D)[:2])
        with self.assertRaises(ValueError):self.solvers.eigs_operator(4, 2, apply, sigma=sigma)
    def test_exponential_all_scalar_interval_and_operator_overloads(self):
        for fmt in ('csr', 'csc', 'operator'):
            with self.api.from_dense(D, format='csr' if fmt=='operator' else fmt) as a:
                for b in (B, np.column_stack((B, 2*B)), np.empty((4, 0), complex)):
                    method = (lambda **kw:self.solvers.expm_multiply_operator(4, b, lambda x:D@x,
                        np.linalg.norm(D, np.inf), **kw)) if fmt=='operator' else (
                        lambda **kw:self.solvers.expm_multiply(a, b, **kw))
                    result = method(t=.2, tol=1e-12)
                    self.assertEqual(result.info, 0);self.near(result.y, expm(.2*D)@b)
                    for endpoint in (True, False):
                        times = np.linspace(-.1, .2, 4, endpoint=endpoint)
                        result = method(start=-.1, stop=.2, num=4, endpoint=endpoint, tol=1e-12)
                        self.assertEqual(result.info, 0)
                        self.near(result.y, np.stack([expm(t*D)@b for t in times]))
    def test_matrix_function_all_overloads_and_empty_inputs(self):
        f = lambda matrix:np.eye(matrix.shape[0])+.3*matrix+matrix@matrix
        expected = np.eye(4)+.3*D+D@D
        for fmt in ('csr', 'csc', 'operator'):
            with self.api.from_dense(D, format='csr' if fmt=='operator' else fmt) as a:
                for b in (B, np.column_stack((B, 2*B)), np.empty((4, 0), complex)):
                    result = (self.solvers.funm_multiply_operator(4, b, lambda x:D@x, f)
                              if fmt=='operator' else self.solvers.funm_multiply(a, b, f))
                    self.assertEqual(result.info, 0);self.near(result.y, expected@b)
        for fmt in ('csr', 'csc'):
            with self.api.from_dense(np.empty((0, 0), complex), format=fmt) as a:
                self.assertEqual(self.solvers.expm_multiply(a, []).y.shape, (0,))
                self.assertEqual(self.solvers.funm_multiply(a, [], f).y.shape, (0,))
    def test_callback_errors_reentry_and_closed_source_snapshot(self):
        error = KeyboardInterrupt('complex action callback')
        def fail(x):raise error
        for run in (lambda:self.solvers.eigs_operator(4, 1, fail),
                    lambda:self.solvers.expm_multiply_operator(4, B, fail, 10.),
                    lambda:self.solvers.funm_multiply_operator(4, B, lambda x:D@x, fail)):
            with self.assertRaises(KeyboardInterrupt) as caught:run()
            self.assertIs(caught.exception, error)
        with self.api.from_dense(D) as a:
            def f(matrix):
                a.close()
                result = self.solvers.eigs_operator(4, 1, lambda x:D@x, ncv=4)
                self.assertEqual(result.info, 0)
                return np.eye(matrix.shape[0])+matrix
            result = self.solvers.funm_multiply(a, B, f)
            self.assertEqual(result.info, 0);self.near(result.y, (np.eye(4)+D)@B)
    def test_concurrent_independent_shift_and_callback_streams(self):
        def run(i):
            matrix = D+.01*i*np.eye(4);sigma=2.3+.25j+.01*i
            with self.api.from_dense(matrix) as a, self.solvers.shift_cache(a, sigma) as cache:
                result = self.solvers.eigs(a, 2, cache=cache, ncv=4)
                self.eigenpairs(matrix, result, np.diag(matrix)[:2])
                result = self.solvers.expm_multiply_operator(4, B, lambda x:matrix@x,
                    np.linalg.norm(matrix, np.inf), t=.05)
                self.near(result.y, expm(.05*matrix)@B)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run, range(16)))
    def test_documented_example(self):
        guide=fixture.ROOT/'docs/sparse_complex_actions_c_api.md'
        code=re.search(r'```python\n(.*?)```',guide.read_text(),re.S)[1]
        exec(compile(code,str(guide),'exec'),{'api':SimpleNamespace(sparse=self.api)})
    def test_invalid_values_capacities_and_approximate_results(self):
        with self.api.from_dense(H) as a:
            raw=self.groups['sparse_complex_hermitian']
            extents=dict(n_eigenvalues1=2,n_eigenvectors1=4,n_eigenvectors2=2,n_residual_norms1=2)
            short=dict(extents,n_eigenvalues1=1)
            result=raw.eigsh_csr(a._handle,2,**short)
            self.assertEqual(result.status,9)
            self.assertEqual(result.outputs['used_eigenvalues1'],2)
            self.assertLess(raw.eigsh_csr(a._handle,2,tol=np.inf,**extents).status,0)
            self.assertLess(raw.eigsh_csr(a._handle,2,v0=np.full(4,np.nan+0j),**extents).status,0)
        with self.api.from_dense(D) as a:
            result=self.solvers.eigs(a,2,ncv=3,maxiter=1,tol=0.)
            self.assertEqual(result.info,1)
            self.assertEqual(result.values.shape,(2,))
            self.assertTrue(np.all(np.isfinite(result.values)))
            with self.solvers.shift_cache(a,2.3+.25j) as cache:
                for sigma in (complex(np.nan,0),complex(0,np.inf)):
                    with self.assertRaises(ValueError):cache.prepare(a,sigma)
                    self.assertTrue(cache.valid);self.assertEqual(cache.sigma,2.3+.25j)
        with self.assertRaises(ValueError):
            self.solvers.eigs_operator(4,1,lambda x:np.ones(1))
        with self.assertRaises(ValueError):
            self.solvers.funm_multiply_operator(4,B,lambda x:D@x,lambda matrix:np.ones((1,1)))
    def test_strict_c_cpp_callbacks_capacities_and_cache_lifecycle(self):
        headers=['scifort_generated_'+g+'.h' for g in GROUPS]
        declarations='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
        def call(symbol,**overrides):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',declarations)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            args=dict(n_b1='2',n_y1='2',n='2',b='b',y='y',matvec='mapping',matvec_context='&ctx',
                norm_bound='3.0',info='&status',native_info='&native_info',has_t='1',t='.25',
                has_tracea='0',tracea='unused',has_tol='0',tol='0.0',scaling_steps='&steps',
                products='&products',used_y1='&used',n_eigenvalues1='1',n_eigenvectors1='3',
                n_eigenvectors2='1',n_v01='0',n_residual_norms1='1',k='1',eigenvalues='values',
                eigenvectors='vectors',has_which='0',which='0',has_ncv='0',ncv='0',has_maxiter='0',
                maxiter='0',has_v0='0',v0='unused',iterations='&steps',matvecs='&products',
                residual_norms='residual',has_norm_estimate='0',norm_estimate='0.0',
                used_eigenvalues1='&u1',used_eigenvectors1='&u2',used_eigenvectors2='&u3',
                used_residual_norms1='&ur',handle='&a',status='&status',destination='a',a='a',
                n_dense1='3',n_dense2='3',dense='dense',cache='cache',sigma='sigma',values_out='&valid')
            args.update(overrides)
            return symbol+'('+','.join(args[n] for n in names)+');'
        exponential='scifort_sparse_complex_expm_operator_vector'
        lines=['\n'.join('#include "'+h+'"' for h in headers),'#include <math.h>',
            'struct context{int fail,calls;};',
            'static int mapping(int n,const double*x,int m,double*y,void*data){',
            'struct context*c=(struct context*)data;c->calls++;if(n!=m)return 3;',
            'for(int i=0;i<n;i++){y[2*i]=(i+1)*x[2*i];y[2*i+1]=(i+1)*x[2*i+1];}',
            'return c->fail?2:0;}',
            'int main(void){void*a=NULL,*cache=NULL;struct context ctx={0,0};',
            'double b[4]={1,.5,2,-.5},y[4],unused[2]={0,0},values[2],vectors[6],residual[1];',
            'double dense[18]={1,0,0,0,0,0,0,0,2,0,0,0,0,0,0,0,3,0},sigma[2]={1.5,0};',
            'int status,native_info,steps,products,used,u1,u2,u3,ur,valid;',
            call(exponential), 'if(status||native_info||used!=2||ctx.calls<1)return 1;',
            'if(fabs(y[0]-exp(.25))>1e-10||fabs(y[3]+.5*exp(.5))>1e-10)return 2;',
            'ctx.fail=1;for(int i=0;i<4;i++)y[i]=-71;native_info=-72;',call(exponential),
            'if(status!=8||native_info!=-72)return 3;',
            'for(int i=0;i<4;i++)if(y[i]!=-71)return 4;',
            'ctx.fail=0;',call(exponential,n_y1='1'),'if(status!=9||used!=2||y[0]!=-71)return 5;',
            call('scifort_sparse_complex_eigen_operator_eigs',n='3'),
            'if(status||native_info||fabs(values[0]-3)>1e-8||fabs(values[1])>1e-8)return 6;',
            call('scifort_sparse_csr_complex_create'),'if(status||!a)return 7;',
            call('scifort_sparse_complex_csr_complex_from_dense'),'if(status)return 8;',
            call('scifort_sparse_shift_complex_create',handle='&cache'),'if(status||!cache)return 9;',
            call('scifort_sparse_complex_shift_valid'),'if(status||valid)return 10;',
            call('scifort_sparse_complex_shift_prepare_csr'),'if(status||native_info)return 11;',
            call('scifort_sparse_complex_shift_valid'),'if(status||!valid)return 12;',
            'sigma[0]=1;',call('scifort_sparse_complex_shift_prepare_csr'),
            'if(status!=-3)return 13;',call('scifort_sparse_complex_shift_valid'),
            'if(status||!valid)return 14;',call('scifort_sparse_csr_complex_destroy'),
            call('scifort_sparse_complex_shift_valid'),'if(status||!valid)return 15;',
            call('scifort_sparse_shift_complex_destroy',handle='&cache'),
            'if(status||a||cache)return 16;', 'return 0;}']
        source=self.folder/'complex-action-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=(str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler))
            if tool:
                exe=self.folder/(compiler+'-complex-actions.exe')
                fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                             '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)
