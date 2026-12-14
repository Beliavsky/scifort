# SPDX-License-Identifier: MIT
"""Native recycling bases persist across generated C/Python calls transactionally."""
import copy
import os
import pickle
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
from scipy.sparse import csr_array
from scipy.sparse import linalg as spla
import test_sparse_solver_c_api as fixture
import test_quadrature_c_api as build_fixture

A = np.diag(np.arange(4., 10.))+np.diag(np.ones(5), 1)+np.diag(np.ones(5), -1)
B = np.arange(1., 7.)


class SparseRecyclingTests(unittest.TestCase):
    roots = fixture.SparseSolverTests.roots
    build_label = os.environ.get('RECYCLE_BUILD_LABEL', 'sparse-recycling-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.SparseSolverTests.setUpClass.__func__(cls)

    def near(self, actual, expected):
        np.testing.assert_allclose(actual, expected, rtol=3e-9, atol=3e-10)

    def test_allocation_copy_and_clear_contracts(self):
        with self.solvers.recycle_state() as state:
            self.assertTrue(state.valid)
            self.assertFalse(state.allocated)
            self.assertEqual(state.vectors.shape, (0, 0))
            with state.copy() as other:self.assertFalse(other.allocated)
            state.update(np.empty((6, 0)))
            self.assertTrue(state.allocated)
            self.assertEqual(state.vectors.shape, (6, 0))
            with state.copy() as other:
                self.assertTrue(other.allocated)
                self.assertEqual(other.vectors.shape, (6, 0))
            source = np.arange(12.).reshape(6, 2)
            state.update(source);source[:] = -1
            expected = np.arange(12.).reshape(6, 2)
            self.near(state.vectors, expected)
            values = state.vectors;values[:] = 99
            self.near(state.vectors, expected)
            with state.copy() as other:
                state.clear()
                self.assertFalse(state.allocated)
                self.near(other.vectors, expected)
                with self.assertRaises(ValueError):other.update([[np.nan]])
                self.near(other.vectors, expected)
            with self.assertRaises(TypeError):copy.copy(state)
            with self.assertRaises(TypeError):pickle.dumps(state)
        self.assertFalse(state.valid)

    def test_both_methods_and_all_ilu_state_variants(self):
        with self.api.from_dense(A) as a, self.solvers.factorize(a, method='ilu0') as ilu:
            for method in ('lgmres', 'gcrotmk'):
                for use_ilu in (False, True):
                    for use_state in (False, True):
                        with self.solvers.recycle_state() as state:
                            options = dict(ilu=ilu if use_ilu else None,
                                recycle=state if use_state else None, rtol=1e-11, maxiter=200)
                            for rhs in (B, B+.25):
                                result = getattr(self.solvers, method)(a, rhs, **options)
                                self.assertEqual(result.info, 0)
                                self.near(result.x, np.linalg.solve(A, rhs))
                            if use_state and state.allocated:
                                self.assertEqual(state.vectors.shape[0], 6)
                                self.assertTrue(np.all(np.isfinite(state.vectors)))
                reference, info = getattr(spla, method)(csr_array(A), B, rtol=1e-11)
                self.assertEqual(info, 0)
                result = getattr(self.solvers, method)(a, B, rtol=1e-11)
                self.near(result.x, reference)

    def test_native_and_capacity_failures_preserve_basis(self):
        raw = self.groups['sparse_recycled']
        with self.api.from_dense(A) as a:
            for method, argument in (('lgmres', 'outer_v'), ('gcrotmk', 'recycle_u')):
                with self.solvers.recycle_state() as state:
                    result = getattr(self.solvers, method)(a, B, recycle=state, rtol=1e-12)
                    self.assertEqual(result.info, 0)
                    before = state.vectors
                    allocated = state.allocated
                    r = getattr(raw, method+'_recycle')(a._handle, B+.5,
                        **{argument:state._handle}, n_x1=5)
                    self.assertEqual(r.status, 9)
                    self.assertEqual(r.outputs['used_x1'], 6)
                    self.assertEqual(state.allocated, allocated)
                    self.near(state.vectors, before)
                    with self.assertRaises(ValueError):
                        getattr(self.solvers, method)(a, B, recycle=state, maxiter=-1)
                    self.near(state.vectors, before)
                    state.update(np.ones((5, 1)))
                    with self.assertRaises(ValueError):
                        getattr(self.solvers, method)(a, B, recycle=state)
                    self.near(state.vectors, np.ones((5, 1)))
                with self.solvers.recycle_state() as state:
                    result = getattr(self.solvers, method)(a, B, recycle=state, maxiter=0)
                    self.assertGreater(result.info, 0)
                    self.assertEqual(result.x.shape, (6,))
                    self.assertTrue(state.valid)
        with self.api.from_dense(np.empty((0, 0))) as a:
            for method in ('lgmres', 'gcrotmk'):
                with self.solvers.recycle_state() as state:
                    result = getattr(self.solvers, method)(a, [], recycle=state)
                    self.assertEqual(result.info, 0)
                    self.assertEqual(result.x.size, 0)
                    self.assertTrue(state.valid)
                    if state.allocated:self.assertEqual(state.vectors.shape[0], 0)

    def test_concurrent_independent_recycling_streams(self):
        def work(i):
            with self.api.from_dense(A) as a, self.solvers.recycle_state() as state:
                method = 'lgmres' if i%2 else 'gcrotmk'
                for rhs in (B+i, B+i+.5):
                    result = getattr(self.solvers, method)(a, rhs, recycle=state, rtol=1e-11)
                    self.assertEqual(result.info, 0)
                    self.near(result.x, np.linalg.solve(A, rhs))
                return state.valid
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assertTrue(all(pool.map(work, range(12))))

    def test_documented_example(self):
        guide = build_fixture.ROOT/'docs/sparse_recycling_c_api.md'
        code = re.search(r'```python\n(.*?)```', guide.read_text(), re.S)[1]
        exec(compile(code, str(guide), 'exec'), {'api':SimpleNamespace(sparse=self.api)})

    def test_strict_c_cpp_lifecycle_and_rollback(self):
        headers = ['scifort_generated_'+g+'.h' for g in
                   ('sparse_ownership','sparse_core','sparse_recycle_state','sparse_recycled')]
        declarations = '\n'.join((build_fixture.ROOT/'include'/h).read_text() for h in headers)
        def call(name, **changes):
            symbol = ('scifort_sparse_core_' if name == 'csr_from_dense' else 'scifort_sparse_')+name
            names = re.findall(r'\barg_(\w+)\b', re.search(r'void '+symbol+r'\(([^;]+)\);', declarations)[1])
            args = dict(handle='&a', a='a', state='state', destination='state',
                n_dense1='2', n_dense2='2', dense='dense', n_b1='2', b='b', n_x1='2', x='x',
                n_x01='0', x0='dummy', info='&status', status='&status', native_info='&native_info',
                used_x1='&used', iterations='&iterations', residual_norm='&residual',
                outer_v='state', recycle_u='state', values_out='&flag',
                has_rtol='0', rtol='0.0', has_atol='0', atol='0.0', has_maxiter='0', maxiter='0',
                has_inner_m='0', inner_m='0', has_outer_k='0', outer_k='0',
                has_m='0', m='0', has_k='0', k='0', has_x0='0', has_jacobi='0', jacobi='0',
                n_vectors1='2', n_vectors2='1', vectors='vectors',
                n_values1='2', n_values2='1', values='current', used_values1='&rows', used_values2='&cols')
            args.update(changes)
            return symbol+'('+','.join(args[n] for n in names)+');'
        lines = ['\n'.join('#include "'+h+'"' for h in headers), '#include <math.h>',
            'int main(void){void *a=NULL,*state=NULL;int status,native_info,used,iterations,flag,rows,cols;',
            'double dense[4]={4,1,1,3},b[2]={1,2},x[2],dummy[1]={0},residual;',
            'double vectors[2]={1,2},current[2],before[2];',
            call('csr_create'),call('csr_from_dense', destination='a'), 'if(status)return 1;',
            call('recycle_create', handle='&state'), 'if(status)return 2;',
            call('recycle_allocated'), 'if(status||flag)return 3;',
            call('lgmres_recycle'), 'if(status||native_info||fabs(x[1]-7.0/11.0)>1e-10)return 4;',
            call('recycle_allocated'), 'if(status||!flag)return 5;',
            call('recycle_vectors', values='before'), 'if(status||rows!=2||cols!=1)return 6;',
            'b[0]=2.0;',call('lgmres_recycle', n_x1='1'), 'if(status!=9||used!=2)return 7;',
            call('recycle_vectors'), 'if(status||current[0]!=before[0]||current[1]!=before[1])return 8;',
            call('recycle_clear'),call('recycle_allocated'), 'if(status||flag)return 9;',
            call('gcrotmk_recycle'), 'if(status||native_info)return 10;',
            call('recycle_from_vectors'), 'if(status)return 11;',
            'vectors[0]=NAN;',call('recycle_from_vectors'), 'if(status!=1)return 12;',
            call('recycle_vectors'), 'if(status||current[0]!=1.0||current[1]!=2.0)return 13;',
            call('recycle_destroy', handle='&state'),call('csr_destroy'),
            'if(status||state||a)return 14;', 'return 0;}']
        source = self.folder/'recycling-client.c';source.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            tool = (str(self.compiler).replace('gfortran.exe', compiler+'.exe') if os.name=='nt'
                    else shutil.which(compiler))
            if tool:
                exe = self.folder/(compiler+'-recycling.exe')
                build_fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',build_fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                build_fixture.run([exe],cwd=self.folder,env=self.environment)
