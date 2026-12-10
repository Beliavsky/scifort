# SPDX-License-Identifier: MIT
"""Focused hypothesis native/C/Python tests; separate checked and optimized builds."""
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import shutil
import unittest
import warnings

import numpy as np
from scipy import stats
from test_descriptive_c_api import ROOT, run
from build_library import PLAN, run_compiler
from scifort import _generated
from scifort.hypothesis import Hypothesis

METHODS = ('ttest_1samp','ttest_ind','ttest_rel','pearsonr','spearmanr','mannwhitneyu')

class HypothesisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC', 'gfortran'))
        if not cls.compiler:
            raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_HYPOTHESIS_CHECKED', '1') != '0'
        cls.folder = ROOT/'build'/('hypothesis-checked' if checked else 'hypothesis-optimized')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv'] if checked else ['-O3']
        cls.flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
        needed = set()

        def visit(source):
            if source in needed:
                return
            needed.add(source)
            for dependency in PLAN['dependencies'][source]:
                visit(dependency)

        # The generated raw group binds every reviewed hypothesis symbol.
        for name in ('hypothesis', 'hypothesis_extended', 'hypothesis_groups',
                     'hypothesis_normality', 'hypothesis_edf'):
            visit(f'src/c_api/generated/{name}_generated.f90')
        sources = [ROOT/p for p in PLAN['sources'] if p in needed]
        cls.path = cls.folder/('hypothesis.dll' if os.name == 'nt' else 'libhypothesis.so')
        metadata = dict(compiler=cls.compiler, version=run([cls.compiler, '--version']), flags=cls.flags,
                        sources={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in sources})
        cache = cls.folder/'build.json'
        cached = json.loads(cache.read_text()) if cache.exists() else None
        if not cls.path.exists() or cached != metadata:
            run_compiler(cls.compiler, [*cls.flags, '-shared', '-fPIC', '-J', cls.folder,
                                       *sources, '-o', cls.path], cwd=cls.folder, staging=cls.folder)
            cache.write_text(json.dumps(metadata, indent=2)+'\n')
        cls.environment = dict(os.environ, PATH=str(cls.folder)+os.pathsep+
                              str(Path(cls.compiler).parent)+os.pathsep+os.environ.get('PATH', ''))
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in (cls.folder, Path(cls.compiler).parent)]
            cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.library = C.CDLL(str(cls.path))
        cls.raw = _generated.Hypothesis_slices(cls.library)
        cls.api = Hypothesis(cls.raw)

    def reference(self, method, a, b, axis, alternative='two-sided', policy='propagate', **options):
        axes = tuple(range(a.ndim)) if axis is None else tuple(i % a.ndim for i in
                    (axis if isinstance(axis, tuple) else (axis,)))
        retained = tuple(i for i in range(a.ndim) if i not in axes)
        shape = tuple(a.shape[i] for i in retained)
        fields = ('statistic','pvalue','df') if method.startswith('ttest') else ('statistic','pvalue')
        expected = {k: np.empty(shape) for k in fields}
        for coord in np.ndindex(shape):
            index = [slice(None)]*a.ndim
            for i, j in zip(retained, coord): index[i] = j
            x = np.asarray(a[tuple(index)]).ravel()
            y = None if b is None else np.asarray(b[tuple(index)]).ravel()
            if policy == 'omit':
                if method in ('ttest_rel','pearsonr','spearmanr'):
                    mask = ~(np.isnan(x) | np.isnan(y)); x, y = x[mask], y[mask]
                else:
                    x = x[~np.isnan(x)]
                    if y is not None: y = y[~np.isnan(y)]
            with warnings.catch_warnings(), np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                if method in ('spearmanr','pearsonr') and len(x) < (3 if method=='spearmanr' else 2):
                    values = dict.fromkeys(fields, np.nan)
                else:
                    args = [x, 0.] if method == 'ttest_1samp' else [x,y]
                    kw = dict(alternative=alternative, **options)
                    if method == 'mannwhitneyu': kw['method'] = 'asymptotic'
                    result = getattr(stats,method)(*args,**kw)
                    values = {k: getattr(result,k) for k in fields}
            for k in fields: expected[k][coord] = values[k]
        return expected

    def compare(self, method, x, y, axis, keep=False, policy='propagate', alternative='two-sided', **options):
        args = [x,0.] if method == 'ttest_1samp' else [x,y]
        with warnings.catch_warnings(), np.errstate(all='ignore'):
            warnings.simplefilter('ignore')
            result = getattr(self.api,method)(*args,axis=axis,keepdims=keep,nan_policy=policy,
                                              alternative=alternative,**options)
            expected = self.reference(method,x,y,axis,alternative,policy,**options)
        self.assertEqual(result.status,0)
        axes = tuple(range(x.ndim)) if axis is None else tuple(i % x.ndim for i in
                    (axis if isinstance(axis,tuple) else (axis,)))
        target = tuple(1 if i in axes else n for i,n in enumerate(x.shape)) if keep else None
        for k, value in expected.items():
            if keep: value = value.reshape(target)
            np.testing.assert_allclose(result.outputs[k],value,rtol=3e-11,atol=7e-14,
                                       err_msg=str((method,k,x.shape,axis,policy,alternative)))

    def test_all_sample_methods_ranks_axes_and_alternatives(self):
        rng = np.random.default_rng(531)
        for rank in range(1,16):
            shape = (12,) if rank == 1 else (6,)+(1,)*(rank-2)+(2,)
            x = rng.normal(size=shape); y = rng.normal(size=shape)+.3*x
            for method in METHODS:
                for axis in (None,0,-1,tuple(range(0,rank,2))):
                    self.compare(method,x,y,axis,keep=rank % 2 == 0)
        x = rng.normal(size=(12,3)); y = rng.normal(size=(12,3))
        for method in METHODS:
            for alternative in ('less','greater'):
                self.compare(method,x,y,0,alternative=alternative)
        self.compare('ttest_ind',x,y,0,equal_var=False)
        self.compare('mannwhitneyu',np.round(x),np.round(y),0,use_continuity=False)

    def test_nan_omission_and_layouts(self):
        x = np.arange(24.,dtype=float).reshape(8,3); y = np.sin(x)+x*.1
        x[1,0] = np.nan; y[4,1] = np.nan
        for method in METHODS:
            for axis in (None,0,1):
                for policy in ('propagate','omit'): self.compare(method,x,y,axis,policy=policy)
            for a,b in ((np.asfortranarray(x),np.asfortranarray(y)),(x[::-1,::-1],y[::-1,::-1]),
                        (x.astype('>f8'),y.astype('>f8'))):
                self.compare(method,a,b,0,policy='omit')

    def test_broadcast_independent_lengths_and_population_means(self):
        x = np.arange(24.).reshape(8,3); y = np.array([[3.],[1.],[8.],[6.],[2.]])
        for method in ('ttest_ind','mannwhitneyu'):
            actual = getattr(self.api,method)(x,y)
            expected = getattr(stats,method)(x,y,axis=0,**({'method':'asymptotic'} if method=='mannwhitneyu' else {}))
            np.testing.assert_allclose(actual.outputs['statistic'],expected.statistic,rtol=2e-14)
            np.testing.assert_allclose(actual.outputs['pvalue'],expected.pvalue,rtol=3e-11)
        for method in ('ttest_rel','pearsonr','spearmanr'):
            y = np.arange(8.)
            actual = getattr(self.api,method)(x.T,y,axis=-1)
            for i in range(3):
                expected = getattr(stats,method)(x[:,i],y)
                np.testing.assert_allclose(actual.outputs['statistic'][i],expected.statistic,rtol=2e-14)
        for pop in (2.,np.array([2.,3.,4.]),np.array([[2.,3.,4.]])):
            result = self.api.ttest_1samp(x,pop)
            np.testing.assert_allclose(result.outputs['statistic'],stats.ttest_1samp(x,pop).statistic,rtol=2e-14)
        for method in ('ttest_rel','pearsonr','spearmanr'):
            with self.assertRaises(ValueError): getattr(self.api,method)(x,np.ones((7,3)))

    def test_summary_broadcasting_negative_std_and_alternatives(self):
        for equal in (True,False):
            mean1 = np.array([[1.],[3.]])
            std1 = np.array([2.,-3.,4.]); n1 = np.array([5,8,12],dtype=np.int64)
            for alternative in ('two-sided','less','greater'):
                result = self.api.ttest_ind_from_stats(mean1,std1,n1,2.,3.,9,
                                                       equal_var=equal,alternative=alternative)
                expected = stats.ttest_ind_from_stats(mean1,std1,n1,2.,3.,9,equal_var=equal)
                np.testing.assert_allclose(result.outputs['statistic'],expected.statistic,rtol=2e-14)
                v1, v2 = std1**2/n1, 1.
                df = n1+9-2 if equal else (v1+v2)**2/(v1**2/(n1-1)+v2**2/8)
                p = (2*stats.t.sf(abs(expected.statistic),df) if alternative=='two-sided' else
                     stats.t.cdf(expected.statistic,df) if alternative=='less' else
                     stats.t.sf(expected.statistic,df))
                np.testing.assert_allclose(result.outputs['pvalue'],p,rtol=3e-11,atol=1e-14)
                np.testing.assert_allclose(result.outputs['df'],np.broadcast_to(df,(2,3)),rtol=2e-15)
        self.assertEqual(self.api.ttest_ind_from_stats(1.,2.,5,2.,3.,9).outputs['statistic'].shape,())
        self.assertEqual(self.api.ttest_ind_from_stats(np.empty((0,2)),1.,5,2.,3.,9).outputs['df'].shape,(0,2))
        self.assertTrue(all(np.isnan(v) for v in self.api.ttest_ind_from_stats(1.,2.,0,2.,3.,9).outputs.values()))

    def test_output_buffers_and_rejection_atomicity(self):
        x = np.arange(18.).reshape(6,3); y = np.cos(x)
        for method in METHODS:
            args = [x,0.] if method == 'ttest_1samp' else [x,y]
            result = getattr(self.api,method)(*args)
            out = {k: np.full(v.shape,91.,order='F') for k,v in result.outputs.items()}
            answer = getattr(self.api,method)(*args,out=out)
            for k,v in out.items():
                self.assertIs(answer.outputs[k],v)
                np.testing.assert_array_equal(v,result.outputs[k]); v[...] = 91
            x[1,1] = np.nan
            with self.assertRaises(ValueError):getattr(self.api,method)(*args,nan_policy='raise',out=out)
            for v in out.values():np.testing.assert_array_equal(v,91.)
            x[1,1] = 4.
            alias = dict(out); alias['statistic'] = x[0,:]
            with self.assertRaises(ValueError):getattr(self.api,method)(*args,out=alias)
            alias = dict(out); alias['pvalue'] = alias['statistic']
            with self.assertRaises(ValueError):getattr(self.api,method)(*args,out=alias)
        inputs = (np.arange(3.),2.,5,2.,3.,9)
        result = self.api.ttest_ind_from_stats(*inputs)
        out = {k: np.empty_like(v) for k,v in result.outputs.items()}
        result = self.api.ttest_ind_from_stats(*inputs,out=out)
        for k,v in out.items():self.assertIs(result.outputs[k],v)

    def test_option_dtype_and_integer_guards(self):
        for method in METHODS:
            args = [np.arange(6.),0.] if method == 'ttest_1samp' else [np.arange(6.),np.ones(6)]
            for kw in (dict(alternative='invalid'),dict(nan_policy='invalid'),dict(axis=(0,0)),
                       dict(axis=True),dict(keepdims=1)):
                with self.assertRaises((ValueError,TypeError)):getattr(self.api,method)(*args,**kw)
        for value in ('exact','auto',None):
            with self.assertRaises(ValueError):self.api.mannwhitneyu([1.],[2.],method=value)
        with self.assertRaises(TypeError):self.api.ttest_ind([1.],[2.],equal_var=1)
        with self.assertRaises(TypeError):self.api.mannwhitneyu([1.],[2.],use_continuity=1)
        for count in (1.5,True,2**40,-2**40):
            with self.assertRaises((TypeError,ValueError)):
                self.api.ttest_ind_from_stats(1.,2.,count,2.,3.,5)
        with self.assertRaises(ValueError):self.api.ttest_ind_from_stats(1.,2.,2**31-1,2.,3.,5)
        for x in (np.ones(()),np.ones((1,)*16),np.array([1j])):
            with self.assertRaises((TypeError,ValueError)):self.api.ttest_1samp(x,0.)
        # Zero column arrays exercise integer limits without allocating huge storage.
        huge = np.empty((np.iinfo(np.intc).max//2+1,0))
        with self.assertRaises(ValueError):self.api.spearmanr(huge,huge)
        with self.assertRaises(ValueError):self.api.mannwhitneyu(huge,np.empty((1,0)))
        for method in ('spearmanr','mannwhitneyu'):
            options = dict(alternative_code=0,nan_policy=0)
            if method == 'mannwhitneyu': options['use_continuity'] = 1
            self.assertEqual(getattr(self.raw,method)(huge,huge,**options).status,1)

    def test_raw_invalid_options_preserve_every_output(self):
        x = np.arange(18.).reshape(6,3,order='F'); y = np.cos(x)
        for method in METHODS:
            options = dict(alternative_code=0,nan_policy=0)
            if method == 'ttest_1samp':options['popmean'] = np.zeros(3)
            else:options['y'] = y
            if method == 'ttest_ind':options['equal_var'] = 1
            if method == 'mannwhitneyu':options['use_continuity'] = 1
            result = getattr(self.raw,method)(x,**options)
            out = {k:np.full(v.shape,91.) for k,v in result.outputs.items()}
            for key in ('alternative_code','nan_policy'):
                bad = dict(options); bad[key] = 8
                self.assertEqual(getattr(self.raw,method)(x,out=out,**bad).status,1)
                for v in out.values():np.testing.assert_array_equal(v,91.)
            bad = dict(options);bad['nan_policy'] = 2
            z = x.copy();z[1,1] = np.nan
            self.assertEqual(getattr(self.raw,method)(z,out=out,**bad).status,2)
            for v in out.values():np.testing.assert_array_equal(v,91.)
        inputs = dict(mean1=np.ones(2),std1=np.ones(2),nobs1=np.full(2,5,dtype=np.intc),
                      mean2=np.ones(2),std2=np.ones(2),nobs2=np.full(2,6,dtype=np.intc),
                      equal_var=1,alternative_code=0)
        out = {k:np.full(2,91.) for k in ('statistic','pvalue','df')}
        for key in ('equal_var','alternative_code'):
            bad = dict(inputs);bad[key] = 7
            self.assertEqual(self.raw.ttest_ind_from_stats(**bad,out=out).status,1)
        inputs['nobs1'][:] = np.iinfo(np.intc).max
        self.assertEqual(self.raw.ttest_ind_from_stats(**inputs,out=out).status,1)
        for v in out.values():np.testing.assert_array_equal(v,91.)

    def test_native_edges_and_empty_slices(self):
        for method in METHODS:
            args = [np.empty((4,0)),0.] if method == 'ttest_1samp' else [np.empty((4,0))]*2
            result = getattr(self.api,method)(*args)
            self.assertEqual(result.status,0)
            for v in result.outputs.values():self.assertEqual(v.shape,(0,))
        result = self.api.ttest_ind(np.ones(3),np.full(5,2.),equal_var=False)
        self.assertEqual(result.outputs['df'],2.)
        self.assertEqual(result.outputs['statistic'],-np.inf)
        self.assertEqual(result.outputs['pvalue'],0.)
        u = self.api.mannwhitneyu(np.ones(3),np.ones(5))
        self.assertEqual(u.outputs['statistic'],7.5);self.assertTrue(np.isnan(u.outputs['pvalue']))
        for method in ('pearsonr','spearmanr'):
            result = getattr(self.api,method)(np.ones(5),np.arange(5.))
            self.assertTrue(all(np.isnan(v) for v in result.outputs.values()))
        for method in METHODS:
            args = [np.empty(0),0.] if method == 'ttest_1samp' else [np.empty(0)]*2
            result = getattr(self.api,method)(*args)
            self.assertEqual(result.status,0)
            self.assertTrue(all(np.isnan(v) for v in result.outputs.values()))
        x = np.array([1.,2.,np.inf,4.,np.nan]);y = np.array([1.,3.,4.,5.,6.])
        for method in ('spearmanr','mannwhitneyu'):self.compare(method,x,y,0,policy='omit')
        for method in ('ttest_1samp','ttest_ind','ttest_rel','pearsonr'):
            args = [x,0.] if method == 'ttest_1samp' else [x,y]
            result = getattr(self.api,method)(*args,nan_policy='omit')
            self.assertTrue(np.isnan(result.outputs['statistic']))
            self.assertTrue(np.isnan(result.outputs['pvalue']))
        result = self.api.ttest_1samp(np.ones(4),0.)
        self.assertEqual(result.outputs['statistic'],np.inf)
        self.assertEqual(result.outputs['pvalue'],0.)
        self.assertEqual(result.outputs['df'],3.)
        result = self.api.ttest_rel(np.arange(4.),np.arange(4.),axis=())
        for v in result.outputs.values():np.testing.assert_array_equal(v,np.full(4,np.nan))
        result = self.api.mannwhitneyu([1.,2.],[2.,1.],axis=())
        np.testing.assert_array_equal(result.outputs['statistic'],[0.,1.])
        np.testing.assert_array_equal(result.outputs['pvalue'],[1.,1.])

    def test_original_native_hypothesis_regression(self):
        source = (ROOT/'test/test_hypothesis.f90').read_text()
        source = source.replace('use scifort_stats, only : correlation_test_result, dp, mannwhitneyu, &',
                    'use scifort_kinds, only : dp\n    use scifort_hypothesis, only : correlation_test_result, mannwhitneyu, &')
        path = self.folder/'native-hypothesis.f90';path.write_text(source)
        exe = path.with_suffix('.exe')
        run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,path,self.path,'-o',exe],cwd=self.folder)
        self.assertIn('hypothesis tests passed',run([exe],env=self.environment))

    def test_native_c_and_cpp_clients(self):
        exe = self.folder/'native-c-api.exe'
        run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
             ROOT/'test/test_hypothesis_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if os.name=='nt' else ''))
            exe = self.folder/(name.replace('+','p')+'-hypothesis.exe')
            run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/hypothesis_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',run([exe],env=self.environment))

