# SPDX-License-Identifier: MIT
"""Rank/categorical adapters and earlier hypothesis regressions, with cached objects."""
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import shutil
import unittest
import warnings
import itertools

import numpy as np
from scipy import stats
import test_hypothesis_c_api as base
from build_library import PLAN, run_compiler
from scifort import _generated
from scifort.hypothesis import Hypothesis

class ExtendedTests(base.HypothesisTests):
    roots = ('src/c_api/generated/hypothesis_generated.f90',
             'src/c_api/generated/hypothesis_extended_generated.f90',
             'src/c_api/generated/hypothesis_groups_generated.f90',
             'src/c_api/generated/hypothesis_normality_generated.f90',
             'src/c_api/generated/hypothesis_edf_generated.f90')

    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC','gfortran'))
        if not cls.compiler: raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_HYPOTHESIS_CHECKED','1') != '0'
        cls.folder = base.ROOT/'build'/('rank-categorical-checked' if checked else 'rank-categorical-optimized')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = (['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3'])
        cls.flags += ['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
        needed = set()
        def visit(source):
            if source in needed:return
            needed.add(source)
            for dep in PLAN['dependencies'][source]:visit(dep)
        for source in cls.roots:
            visit(source)
        sources = [s for s in PLAN['sources'] if s in needed]
        version = base.run([cls.compiler,'--version'])
        key = cls.compiler+version+repr(cls.flags)
        cache = cls.folder/'objects.json'
        previous = json.loads(cache.read_text()) if cache.exists() else {}
        fingerprints = {}; objects = []; changed = False
        # This isolated fixture caches objects so adapter edits do not recompile
        # unchanged descriptive providers. No production build script is changed.
        for source in sources:
            digest = hashlib.sha256(key.encode()+ (base.ROOT/source).read_bytes())
            for dep in PLAN['dependencies'][source]:digest.update(fingerprints[dep].encode())
            fingerprint = digest.hexdigest();fingerprints[source] = fingerprint
            obj = cls.folder/(hashlib.sha256(source.encode()).hexdigest()[:16]+'.o')
            modules = [name for name,provider in PLAN['modules'].items() if provider==source]
            if (previous.get(source)!=fingerprint or not obj.exists() or
                    any(not (cls.folder/(name.lower()+'.mod')).exists() for name in modules)):
                base.run([cls.compiler,*cls.flags,'-fPIC','-I',cls.folder,'-J',cls.folder,
                          '-c',base.ROOT/source,'-o',obj],cwd=cls.folder)
                previous[source] = fingerprint
                cache.write_text(json.dumps(previous,indent=2)+'\n')
                changed = True
            objects.append(obj)
        cls.path = cls.folder/('hypothesis.dll' if os.name=='nt' else 'libhypothesis.so')
        linked = cls.folder/'linked.json'
        if changed or not cls.path.exists() or not linked.exists() or json.loads(linked.read_text()) != fingerprints:
            run_compiler(cls.compiler,['-shared',*objects,'-o',cls.path],cwd=cls.folder,staging=cls.folder)
            linked.write_text(json.dumps(fingerprints,indent=2)+'\n')
        cache.write_text(json.dumps(fingerprints,indent=2)+'\n')
        (cls.folder/'build.json').write_text(json.dumps(dict(compiler=cls.compiler,version=version,
            flags=cls.flags,sources=sources),indent=2)+'\n')
        cls.environment = dict(os.environ,PATH=str(cls.folder)+os.pathsep+str(Path(cls.compiler).parent)+os.pathsep+os.environ['PATH'])
        if os.name=='nt':
            cls.handles=[os.add_dll_directory(str(p)) for p in (cls.folder,Path(cls.compiler).parent)]
            cls.addClassCleanup(lambda:[h.close() for h in cls.handles])
        cls.library=C.CDLL(str(cls.path));cls.raw=_generated.Hypothesis_slices(cls.library)
        cls.api=Hypothesis(cls.raw)

    def test_rank_sum_and_signed_rank_references(self):
        rng = np.random.default_rng(811)
        for rank in range(1,16):
            shape = (8,) if rank==1 else (4,)+(1,)*(rank-2)+(2,)
            x = rng.normal(size=shape); y = rng.normal(size=shape)
            for axis in (None,0,-1,tuple(range(0,rank,2))):
                self.compare('ranksums',x,y,axis,keep=rank%2==0)
                # Native/SciPy exact laws agree for untied nonzero differences.
                actual = self.api.wilcoxon(x,y,axis=axis,method='exact')
                axes = tuple(range(rank)) if axis is None else ((axis % rank,) if isinstance(axis,int) else axis)
                retained = tuple(i for i in range(rank) if i not in axes)
                expected = np.empty(tuple(shape[i] for i in retained))
                for coord in np.ndindex(expected.shape):
                    index = [slice(None)]*rank
                    for i,j in zip(retained,coord):index[i] = j
                    ref = stats.wilcoxon(x[tuple(index)].ravel(),y[tuple(index)].ravel(),method='exact')
                    expected[coord] = ref.pvalue
                np.testing.assert_allclose(actual.outputs['pvalue'],expected,rtol=4e-13,atol=1e-15)
                self.assertTrue(np.all(np.isnan(actual.outputs['zstatistic'])))
        x = np.array([0.,1.,1.,-2.,3.,-3.,4.,-5.,6.,7.,-8.,9.,-10.,11.])
        for alternative in ('two-sided','less','greater'):
            for zero in ('wilcox','pratt','zsplit'):
                for correction in (False,True):
                    actual = self.api.wilcoxon(x,zero_method=zero,correction=correction,
                                               alternative=alternative,method='asymptotic')
                    ref = stats.wilcoxon(x,zero_method=zero,correction=correction,
                                        alternative=alternative,method='approx')
                    for k in ('statistic','pvalue','zstatistic'):
                        np.testing.assert_allclose(actual.outputs[k],getattr(ref,k),rtol=4e-13,atol=1e-14)
            self.compare('ranksums',np.arange(12.).reshape(4,3),np.sin(np.arange(12.)).reshape(4,3),0,
                         alternative=alternative)

    def test_wilcoxon_permutation_and_omission(self):
        x = np.array([0.,1.,1.,-2.,3.])
        for zero in ('wilcox','pratt','zsplit'):
            values = abs(x[x!=0]) if zero=='wilcox' else abs(x)
            ranks = stats.rankdata(values)
            observed = np.sum(ranks[(x[x!=0] if zero=='wilcox' else x)>0])
            zero_add = np.sum(ranks[x==0])/2 if zero=='zsplit' else 0
            observed += zero_add
            outcomes = []
            for signs in itertools.product((-1,1),repeat=len(x)):
                d = abs(x)*signs
                selected = d[d!=0] if zero=='wilcox' else d
                outcomes.append(np.sum(ranks[selected>0])+zero_add)
            for alternative in ('two-sided','less','greater'):
                less = np.mean(np.asarray(outcomes)<=observed+1e-14)
                greater = np.mean(np.asarray(outcomes)>=observed-1e-14)
                p = min(1.,2*min(less,greater)) if alternative=='two-sided' else less if alternative=='less' else greater
                for method in ('permutation','auto'):
                    r = self.api.wilcoxon(x,zero_method=zero,method=method,alternative=alternative)
                    self.assertEqual(r.outputs['pvalue'],p)
        a = np.arange(18.).reshape(6,3);b = np.sin(a)
        a[1,0] = np.nan; b[2,1] = np.nan
        for method in ('ranksums','wilcoxon'):
            r = getattr(self.api,method)(a,b,nan_policy='omit',**({'method':'exact'} if method=='wilcoxon' else {}))
            for j in range(3):
                if method=='wilcoxon':
                    mask = ~(np.isnan(a[:,j])|np.isnan(b[:,j]))
                    ref = stats.wilcoxon(a[mask,j],b[mask,j],method='exact')
                else: ref = stats.ranksums(a[~np.isnan(a[:,j]),j],b[~np.isnan(b[:,j]),j])
                np.testing.assert_allclose(r.outputs['pvalue'][j],ref.pvalue,rtol=3e-13)

    def test_frequency_methods_axes_broadcasts_aliases_and_ddof(self):
        rng = np.random.default_rng(149)
        for rank in range(1,16):
            shape = (12,) if rank==1 else (4,)+(1,)*(rank-2)+(3,)
            x = rng.uniform(1,10,size=shape)
            for method in ('chisquare','power_divergence'):
                for axis in (None,0,-1):
                    actual = getattr(self.api,method)(x,axis=axis)
                    ref = getattr(stats,method)(x,axis=axis)
                    for k in ('statistic','pvalue'):
                        np.testing.assert_allclose(actual.outputs[k],getattr(ref,k),rtol=4e-12,atol=4e-14)
        obs = np.array([[16.,32.],[18.,36.],[16.,32.],[14.,28.],[12.,24.],[12.,24.]])
        exp = np.array([16.,16.,16.,16.,16.,8.])[:,None]*np.array([1.,2.])
        for name in ('pearson','log-likelihood','freeman-tukey','mod-log-likelihood','neyman','cressie-read',.37):
            for ddof in (-1,0,1):
                actual = self.api.power_divergence(obs,exp,ddof=ddof,lambda_=name,keepdims=True)
                ref = stats.power_divergence(obs,exp,ddof=ddof,lambda_=name)
                for k in ('statistic','pvalue'):
                    np.testing.assert_allclose(actual.outputs[k],getattr(ref,k)[None,:],rtol=4e-12,atol=7e-14)
        # Expected-frequency broadcasting can expand the observations too.
        actual = self.api.chisquare(obs[:,0,None],exp[:,0,None])
        ref = stats.chisquare(obs[:,0,None],exp[:,0,None])
        np.testing.assert_allclose(actual.outputs['statistic'],ref.statistic)
        obs[1,0] = np.nan; exp[1,0] = np.nan
        # Equal remaining totals are needed for the native supplied-expectation path.
        exp[:,0] = obs[:,0]
        actual = self.api.chisquare(obs,exp,nan_policy='omit')
        self.assertEqual(actual.outputs['statistic'][0],0.)
        for method in ('chisquare','power_divergence'):
            r = getattr(self.api,method)(np.empty((0,3)))
            self.assertTrue(np.all(np.isnan(r.outputs['statistic'])))
            r = getattr(self.api,method)(np.empty((3,0)))
            self.assertEqual(r.outputs['pvalue'].shape,(0,))

    def test_table_batches_and_layouts(self):
        # Distinct tables and multidimensional batches expose packing-order mistakes.
        table = np.arange(1,25,dtype=np.int64).reshape(2,3,2,2)
        for method in ('fisher_exact','chi2_contingency'):
            for view in (table,np.asfortranarray(table),table[::-1,::-1,:,:],table.astype('>i8')):
                actual = getattr(self.api,method)(view)
                for index in np.ndindex(view.shape[:-2]):
                    ref = getattr(stats,method)(view[index])
                    np.testing.assert_allclose(actual.outputs['statistic'][index],ref.statistic,rtol=4e-12,atol=1e-14)
                    np.testing.assert_allclose(actual.outputs['pvalue'][index],ref.pvalue,rtol=4e-12,atol=1e-14)
                    if method=='chi2_contingency':
                        self.assertEqual(actual.outputs['dof'][index],ref.dof)
                        np.testing.assert_allclose(actual.outputs['expected_freq'][index],ref.expected_freq,rtol=2e-14)
            for rank in range(2,16):
                a = table[0,0].reshape((1,)*(rank-2)+(2,2))
                self.assertEqual(getattr(self.api,method)(a).outputs['statistic'].shape,(1,)*(rank-2))
        for correction in (False,True):
            for name in (None,'log-likelihood',.5):
                a = np.array([[12.,7.,3.],[4.,11.,6.]])
                actual = self.api.chi2_contingency(a,correction=correction,lambda_=name)
                ref = stats.chi2_contingency(a,correction=correction,lambda_=name)
                np.testing.assert_allclose(actual.outputs['statistic'],ref.statistic,rtol=3e-13)
        for alternative in ('two-sided','less','greater'):
            a = table[0,0]
            np.testing.assert_allclose(self.api.fisher_exact(a,alternative).outputs['pvalue'],
                                       stats.fisher_exact(a,alternative).pvalue,rtol=4e-12)
        for method in ('fisher_exact','chi2_contingency'):
            r = getattr(self.api,method)(np.empty((0,2,2),dtype=np.intc))
            self.assertEqual(r.outputs['statistic'].shape,(0,))

    def test_extended_outputs_atomicity_and_bad_calls(self):
        x = np.arange(18.).reshape(6,3); y = np.sin(x)
        for method,args,kwargs in (
            ('ranksums',(x,y),{}),('wilcoxon',(x,y),dict(method='exact')),
            ('chisquare',(x+1,),{}),('power_divergence',(x+1,),dict(lambda_='log-likelihood')),
            ('fisher_exact',(np.arange(1,25).reshape(2,3,2,2),),{}),
            ('chi2_contingency',(np.arange(1,25.).reshape(2,3,2,2),),{})):
            r = getattr(self.api,method)(*args,**kwargs)
            out = {k:np.full(v.shape,91,dtype=v.dtype,order='F') for k,v in r.outputs.items()}
            actual = getattr(self.api,method)(*args,out=out,**kwargs)
            for k,v in out.items():
                self.assertIs(actual.outputs[k],v);np.testing.assert_array_equal(v,r.outputs[k])
                v[...] = 91
            if method in ('ranksums','wilcoxon','chisquare','power_divergence'):
                a = args[0].copy();a[1,1] = np.nan
                with self.assertRaises(ValueError):
                    getattr(self.api,method)(a,*args[1:],nan_policy='raise',out=out,**kwargs)
                for v in out.values():np.testing.assert_array_equal(v,91)
            alias = dict(out);alias['pvalue'] = alias['statistic']
            with self.assertRaises(ValueError):getattr(self.api,method)(*args,out=alias,**kwargs)
        # Integer limits can be checked with no large data allocation.
        huge = np.empty((1024,0))
        with self.assertRaises(ValueError):self.api.wilcoxon(huge)
        with self.assertRaises(ValueError):self.api.ranksums(huge,huge)
        self.assertEqual(self.raw.wilcoxon(huge,huge,has_y=0,zero_code=0,correction=0,
            alternative_code=0,method_code=2,nan_policy=0).status,1)
        self.assertEqual(self.raw.ranksums(huge,huge,alternative_code=0,nan_policy=0).status,1)
        self.assertEqual(self.raw.ranksums(np.empty((1023,0)),np.empty((1023,0)),
            alternative_code=0,nan_policy=0).status,0)
        for method in ('chisquare','power_divergence'):
            with self.assertRaises(ValueError):getattr(self.api,method)([1.,2.],ddof=-2**31)
        for kw in (dict(zero_method='bad'),dict(method='bad'),dict(correction=1)):
            with self.assertRaises((ValueError,TypeError)):self.api.wilcoxon([1.,2.],**kw)
        for table in (np.ones((3,2),dtype=int),np.ones((2,2),dtype=float),np.full((2,2),2**31,dtype=np.int64)):
            with self.assertRaises((ValueError,TypeError)):self.api.fisher_exact(table)
        with self.assertRaises(ValueError):self.api.fisher_exact(np.full((2,2),2**29,dtype=np.int64))
        for table in (np.ones(3),np.ones((0,2)),np.ones((2,0))):
            with self.assertRaises(ValueError):self.api.chi2_contingency(table)
        for value in ('bad',np.nan,np.inf):
            with self.assertRaises(ValueError):self.api.power_divergence([1.,2.],lambda_=value)

    def test_original_extended_native_regression(self):
        source = (base.ROOT/'test/test_hypothesis_extended.f90').read_text()
        source = source.replace('use scifort_stats, only : bartlett, bartlett_result, chi2_contingency, &',
            'use scifort_kinds, only : dp\n    use scifort_hypothesis_extended, only : bartlett, bartlett_result, chi2_contingency, &')
        source = source.replace('chi2_contingency_result, chisquare, dp, fisher_exact,',
                                'chi2_contingency_result, chisquare, fisher_exact,')
        path = self.folder/'native-extended.f90';path.write_text(source)
        exe = path.with_suffix('.exe')
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,path,self.path,'-o',exe],cwd=self.folder)
        self.assertIn('extended hypothesis tests passed',base.run([exe],env=self.environment))

    def test_raw_extended_error_canaries_and_inactive_inputs(self):
        a = np.asfortranarray(np.arange(12.).reshape(6,2)+1)
        b = np.full_like(a,np.nan)
        out = {k:np.full(2,91.) for k in ('statistic','pvalue','zstatistic')}
        opts = dict(has_y=0,zero_code=0,correction=0,alternative_code=0,method_code=1,nan_policy=2)
        self.assertEqual(self.raw.wilcoxon(a,b,out=out,**opts).status,0)
        for key in ('has_y','zero_code','correction','alternative_code','method_code','nan_policy'):
            for v in out.values():v[...] = 91
            bad = dict(opts);bad[key] = 9
            self.assertEqual(self.raw.wilcoxon(a,b,out=out,**bad).status,1)
            for v in out.values():np.testing.assert_array_equal(v,91)
        simple = {k:np.full(2,91.) for k in ('statistic','pvalue')}
        for method in ('chisquare','power_divergence'):
            opts = dict(has_exp=0,ddof=0,nan_policy=2)
            if method=='power_divergence':opts['lambda_'] = 1.
            self.assertEqual(getattr(self.raw,method)(a,b,**opts).status,0)
            for key in ('has_exp','nan_policy'):
                bad = dict(opts);bad[key] = 9
                self.assertEqual(getattr(self.raw,method)(a,b,out=simple,**bad).status,1)
                for v in simple.values():np.testing.assert_array_equal(v,91)
            # First column computes an empty result; the second would overflow
            # the native degree-of-freedom subtraction. Publish neither.
            c = a.copy();c[:,0] = np.nan
            bad = dict(opts,ddof=np.iinfo(np.intc).min,nan_policy=1)
            self.assertEqual(getattr(self.raw,method)(c,b,out=simple,**bad).status,1)
            for v in simple.values():np.testing.assert_array_equal(v,91)
        table = np.ones((2,2,2),order='F')
        mixed = dict(statistic=np.full(2,91.),pvalue=np.full(2,92.),
                     dof=np.full(2,93,dtype=np.intc),expected_freq=np.full((2,2,2),94.,order='F'))
        for bad in (dict(correction=8,lambda_=1.),dict(correction=1,lambda_=np.nan)):
            self.assertEqual(self.raw.chi2_contingency(table,out=mixed,**bad).status,1)
            for key,value in mixed.items():np.testing.assert_array_equal(value,
                {'statistic':91,'pvalue':92,'dof':93,'expected_freq':94}[key])
        self.assertEqual(self.raw.fisher_exact(np.ones((3,2,2),dtype=np.intc),
            alternative_code=0,out=simple).status,1)
        for v in simple.values():np.testing.assert_array_equal(v,91)

    def test_extended_numeric_compatibility_edges(self):
        zero = self.api.fisher_exact(np.zeros((2,2),dtype=np.intc))
        self.assertEqual(zero.status,0)
        self.assertTrue(np.isnan(zero.outputs['statistic']))
        self.assertEqual(zero.outputs['pvalue'],1.)
        negative = self.api.fisher_exact(np.array([[-1,2],[3,4]],dtype=np.intc))
        self.assertEqual(negative.status,0)
        self.assertTrue(all(np.isnan(v) for v in negative.outputs.values()))
        for table in (np.zeros((2,2)),np.array([[-1.,2.],[3.,4.]])):
            r = self.api.chi2_contingency(table)
            self.assertEqual(r.status,0)
            self.assertTrue(np.isnan(r.outputs['statistic']))
            self.assertTrue(np.all(np.isnan(r.outputs['expected_freq'])))
        single_row = self.api.chi2_contingency([[1.,2.,3.]])
        self.assertEqual(single_row.outputs['statistic'],0.)
        self.assertEqual(single_row.outputs['pvalue'],1.)
        self.assertEqual(single_row.outputs['dof'],0)
        for obs,exp in (([-1.,2.],None),([1.,2.],[2.,2.]),([0.,2.],[0.,2.])):
            r = self.api.chisquare(obs,exp)
            self.assertEqual(r.status,0)
            self.assertTrue(all(np.isnan(v) for v in r.outputs.values()))
        r = self.api.chisquare([1.,1.],[0.,2.])
        self.assertEqual(r.outputs['statistic'],np.inf)
        self.assertEqual(r.outputs['pvalue'],0.)
        r = self.api.wilcoxon(np.ones(23),method='permutation')
        self.assertEqual(r.status,0)
        self.assertTrue(np.isfinite(r.outputs['statistic']))
        self.assertTrue(np.isnan(r.outputs['pvalue']))
        for method,args,kw in (('wilcoxon',(np.zeros(5),),dict(method='asymptotic')),
                               ('wilcoxon',(np.empty(0),),{}),
                               ('ranksums',(np.empty(0),np.ones(3)),{})):
            r = getattr(self.api,method)(*args,**kw)
            self.assertEqual(r.status,0)
            self.assertTrue(np.isnan(r.outputs['pvalue']))

    def test_extended_native_and_c_clients(self):
        exe = self.folder/'extended-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/test_hypothesis_extended_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if os.name=='nt' else ''))
            exe = self.folder/(name.replace('+','p')+'-extended.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                base.ROOT/'bindings/python/tests/fixtures/hypothesis_extended_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))
