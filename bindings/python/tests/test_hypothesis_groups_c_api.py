# SPDX-License-Identifier: MIT
"""Packed multi-sample adapters plus all earlier hypothesis regressions."""
import os
from pathlib import Path
import unittest
import warnings

import numpy as np
from scipy import stats
from test_hypothesis_extended_c_api import ExtendedTests as _ExtendedTests
import test_hypothesis_c_api as base


class GroupTests(_ExtendedTests):
    roots = (*_ExtendedTests.roots, 'src/c_api/generated/hypothesis_groups_generated.f90')
    methods = ('f_oneway', 'bartlett', 'levene', 'fligner', 'kruskal', 'friedmanchisquare')

    def test_group_references_and_axes(self):
        rng = np.random.default_rng(1802)
        for rank in range(1,16):
            shape = (8,) if rank == 1 else (8,)+(1,)*(rank-2)+(5,)
            samples = [rng.normal(size=shape)+i for i in range(3)]
            for axis in (0, None, -1, tuple(range(0,rank,2)), ()):
                axes = tuple(range(rank)) if axis is None else ((axis % rank,) if isinstance(axis,int) else axis)
                retained = tuple(i for i in range(rank) if i not in axes)
                result_shape = tuple(shape[i] for i in retained)
                for method in self.methods:
                    actual = getattr(self.api,method)(*samples,axis=axis,keepdims=True)
                    self.assertEqual(actual.status,0)
                    target = tuple(1 if i in axes else shape[i] for i in range(rank))
                    self.assertEqual(actual.outputs['pvalue'].shape,target)
                    expected = {key:np.empty(result_shape) for key in ('statistic','pvalue')}
                    for coord in np.ndindex(result_shape):
                        index = [slice(None)]*rank
                        for i,j in zip(retained,coord):index[i] = j
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore')
                            r = getattr(stats,method)(*[a[tuple(index)].ravel() for a in samples])
                        for key in expected:expected[key][coord] = getattr(r,key)
                    for key in expected:
                        np.testing.assert_allclose(actual.outputs[key].reshape(result_shape),
                            expected[key],rtol=3e-11,atol=2e-13,equal_nan=True,
                            err_msg=f'{method} rank={rank} axis={axis} field={key}')

    def test_ragged_broadcast_and_centers(self):
        rng = np.random.default_rng(81)
        samples = [rng.normal(size=(n,2,1))+i for i,n in enumerate((7,9,11))]
        samples[1] = rng.normal(size=(9,1,3))
        for method in self.methods[:-1]:
            for center in (('median','mean') if method in ('levene','fligner') else (None,)):
                kw = {} if center is None else dict(center=center)
                actual = getattr(self.api,method)(*samples,**kw)
                for j,k in np.ndindex(2,3):
                    values = [np.broadcast_to(a,(len(a),2,3))[:,j,k] for a in samples]
                    r = getattr(stats,method)(*values,**kw)
                    for key in ('statistic','pvalue'):
                        np.testing.assert_allclose(actual.outputs[key][j,k],getattr(r,key),rtol=2e-12)
        with self.assertRaises(ValueError):self.api.friedmanchisquare(*samples)

    def test_welch_and_trimmed_center_specification(self):
        samples = [np.array(a,dtype=float) for a in ([1,2,3,4,18],[2,3,5,9,15,21],[3,8,10,11,16,18,33])]
        n = np.array([len(a) for a in samples]);m = np.array([a.mean() for a in samples])
        w = n/np.array([a.var(ddof=1) for a in samples]);k = len(samples)
        term = np.sum((1-w/w.sum())**2/(n-1))
        f = np.sum(w*(m-np.sum(w*m)/w.sum())**2)/(k-1)/(1+2*(k-2)*term/(k*k-1))
        r = self.api.f_oneway(*samples,equal_var=False)
        np.testing.assert_allclose(r.outputs['statistic'],f,rtol=2e-13)
        np.testing.assert_allclose(r.outputs['pvalue'],stats.f.sf(f,k-1,(k*k-1)/(3*term)),rtol=2e-13)
        # Native trimming changes the center only; compute this contract independently.
        deviations = [abs(a-stats.trim_mean(a,.2)) for a in samples]
        r = self.api.levene(*samples,center='trimmed',proportiontocut=.2)
        ref = stats.f_oneway(*deviations)
        np.testing.assert_allclose(r.outputs['statistic'],ref.statistic,rtol=3e-13)
        np.testing.assert_allclose(r.outputs['pvalue'],ref.pvalue,rtol=3e-13)
        z = stats.norm.ppf(.5+stats.rankdata(np.concatenate(deviations))/(2*(sum(n)+1)))
        means = [a.mean() for a in np.split(z,np.cumsum(n)[:-1])]
        h = np.sum(n*(means-z.mean())**2)/z.var(ddof=1)
        r = self.api.fligner(*samples,center='trimmed',proportiontocut=.2)
        np.testing.assert_allclose(r.outputs['statistic'],h,rtol=3e-13)
        np.testing.assert_allclose(r.outputs['pvalue'],stats.chi2.sf(h,k-1),rtol=3e-13)

    def test_group_omission_and_output_ownership(self):
        rng = np.random.default_rng(32)
        samples = [rng.normal(size=(9,2))+i for i in range(3)]
        for i,a in enumerate(samples):a[i,i%2] = np.nan
        for method in self.methods:
            out = {key:np.full((1,2),91.,order='F') for key in ('statistic','pvalue')}
            r = getattr(self.api,method)(*samples,nan_policy='omit',keepdims=True,out=out)
            for key in out:self.assertIs(r.outputs[key],out[key])
            for col in range(2):
                values = [a[:,col] for a in samples]
                if method == 'friedmanchisquare':
                    mask = ~np.any(np.isnan(values),axis=0)
                    values = [a[mask] for a in values]
                else:values = [a[~np.isnan(a)] for a in values]
                ref = getattr(stats,method)(*values)
                for key in out:np.testing.assert_allclose(out[key][0,col],getattr(ref,key),rtol=3e-12,atol=1e-14)
            for v in out.values():v[...] = 91
            with self.assertRaises(ValueError):
                getattr(self.api,method)(*samples,nan_policy='raise',keepdims=True,out=out)
            for v in out.values():np.testing.assert_array_equal(v,91)
            r = getattr(self.api,method)(*samples)
            self.assertTrue(np.all(np.isnan(r.outputs['pvalue'])))
        clean = [np.arange(6.)+i for i in range(3)]
        with self.assertRaises(ValueError):
            self.api.bartlett(*clean,out=dict(statistic=clean[0][:1].reshape(()),pvalue=np.empty(())))
        buffer = np.empty(())
        with self.assertRaises(ValueError):self.api.kruskal(*clean,out=dict(statistic=buffer,pvalue=buffer))

    def test_group_invalid_empty_and_constant(self):
        for method in self.methods:
            with self.assertRaises(ValueError):getattr(self.api,method)([1,2])
            with self.assertRaises(TypeError):getattr(self.api,method)([1,2],[3,4],[5,6],keepdims=1)
            for axis in (3,(0,0)):
                with self.assertRaises(ValueError):getattr(self.api,method)([1,2],[3,4],[5,6],axis=axis)
            with self.assertRaises(ValueError):getattr(self.api,method)([1,2],[3,4],[5,6],nan_policy='bad')
            for samples in ((np.ones(5),)*3,(np.empty(0),)*3):
                r = getattr(self.api,method)(*samples)
                self.assertEqual(r.status,0)
                self.assertTrue(np.isnan(r.outputs['pvalue']))
            r = getattr(self.api,method)(*[np.empty((4,0))]*3)
            self.assertEqual(r.status,0);self.assertEqual(r.outputs['statistic'].shape,(0,))
        for method in ('levene','fligner'):
            for kw in (dict(center='bad'),dict(proportiontocut=np.nan),dict(proportiontocut=.5)):
                with self.assertRaises(ValueError):getattr(self.api,method)([1,2],[3,4],**kw)
        r = self.api.f_oneway(np.ones(3),np.full(3,2.))
        self.assertEqual(r.outputs['statistic'],np.inf);self.assertEqual(r.outputs['pvalue'],0)
        self.assertTrue(np.isnan(self.api.f_oneway(np.ones(3),np.full(3,2.),equal_var=False).outputs['pvalue']))
        for method in self.methods:
            r = getattr(self.api,method)([0.,1.,np.inf],[2.,3.,4.],[5.,6.,7.])
            self.assertEqual(r.status,0)
        r = self.api.levene([0.,2.],[0.,4.])
        self.assertTrue(all(np.isnan(v) for v in r.outputs.values()))

    def test_group_raw_validation_and_integer_guards(self):
        values = np.arange(12.,dtype=float).reshape(6,2,order='F')
        out = {key:np.full(2,91.) for key in ('statistic','pvalue')}
        for method in self.methods[:-1]:
            opts = dict(nan_policy=0)
            if method=='f_oneway':opts['equal_var'] = 1
            if method in ('levene','fligner'):opts.update(center_code=0,proportiontocut=.05)
            for lengths in ([2,-1,5],[2,2,3],[2,2,1]):
                self.assertEqual(getattr(self.raw,method)(values,np.array(lengths,dtype=np.intc),out=out,**opts).status,1)
            for key in opts:
                bad = dict(opts);bad[key] = 8
                self.assertEqual(getattr(self.raw,method)(values,np.array([3,3],dtype=np.intc),out=out,**bad).status,1)
            nan = values.copy();nan[1,0] = np.nan
            self.assertEqual(getattr(self.raw,method)(nan,np.array([3,3],dtype=np.intc),out=out,
                             **dict(opts,nan_policy=2)).status,2)
            for v in out.values():np.testing.assert_array_equal(v,91)
        self.assertEqual(self.raw.kruskal(np.empty((1291,0)),np.array([600,691],dtype=np.intc),nan_policy=0).status,1)
        self.assertEqual(self.raw.friedmanchisquare(np.empty((1291,0,0)),nan_policy=0).status,1)
        self.assertEqual(self.raw.friedmanchisquare(np.empty((100,3000,0)),nan_policy=0).status,1)
        self.assertEqual(self.raw.kruskal(np.empty((1290,0)),np.array([600,690],dtype=np.intc),nan_policy=0).status,0)
        self.assertEqual(self.raw.friedmanchisquare(np.empty((1290,1,0)),nan_policy=0).status,0)
        with self.assertRaises(ValueError):self.api.kruskal(np.empty((600,0)),np.empty((691,0)))
        with self.assertRaises(ValueError):self.api.friedmanchisquare(*[np.empty((3000,0))]*100)

    def test_group_native_and_c_clients(self):
        exe = self.folder/'groups-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/test_hypothesis_groups_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if os.name=='nt' else ''))
            exe = self.folder/(name.replace('+','p')+'-groups.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                base.ROOT/'bindings/python/tests/fixtures/hypothesis_groups_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))


del _ExtendedTests  # unittest discovery should run inherited checks only once.

if __name__ == '__main__':
    unittest.main()
