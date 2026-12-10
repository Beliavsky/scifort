# SPDX-License-Identifier: MIT
"""EDF/Monte Carlo/OBrien bindings and earlier hypothesis integration checks."""
import ctypes as C
import math
from pathlib import Path
from types import SimpleNamespace
import unittest
import warnings

import numpy as np
from scipy import stats
from test_hypothesis_normality_c_api import NormalityTests as _NormalityTests
import test_hypothesis_c_api as base
from scifort.random import RandomState
from scifort._runtime import StateBuffer


class EDFTests(_NormalityTests):
    def stream(self,seed=18):
        return RandomState(SimpleNamespace(_library=self.library),seed)

    def test_edf_one_sample_families_and_methods(self):
        rng = np.random.default_rng(442)
        x = rng.uniform(.3,2.4,size=(15,2))
        for family in ('norm','expon','uniform'):
            for method in ('auto','exact','approx','asymp'):
                for alternative in ('two-sided','less','greater'):
                    actual = self.api.ks_1samp(x,cdf=family,args=(.2,2.3),method=method,alternative=alternative)
                    for j in range(2):
                        ref = stats.ks_1samp(x[:,j],getattr(stats,family).cdf,args=(.2,2.3),method=method,alternative=alternative)
                        for key in ('statistic','pvalue','statistic_location','statistic_sign'):
                            np.testing.assert_allclose(actual.outputs[key][j],getattr(ref,key),rtol=3e-11,atol=3e-13)
            actual = self.api.cramervonmises(x,cdf=family,args=(.2,2.3))
            for j in range(2):
                ref = stats.cramervonmises(x[:,j],getattr(stats,family).cdf,args=(.2,2.3))
                for key in ('statistic','pvalue'):
                    np.testing.assert_allclose(actual.outputs[key][j],getattr(ref,key),rtol=5e-10,atol=3e-12)
        # Native KS1 resolves exactly equal D+ and D- in favor of D-.
        tied = self.api.ks_1samp([.25,.75],cdf='uniform')
        self.assertEqual(tied.outputs['statistic'],.25)
        self.assertEqual(tied.outputs['statistic_location'],.25)
        self.assertEqual(tied.outputs['statistic_sign'],-1)

    def test_edf_ranks_axes_independent_broadcast(self):
        rng = np.random.default_rng(73)
        for rank in range(1,16):
            shape = (6,) if rank==1 else (6,)+(1,)*(rank-2)+(3,)
            x = rng.normal(size=shape);y = rng.normal(size=shape)+.1
            for axis in (None,0,-1,tuple(range(0,rank,2))):
                axes = tuple(range(rank)) if axis is None else ((axis%rank,) if isinstance(axis,int) else axis)
                retained = tuple(i for i in range(rank) if i not in axes)
                target = tuple(shape[i] for i in retained)
                for method in ('ks_1samp','ks_2samp','cramervonmises','cramervonmises_2samp'):
                    two = method.endswith('_2samp')
                    actual = getattr(self.api,method)(x,*((y,) if two else ()),axis=axis,keepdims=True)
                    expected = {k:np.empty(target) for k in ('statistic','pvalue')}
                    for coord in np.ndindex(target):
                        index = [slice(None)]*rank
                        for i,j in zip(retained,coord):index[i] = j
                        a = x[tuple(index)].ravel();b = y[tuple(index)].ravel()
                        if method=='cramervonmises_2samp':
                            # Native auto/exact switches to the asymptotic law
                            # beyond its two-million-allocation enumeration cap.
                            mode = 'asymptotic' if math.comb(len(a)+len(b),len(a))>2000000 else 'auto'
                            ref = stats.cramervonmises_2samp(a,b,method=mode)
                        elif two:ref = getattr(stats,method)(a,b)
                        else:ref = getattr(stats,method)(a,stats.norm.cdf)
                        for key in expected:expected[key][coord] = getattr(ref,key)
                    for key in expected:
                        np.testing.assert_allclose(actual.outputs[key].reshape(target),expected[key],
                            rtol=4e-9,atol=3e-12,err_msg=f'{method}: rank {rank} axis {axis}, {key}')
        a = rng.normal(size=(7,2,1));b = rng.normal(size=(9,1,3))
        for method in ('ks_2samp','cramervonmises_2samp'):
            r = getattr(self.api,method)(a,b)
            for i,j in np.ndindex(2,3):
                ref = getattr(stats,method)(a[:,i,0],b[:,0,j])
                for key in ('statistic','pvalue'):
                    np.testing.assert_allclose(r.outputs[key][i,j],getattr(ref,key),rtol=4e-9,atol=3e-12)

    def test_cvm2_order_invariance_ties_and_methods(self):
        rng = np.random.default_rng(870)
        for a,b in ((rng.normal(size=7),rng.normal(size=9)),(np.array([1.,2.,2.,3.]),np.array([1.,1.,2.,5.,5.]))):
            for method in ('exact','asymptotic','auto'):
                reference = stats.cramervonmises_2samp(a,b,method=method)
                baseline = self.api.cramervonmises_2samp(a,b,method=method)
                for key in ('statistic','pvalue'):
                    np.testing.assert_allclose(baseline.outputs[key],getattr(reference,key),rtol=4e-10,atol=3e-12)
                for _ in range(5):
                    result = self.api.cramervonmises_2samp(rng.permutation(a),rng.permutation(b),method=method)
                    for key in ('statistic','pvalue'):
                        np.testing.assert_array_equal(result.outputs[key],baseline.outputs[key])
        for method in ('exact','asymp','auto'):
            for alternative in ('two-sided','less','greater'):
                r = self.api.ks_2samp(a,b,method=method,alternative=alternative)
                ref = stats.ks_2samp(a,b,method=method,alternative=alternative)
                for key in ('statistic','pvalue'):
                    np.testing.assert_allclose(r.outputs[key],getattr(ref,key),rtol=2e-12,atol=2e-14)

    def test_obrien_ragged_axes_omission_and_buffers(self):
        rng = np.random.default_rng(11)
        samples = [rng.normal(size=(n,2,1))+i for i,n in enumerate((7,9,11))]
        samples[1] = rng.normal(size=(9,1,3))
        result = self.api.obrientransform(*samples)
        for a,value in zip(samples,result.outputs['transformed']):
            expected = np.broadcast_to(a,(len(a),2,3))
            self.assertEqual(value.shape,expected.shape)
            for i,j in np.ndindex(2,3):
                ref = stats.obrientransform(expected[:,i,j])[0]
                np.testing.assert_allclose(value[:,i,j],ref,rtol=3e-13,atol=3e-14)
        samples[0][2,0,0] = np.nan
        omitted = self.api.obrientransform(*samples,nan_policy='omit')
        self.assertTrue(np.all(np.isnan(omitted.outputs['transformed'][0][2,0,:])))
        ref = stats.obrientransform(samples[0][~np.isnan(samples[0][:,0,0]),0,0])[0]
        np.testing.assert_allclose(omitted.outputs['transformed'][0][[0,1,3,4,5,6],0,0],ref,rtol=3e-13)
        out = tuple(np.full_like(v,91.,order='F') for v in omitted.outputs['transformed'])
        actual = self.api.obrientransform(*samples,nan_policy='omit',out=out)
        for a,b in zip(out,actual.outputs['transformed']):self.assertIs(a,b)
        for a in out:a[...] = 91
        with self.assertRaises(ValueError):self.api.obrientransform(*samples,nan_policy='raise',out=out)
        for a in out:np.testing.assert_array_equal(a,91)
        for rank in range(1,16):
            x = rng.normal(size=(7,)+(1,)*(rank-1))
            for axis in (0,None,tuple(range(rank))):
                actual = self.api.obrientransform(x,axis=axis).outputs['transformed'][0]
                self.assertEqual(actual.shape,x.shape)
                np.testing.assert_allclose(actual.ravel(),stats.obrientransform(x.ravel())[0],rtol=3e-12,atol=1e-13)
        x = rng.normal(size=(4,3,5))
        actual = self.api.obrientransform(x,axis=(0,2)).outputs['transformed'][0]
        for j in range(3):
            expected = stats.obrientransform(x[:,j,:].ravel(order='F'))[0].reshape((4,5),order='F')
            np.testing.assert_allclose(actual[:,j,:],expected,rtol=3e-13,atol=3e-14)
        no_reduction = self.api.obrientransform(x,axis=()).outputs['transformed'][0]
        self.assertEqual(no_reduction.shape,x.shape);self.assertTrue(np.all(np.isnan(no_reduction)))

    def test_edf_omission_invalid_empty_and_output_canaries(self):
        x = np.arange(24.,dtype=float).reshape(12,2);y = np.sin(x)+.3
        x[1,0] = np.nan;y[3,1] = np.nan
        for method in ('ks_1samp','ks_2samp','cramervonmises','cramervonmises_2samp'):
            two = method.endswith('_2samp');args = (x,y) if two else (x,)
            result = getattr(self.api,method)(*args,nan_policy='omit')
            for j in range(2):
                a = x[~np.isnan(x[:,j]),j];b = y[~np.isnan(y[:,j]),j]
                ref = getattr(stats,method)(a,b if two else stats.norm.cdf)
                for key in ('statistic','pvalue'):
                    np.testing.assert_allclose(result.outputs[key][j],getattr(ref,key),rtol=4e-9,atol=4e-12)
            out = {key:np.full(v.shape,91,dtype=v.dtype,order='F') for key,v in result.outputs.items()}
            success = getattr(self.api,method)(*args,nan_policy='omit',out=out)
            for key in out:self.assertIs(success.outputs[key],out[key]);out[key][...] = 91
            with self.assertRaises(ValueError):getattr(self.api,method)(*args,nan_policy='raise',out=out)
            for value in out.values():np.testing.assert_array_equal(value,91)
            invalid = (np.array([np.inf]),)*len(args)
            r = getattr(self.api,method)(*invalid)
            self.assertEqual(r.status,0);self.assertTrue(np.isnan(r.outputs['statistic']))
            empty = (np.empty((4,0)),)*len(args)
            r = getattr(self.api,method)(*empty)
            self.assertEqual(r.status,0);self.assertEqual(r.outputs['statistic'].shape,(0,))
            for kw in (dict(axis=3),dict(axis=(0,0)),dict(nan_policy='bad')):
                with self.assertRaises(ValueError):getattr(self.api,method)(*args,**kw)
        for method in ('ks_1samp','cramervonmises'):
            for kw in (dict(cdf=lambda x:x),dict(cdf='bad'),dict(args=(0.,0.)),dict(args=(np.nan,1.))):
                with self.assertRaises((ValueError,TypeError)):getattr(self.api,method)([1.,2.],**kw)
        with self.assertRaises(ValueError):self.api.ks_2samp([1,2],[3,4],method='approx')
        for method in ('ks_1samp','cramervonmises'):
            x = np.arange(12.)
            out = dict(statistic=x[:1].reshape(()),pvalue=np.empty(()))
            if method=='ks_1samp':out.update(statistic_location=np.empty(()),statistic_sign=np.empty((),dtype=np.intc))
            with self.assertRaises(ValueError):getattr(self.api,method)(x,axis=None,out=out)

    @staticmethod
    def gof_statistic(sample,dist,name):
        x = np.sort(sample);n = len(x)
        if name=='ad':return -n-np.sum((2*np.arange(1,n+1)-1)/n*(dist.logcdf(x)+dist.logsf(x[::-1])))
        if name=='ks':return stats.ks_1samp(x,dist.cdf).statistic
        if name=='cvm':return stats.cramervonmises(x,dist.cdf).statistic
        q = dist.ppf(stats.beta.ppf(.5,np.arange(1,n+1),np.arange(n,0,-1)))
        return np.corrcoef(x,q)[0,1]

    def test_gof_independent_reference_and_state(self):
        data = np.array([.12,.3,.44,.52,.7,.81,.93])
        m = 9
        for family in ('norm','expon','uniform'):
            dist = getattr(stats,family)(loc=0,scale=1)
            for name in ('ad','ks','cvm','filliben'):
                stream = self.stream(135);oracle = self.stream(135)
                result = self.api.goodness_of_fit(family,data,state=stream,known_params={'loc':0,'scale':1},
                                                 statistic=name,n_mc_samples=m)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['native_status'],0)
                draws = oracle.uniform(len(data)*m).reshape(m,len(data))
                null = np.array([self.gof_statistic(dist.ppf(row),dist,name) for row in draws])
                observed = self.gof_statistic(data,dist,name)
                np.testing.assert_allclose(result.outputs['statistic'],observed,rtol=2e-11,atol=4e-13)
                np.testing.assert_allclose(result.outputs['null_distribution'],null,rtol=2e-9,atol=5e-11)
                threshold = abs(100*np.finfo(float).eps*observed)
                count = np.count_nonzero(null<=observed+threshold if name=='filliben' else null>=observed-threshold)
                self.assertEqual(result.outputs['pvalue'],(count+1)/(m+1))
                np.testing.assert_array_equal(result.outputs['fit_params'],[0.,1.])
                np.testing.assert_array_equal(stream.state,oracle.state)
        for family in ('norm','expon','uniform'):
            stream = self.stream()
            r = self.api.goodness_of_fit(family,data,state=stream,statistic='ks',n_mc_samples=11)
            self.assertEqual(r.outputs['native_status'],0)
            p = (data.mean(),data.std(ddof=1)) if family=='norm' else ((data.min(),np.mean(data-data.min())) if family=='expon' else (data.min(),np.ptp(data)))
            np.testing.assert_allclose(r.outputs['fit_params'],p,rtol=2e-14)
            np.testing.assert_allclose(r.outputs['statistic'],self.gof_statistic(data,getattr(stats,family)(*p),'ks'),rtol=2e-13)

    def test_gof_batched_omission_options_status_and_buffers(self):
        data = np.array([[.2,.3],[.4,.6],[.8,.9],[1.2,1.4],[1.6,1.9]])
        data[1,0] = np.nan
        stream = self.stream();serial = self.stream()
        r = self.api.goodness_of_fit('norm',data,state=stream,statistic='ks',n_mc_samples=7,
            known_params={'loc':0},fit_params={'scale':1.7},guessed_params={'loc':.2,'scale':2.},nan_policy='omit',keepdims=True)
        for i in range(2):
            v = data[~np.isnan(data[:,i]),i]
            ref = self.api.goodness_of_fit('norm',v,state=serial,statistic='ks',n_mc_samples=7,
                known_params={'loc':0},fit_params={'scale':1.7},guessed_params={'loc':.2,'scale':2.})
            for key in r.outputs:np.testing.assert_array_equal(r.outputs[key][0,i],ref.outputs[key])
        np.testing.assert_array_equal(stream.state,serial.state)
        grid = np.random.default_rng(101).normal(size=(6,2,3));grid[1,1,0] = np.nan
        grid_stream, grid_serial = self.stream(), self.stream()
        batched = self.api.goodness_of_fit('norm',grid,state=grid_stream,n_mc_samples=3,nan_policy='omit')
        for column in range(6):
            index = np.unravel_index(column,(2,3),order='F')
            values = grid[(slice(None),)+index];values = values[~np.isnan(values)]
            single = self.api.goodness_of_fit('norm',values,state=grid_serial,n_mc_samples=3)
            for key in batched.outputs:np.testing.assert_array_equal(batched.outputs[key][index],single.outputs[key])
        np.testing.assert_array_equal(grid_stream.state,grid_serial.state)
        out = {key:np.full(v.shape,91,dtype=v.dtype,order='F') for key,v in r.outputs.items()}
        before = stream.state
        with self.assertRaises(ValueError):self.api.goodness_of_fit('norm',data,state=stream,n_mc_samples=7,nan_policy='raise',keepdims=True,out=out)
        np.testing.assert_array_equal(stream.state,before)
        for v in out.values():np.testing.assert_array_equal(v,91)
        template = self.api.goodness_of_fit('norm',np.nan_to_num(data),state=self.stream(),n_mc_samples=7,keepdims=True)
        after = self.api.goodness_of_fit('norm',np.nan_to_num(data),state=self.stream(),n_mc_samples=7,keepdims=True,out=out)
        for key in out:self.assertIs(after.outputs[key],out[key]);np.testing.assert_array_equal(out[key],template.outputs[key])
        for rank in range(1,16):
            a = np.linspace(.1,1.,6).reshape((6,)+(1,)*(rank-1))
            r = self.api.goodness_of_fit('norm',a,state=self.stream(),n_mc_samples=3,axis=None)
            self.assertEqual(r.outputs['native_status'],0)
        invalid = self.api.goodness_of_fit('norm',np.ones(4),state=self.stream(),n_mc_samples=3)
        self.assertEqual(invalid.status,0);self.assertEqual(invalid.outputs['native_status'],1)
        self.assertTrue(np.all(np.isnan(invalid.outputs['null_distribution'])))
        empty_state = self.stream();before = empty_state.state
        r = self.api.goodness_of_fit('norm',np.empty((4,0)),state=empty_state,n_mc_samples=3)
        self.assertEqual(r.status,0);self.assertEqual(r.outputs['null_distribution'].shape,(0,3))
        np.testing.assert_array_equal(empty_state.state,before)
        for kw in (dict(n_mc_samples=0),dict(n_mc_samples=2**31-1),dict(known_params={'shape':1}),dict(fit_params={'scale':0}),dict(statistic='bad')):
            with self.assertRaises(ValueError):self.api.goodness_of_fit('norm',[.1,.3,.8],state=self.stream(),**kw)
        with self.assertRaises(TypeError):self.api.goodness_of_fit('norm',[.1,.3],state=self.stream(),n_mc_samples=True)
        bad = StateBuffer(self.library,np.zeros(6,dtype=np.int64))
        with self.assertRaises(ValueError):self.api.goodness_of_fit('norm',[.1,.3],state=bad,n_mc_samples=3)

    def test_edf_raw_invalid_counts_options_and_canaries(self):
        x = np.arange(10.).reshape(5,2);y = x+1
        for method in ('ks_1samp','ks_2samp','cramervonmises','cramervonmises_2samp'):
            opts = dict(nan_policy=0)
            if method.endswith('_2samp'):opts['y'] = y
            else:opts.update(dist_code=0,loc=0.,scale=1.)
            if method.startswith('ks_'):opts['alternative_code'] = 0
            if method!='cramervonmises':opts['method_code'] = 0
            template = getattr(self.raw,method)(x,**opts)
            out = {k:np.full(v.shape,91,dtype=v.dtype,order='F') for k,v in template.outputs.items()}
            for key in ('nan_policy','dist_code','alternative_code','method_code','scale'):
                if key not in opts:continue
                bad = dict(opts);bad[key] = 0 if key=='scale' else 9
                self.assertEqual(getattr(self.raw,method)(x,out=out,**bad).status,1)
                for v in out.values():np.testing.assert_array_equal(v,91)
        for method in ('ks_1samp','cramervonmises'):
            options = dict(dist_code=0,loc=0.,scale=1.,nan_policy=0)
            if method=='ks_1samp':options.update(alternative_code=0,method_code=0)
            self.assertEqual(getattr(self.raw,method)(np.empty((np.iinfo(np.intc).max//2+1,0)),**options).status,1)
        self.assertEqual(self.raw.cramervonmises_2samp(np.empty((1000,0)),np.empty((1000,0)),method_code=3,nan_policy=0).status,1)
        with self.assertRaises(ValueError):self.api.cramervonmises_2samp(np.empty((1000,0)),np.empty((1000,0)))
        self.assertEqual(self.raw.obrientransform(np.empty((46341,0)),np.array([46341],dtype=np.intc),0).status,1)
        self.assertEqual(self.raw.obrientransform(np.empty((0,0)),np.array([-1],dtype=np.intc),0).status,1)
        opts = dict(dist_code=0,statistic_code=1,n_mc_samples=3,parameter_flags=np.zeros(6,dtype=np.intc),parameters=np.zeros(6),nan_policy=0)
        template = self.raw.goodness_of_fit(x=x,state=self.stream(),**opts)
        out = {k:np.full(v.shape,91,dtype=v.dtype,order='F') for k,v in template.outputs.items()}
        for key in ('dist_code','statistic_code','fit_count','nan_policy'):
            state = self.stream();before = state.state
            bad = dict(opts);bad[key] = 9
            if key=='fit_count':
                with self.assertRaises(ValueError):self.raw.goodness_of_fit(x=x,state=state,out=out,**bad)
                self.assertEqual(self.raw.goodness_of_fit(x=x,state=state,**bad).status,1)
            else:
                self.assertEqual(self.raw.goodness_of_fit(x=x,state=state,out=out,**bad).status,1)
            np.testing.assert_array_equal(state.state,before)
            for v in out.values():np.testing.assert_array_equal(v,91)

    def test_edf_native_and_c_clients(self):
        exe = self.folder/'edf-native.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
            base.ROOT/'test/test_hypothesis_edf_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if base.os.name=='nt' else ''))
            exe = self.folder/(name.replace('+','p')+'-edf.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                base.ROOT/'bindings/python/tests/fixtures/hypothesis_edf_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))


del _NormalityTests
if __name__=='__main__':unittest.main()
