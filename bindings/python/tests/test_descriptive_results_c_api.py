# SPDX-License-Identifier: MIT
"""Multiple-output summaries and trimming arrays; earlier descriptive ABI checks."""
import math
import warnings
import numpy as np
from scipy import stats
import test_descriptive_c_api as base


class ResultTests(base.DescriptiveTests):
    def reference(self,x,axis,keep=False,ddof=1,bias=True,policy='propagate'):
        from scifort.reductions import _axes
        axes=tuple(sorted(_axes(axis,np.ndim(x))))
        retained=tuple(i for i in range(np.ndim(x)) if i not in axes)
        shape=tuple(np.shape(x)[i] for i in retained)
        rows=math.prod(np.shape(x)[i] for i in axes);cols=math.prod(shape)
        packed=np.asarray(np.transpose(x,axes+retained).reshape((rows,cols),order='F'),dtype=np.float64)
        target=tuple(1 if i in axes else n for i,n in enumerate(np.shape(x))) if keep else shape
        mode=stats.mode(packed,axis=0,nan_policy=policy)
        m=dict(mode=mode.mode.reshape(target,order='F'),count=mode.count.reshape(target,order='F'))
        if not np.size(x):return m,None
        d=stats.describe(packed,axis=0,ddof=ddof,bias=bias,nan_policy=policy)
        fields=dict(nobs=np.broadcast_to(d.nobs,(cols,)),minimum=d.minmax[0],maximum=d.minmax[1],
                    mean=d.mean,variance=d.variance,skewness=d.skewness,kurtosis=d.kurtosis)
        desc={k:np.ma.asarray(v,dtype=float).filled(np.nan).reshape(target,order='F') for k,v in fields.items()}
        return m,desc

    def compare_results(self,x,axis,keep=False,ddof=1,bias=True,policy='propagate'):
        with warnings.catch_warnings(),np.errstate(all='ignore'):
            warnings.simplefilter('ignore')
            m,d=self.reference(x,axis,keep,ddof,bias,policy)
            mode=self.api.mode(x,axis=axis,keepdims=keep,nan_policy=policy)
            self.assertEqual(mode.status,0)
            for k,v in m.items():np.testing.assert_array_equal(mode.outputs[k],v)
            self.assertEqual(mode.outputs['count'].dtype,np.dtype(np.intc))
            if d is not None:
                result=self.api.describe(x,axis=axis,keepdims=keep,ddof=ddof,bias=bias,nan_policy=policy)
                self.assertEqual(result.status,0)
                for k,v in d.items():
                    np.testing.assert_allclose(result.outputs[k],v,rtol=9e-12,atol=4e-14,
                                               err_msg=str((k,np.shape(x),axis,ddof,bias,policy)))
                self.assertEqual(result.outputs['nobs'].dtype,np.dtype(np.intc))

    def test_summaries_ranks_axes_layouts(self):
        for rank in range(1,16):
            shape=(8,) if rank==1 else (2,)+(1,)*(rank-2)+(4,)
            x=np.array([1.,1.,2.,4.,2.,3.,4.,4.]).reshape(shape)
            for axis in (None,0,-1,tuple(range(0,rank,2)),()):
                for keep in (False,True):self.compare_results(x,axis,keep)
            for view in (np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype('>f8')):
                self.compare_results(view,None,ddof=0,bias=False)

    def test_summaries_nan_masking_counts_and_endpoints(self):
        for data in ([[1.,np.nan],[2.,3.],[np.nan,4.],[4.,5.]],
                     [[1.,1.],[2.,np.inf],[np.nan,3.]],np.full((4,2),np.nan),np.ones((4,2))):
            for policy in ('propagate','omit'):
                for axis in (None,0,1):self.compare_results(np.asarray(data),axis,policy=policy)
        # NaNs are a modal category; a tied finite category wins before NaN.
        for data,expected,count in (([1.,np.nan,np.nan],np.nan,2),([1.,1.,np.nan,np.nan],1.,2),
                                    ([-np.inf,-np.inf,np.inf],-np.inf,2)):
            r=self.api.mode(data)
            np.testing.assert_equal(r.outputs['mode'],expected);self.assertEqual(r.outputs['count'],count)
        for shape in ((0,3),(2,0),(0,)):
            self.compare_results(np.empty(shape),0)
            with self.assertRaises(ValueError):self.api.describe(np.empty(shape))
        for ddof in (0,1,2):
            for bias in (False,True):self.compare_results(np.arange(24.).reshape(6,4),0,ddof=ddof,bias=bias)
        # Retain native variance convention when divisor adjustment exceeds selected count.
        self.assertEqual(float(self.api.describe([1.,3.],ddof=3).outputs['variance']),-2.)

    def test_multiple_output_buffers_aliases_and_rejection(self):
        x=np.asfortranarray(np.arange(12.).reshape(4,3)+1)
        for method in ('mode','describe'):
            r=getattr(self.api,method)(x)
            out={k:np.full(v.shape,91,dtype=v.dtype,order='F') for k,v in r.outputs.items()}
            actual=getattr(self.api,method)(x,out=out)
            for k in out:self.assertIs(actual.outputs[k],out[k])
            broken=dict(out)
            if method=='mode':broken['mode']=x[:,0][:3]
            else:broken['mean']=x[:,0][:3]
            with self.assertRaises(ValueError):getattr(self.api,method)(x,out=broken)
            if method=='describe':
                broken=dict(out);broken['mean']=broken['minimum']
                with self.assertRaises(ValueError):self.api.describe(x,out=broken)
            data=x.copy(order='F');data[3,2]=np.nan
            for v in out.values():v[...] = 92
            with self.assertRaises(ValueError):getattr(self.api,method)(data,nan_policy='raise',out=out)
            for v in out.values():np.testing.assert_array_equal(v,92)
            with self.assertRaises(ValueError):getattr(self.api,method)(x,out={})
        with self.assertRaises(ValueError):self.api.describe(x,ddof=-1)
        with self.assertRaises(TypeError):self.api.describe(x,bias=1)

    def compare_trim(self,x,p,axis,tail=None):
        method='trimboth' if tail is None else 'trim1'
        kwargs={} if tail is None else dict(tail=tail)
        if not np.size(x):
            # Native trimming preserves empty input extents, even when SciPy
            # trim1 reduces another (nonzero) extent of an empty array.
            expected=np.asarray(x).ravel() if axis is None else np.asarray(x)
        elif method=='trimboth' and p==.5:
            # Empty output is an explicit extension beyond SciPy 1.15/native error-stop paths.
            if axis is None:
                sorted_x=np.sort(np.asarray(x).ravel());cut=len(sorted_x)//2
                expected=sorted_x[cut:len(sorted_x)-cut]
            else:
                sorted_x=np.sort(x,axis=axis);cut=np.shape(x)[axis]//2
                index=[slice(None)]*np.ndim(x);index[axis]=slice(cut,np.shape(x)[axis]-cut)
                expected=sorted_x[tuple(index)]
        else:expected=getattr(stats,method)(x,p,axis=axis,**kwargs)
        actual=getattr(self.api,method)(x,p,axis=axis,**kwargs)
        self.assertEqual(actual.status,0)
        # SciPy partitioning order is unspecified; SciFort returns sorted values.
        np.testing.assert_array_equal(actual.outputs['value'],np.sort(expected,axis=axis))

    def test_trimming_ranks_fractions_empty_nan_and_layouts(self):
        for rank in range(1,16):
            shape=(8,) if rank==1 else (2,)+(1,)*(rank-2)+(4,)
            x=np.array([8.,1.,5.,2.,4.,3.,7.,6.]).reshape(shape)
            for axis in (None,0,-1):
                for p in (0.,.2,.5):
                    self.compare_trim(x,p,axis)
                    for tail in ('left','right'):self.compare_trim(x,p,axis,tail)
            for view in (np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype('>f8')):
                self.compare_trim(view,.25,None)
        for x in (np.empty((0,3)),np.empty((4,0)),np.array([[np.nan,3.],[1.,np.nan],[2.,np.inf]])):
            for axis in (None,0,-1):
                self.compare_trim(x,.25,axis)
                for tail in ('left','right'):self.compare_trim(x,.25,axis,tail)
        for tail in ('left','right'):self.compare_trim([3.,1.,2.],1.,0,tail)
        # Both-tail trimming at one half deliberately permits an empty result.
        self.assertEqual(self.api.trimboth([1.,2.],.5).outputs['value'].shape,(0,))

    def test_trimming_buffers_fraction_validation_and_raw_capacity(self):
        x=np.asfortranarray(np.arange(12.).reshape(4,3))
        for method,kwargs in (('trimboth',{}),('trim1',dict(tail='left'))):
            r=getattr(self.api,method)(x,.25,**kwargs)
            out=np.empty(r.outputs['value'].shape,order='F')
            result=getattr(self.api,method)(x,.25,out={'value':out},**kwargs)
            self.assertIs(result.outputs['value'],out)
            np.testing.assert_array_equal(out,r.outputs['value'])
            for p in (-1.,np.nan,np.inf,1e200):
                with self.assertRaises(ValueError):getattr(self.api,method)(x,p,**kwargs)
            with self.assertRaises(TypeError):getattr(self.api,method)(x,.25,axis=(0,1),**kwargs)
        with self.assertRaises(ValueError):self.api.trimboth(x,.51)
        with self.assertRaises(ValueError):self.api.trim1(x,1.01)
        with self.assertRaises(ValueError):self.api.trim1(x,.2,tail='both')
        raw=dict(proportiontocut=.25)
        for method,kept in (('trimboth',2),('trim1',3)):
            options=dict(raw,**({} if method=='trimboth' else dict(tail_code=2)))
            out=np.full((kept+1,3),91.,order='F')
            self.assertEqual(getattr(self.raw,method)(x,n_keep=kept+1,out={'value':out},**options).status,3)
            np.testing.assert_array_equal(out,91.)
            good=np.full((kept,3),92.,order='F')
            self.assertEqual(getattr(self.raw,method)(x,n_keep=kept,out={'value':good},**dict(options,proportiontocut=np.nan)).status,1)
            np.testing.assert_array_equal(good,92.)

    def test_raw_summary_errors_preserve_every_output(self):
        x=np.asfortranarray([[1.,2.],[3.,np.nan]])
        for method,options in (('mode',{}),('describe',dict(ddof=1,bias=1))):
            ordinary=getattr(self.raw,method)(np.nan_to_num(x),nan_policy=0,**options)
            out={k:np.full(v.shape,91,dtype=v.dtype,order='F') for k,v in ordinary.outputs.items()}
            for policy,status in ((2,2),(8,1)):
                self.assertEqual(getattr(self.raw,method)(x,nan_policy=policy,out=out,**options).status,status)
                for v in out.values():np.testing.assert_array_equal(v,91)
        for options in (dict(ddof=-1,bias=1),dict(ddof=1,bias=2)):
            self.assertEqual(self.raw.describe(x,nan_policy=0,**options).status,1)

    def test_original_native_summary_and_proportion_regressions(self):
        for name in ('summary','proportion_trim'):
            source=(base.ROOT/f'test/test_descriptive_{name}.f90').read_text()
            if name=='summary':
                source=source.replace('use scifort_stats,','use scifort_descriptive_summary_engine,')
                sources=[base.ROOT/'src/descriptive_summary_engine.f90']
            else:
                source=source.replace('use scifort_stats, only :',
                    'use scifort_descriptive_proportion_trim_1_8\n    use scifort_descriptive_proportion_trim_9_15, only :')
                sources=[base.ROOT/f'src/descriptive_proportion_trim_{s}.f90' for s in ('1_8','9_15')]
            path=self.folder/('native-results-'+name+'.f90');path.write_text(source)
            exe=path.with_suffix('.exe')
            # The unchanged rank-15 native summary test aborts with Equation
            # gfortran 17's -ftrapv. Retain bounds/runtime checks for this
            # standalone regression; the ABI library/clients retain -ftrapv.
            flags=[f for f in self.flags if not (name=='summary' and f=='-ftrapv')]
            base.run([self.compiler,*flags,'-I',self.folder,'-J',self.folder,*sources,path,self.path,'-o',exe],cwd=self.folder)
            base.run([exe],env=self.environment)

    def test_native_and_c_result_clients(self):
        exe=self.folder/'native-results.exe'
        base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                  base.ROOT/'test/test_descriptive_results_c_api.f90',self.path,'-o',exe],cwd=self.folder)
        self.assertIn('PASS',base.run([exe],env=self.environment))
        for name,standard in (('gcc','c11'),('g++','c++11')):
            compiler=base.Path(self.compiler).with_name(name+('.exe' if base.os.name=='nt' else ''))
            exe=self.folder/(name.replace('+','p')+'-results.exe')
            base.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',base.ROOT/'include',
                      base.ROOT/'bindings/python/tests/fixtures/descriptive_results_client.c',self.path,'-o',exe],cwd=self.folder)
            self.assertIn('PASS',base.run([exe],env=self.environment))
