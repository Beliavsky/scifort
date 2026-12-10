# SPDX-License-Identifier: MIT
"""Trimmed statistics interfaces and existing descriptive regressions."""
import math
import warnings

import numpy as np
from scipy import stats

import test_standardize_c_api as previous
import test_descriptive_c_api as base

METHODS = ('trim_mean', 'tmean', 'tvar', 'tstd', 'tsem', 'tmin', 'tmax')


class TrimmedTests(previous.StandardizeTests):
    def reference(self, method, x, axis, options, policy, keep):
        from scifort.reductions import _axes
        axes = tuple(sorted(_axes(axis, np.ndim(x))))
        retained = tuple(i for i in range(np.ndim(x)) if i not in axes)
        shape = tuple(np.shape(x)[i] for i in retained)
        rows = math.prod(np.shape(x)[i] for i in axes)
        columns = math.prod(shape)
        # Some SciPy 1.15 masked-array reductions reject non-native dtype details.
        packed = np.asarray(np.transpose(x, axes+retained).reshape((rows,columns),order='F'),
                            dtype=np.float64)
        values=[]
        for column in packed.T:
            if policy == 'omit':
                column = column[~np.isnan(column)]
            if not len(column) or (policy == 'propagate' and np.any(np.isnan(column))):
                values.append(np.nan)
                continue
            try:
                values.append(getattr(stats,method)(column,**options))
            except ValueError as error:
                # SciFort's documented empty-selection contract is a numerical NaN.
                if 'No array values' not in str(error):
                    raise
                values.append(np.nan)
        target = tuple(1 if i in axes else n for i,n in enumerate(np.shape(x))) if keep else shape
        return np.asarray(values).reshape(target,order='F')

    def compare_trimmed(self, x, axis, options=None, policy='propagate', keep=False):
        options = options or {}
        for method in METHODS:
            opts=options.get(method,dict(proportiontocut=.2) if method=='trim_mean' else {})
            with warnings.catch_warnings(), np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                expected=self.reference(method,x,axis,opts,policy,keep)
                result=getattr(self.api,method)(x,axis=axis,nan_policy=policy,keepdims=keep,**opts)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['value'],expected,rtol=8e-13,atol=3e-14,
                                       err_msg=str((method,np.shape(x),axis,opts,policy)))

    def test_trimmed_ranks_axes_layouts(self):
        for rank in range(1,16):
            shape=(6,) if rank==1 else (2,)+(1,)*(rank-2)+(3,)
            x=(np.arange(6.)+1).reshape(shape)
            for axis in (None,0,-1,tuple(range(0,rank,2)),()):
                for keep in (False,True):
                    self.compare_trimmed(x,axis,keep=keep)
            for view in (np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype('>f8')):
                self.compare_trimmed(view,None)

    def test_trimmed_limits_endpoints_and_ddof(self):
        x=np.arange(1.,31.).reshape(10,3)
        for limits in (None,(None,None),(None,20.),(5.,None),(5.,20.)):
            for inclusive in ((True,True),(False,True),(True,False),(False,False)):
                opts={m:dict(limits=limits,inclusive=inclusive) for m in ('tmean','tvar','tstd','tsem')}
                opts['tmin']=dict(lowerlimit=None if limits is None else limits[0],inclusive=inclusive[0])
                opts['tmax']=dict(upperlimit=None if limits is None else limits[1],inclusive=inclusive[1])
                self.compare_trimmed(x,0,opts)
                self.compare_trimmed(x,None,opts,keep=True)
        for ddof in (0,1,3):
            self.compare_trimmed(x,0,{m:dict(ddof=ddof) for m in ('tvar','tstd','tsem')})
        for fraction in (0.,.1,.25,.49,.5):
            self.compare_trimmed(x,None,dict(trim_mean=dict(proportiontocut=fraction)))
        # Rounding is per selected sample after NaN omission.
        self.compare_trimmed([0.,1.,2.,3.,100.,np.nan],None,
                             dict(trim_mean=dict(proportiontocut=.2)),policy='omit')

    def test_trimmed_nan_policies_and_degenerate(self):
        x=np.arange(12.).reshape(4,3)+1
        x[0,1]=np.nan
        for policy in ('propagate','omit'):
            for axis in (None,0,1,(0,1),()):
                self.compare_trimmed(x,axis,policy=policy)
        for x in (np.empty((0,3)),np.empty((2,0)),np.full((3,2),np.nan),np.ones((4,2))):
            for policy in ('propagate','omit'):
                self.compare_trimmed(x,0,policy=policy)
        for method in METHODS:
            options=dict(proportiontocut=.2) if method=='trim_mean' else {}
            out=np.full(3,91.)
            with self.assertRaises(ValueError):
                getattr(self.api,method)([[1.,2.,3.],[4.,np.nan,6.]],axis=0,
                                        nan_policy='raise',out={'value':out},**options)
            np.testing.assert_array_equal(out,91.)
        for method in ('tmean','tvar','tstd','tsem'):
            self.assertTrue(np.isnan(getattr(self.api,method)([1.,2.,3.],limits=(10.,20.)).outputs['value']))
            self.assertTrue(np.isnan(getattr(self.api,method)([1.,2.,3.],limits=(3.,1.)).outputs['value']))
        self.assertTrue(np.isnan(self.api.tmin([1.,2.],lowerlimit=3.).outputs['value']))
        self.assertTrue(np.isnan(self.api.tmax([1.,2.],upperlimit=0.).outputs['value']))
        self.assertTrue(np.isposinf(self.api.tmax([1.,np.inf]).outputs['value']))
        self.assertTrue(np.isneginf(self.api.tmin([-np.inf,1.]).outputs['value']))
        self.assertTrue(np.isnan(self.api.tvar([1.],ddof=1).outputs['value']))

    def test_trimmed_validation_buffers_and_raw(self):
        x=np.asfortranarray(np.arange(12.).reshape(4,3)+1)
        for method in METHODS:
            options=dict(proportiontocut=.2) if method=='trim_mean' else {}
            out=np.empty(3)
            result=getattr(self.api,method)(x,axis=0,out={'value':out},**options)
            self.assertIs(result.outputs['value'],out)
            with self.assertRaises(ValueError):
                getattr(self.api,method)(x,axis=0,out={'value':x[:,0]},**options)
            with self.assertRaises(TypeError):
                getattr(self.api,method)(np.array([1+2j,3+4j]),**options)
        for fraction in (-.1,.50001,np.nan,np.inf,1e300):
            with self.assertRaises(ValueError):
                self.api.trim_mean(x,fraction)
            out=np.full(3,91.)
            self.assertEqual(self.raw.trim_mean(x,fraction,nan_policy=0,out={'value':out}).status,1)
            np.testing.assert_array_equal(out,91.)
        for method in ('tmean','tvar','tstd','tsem'):
            for limits in (1.,(1.,),(1.,2.,3.)):
                with self.assertRaises(ValueError):getattr(self.api,method)(x,limits=limits)
            with self.assertRaises(TypeError):getattr(self.api,method)(x,inclusive=(1,True))
        for method in ('tvar','tstd','tsem'):
            with self.assertRaises(ValueError):getattr(self.api,method)(x,ddof=-1)
        raw_options=dict(has_lower=0,lower_limit=np.nan,has_upper=0,upper_limit=np.nan,
                         include_lower=1,include_upper=1)
        # Absent limits are truly omitted; ignored NaNs do not filter data.
        result=self.raw.tmean(x,nan_policy=2,**raw_options)
        np.testing.assert_allclose(result.outputs['value'],np.mean(x,axis=0),rtol=3e-14)
        for option in ('has_lower','has_upper','include_lower','include_upper'):
            bad=dict(raw_options);bad[option]=2
            out=np.full(3,92.)
            self.assertEqual(self.raw.tmean(x,nan_policy=0,out={'value':out},**bad).status,1)
            np.testing.assert_array_equal(out,92.)

    def test_trimmed_original_native_regressions(self):
        for name in ('trimmed','proportion_trim'):
            source=(base.ROOT/f'test/test_descriptive_{name}.f90').read_text()
            first=f'scifort_descriptive_{name}_1_8'
            second=f'scifort_descriptive_{name}_9_15'
            source=source.replace('use scifort_stats, only :',f'use {first}\n    use {second}, only :')
            path=self.folder/('native-original-'+name+'.f90');path.write_text(source)
            exe=path.with_suffix('.exe')
            base.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
                      base.ROOT/f'src/descriptive_{name}_1_8.f90',
                      base.ROOT/f'src/descriptive_{name}_9_15.f90',path,self.path,'-o',exe],cwd=self.folder)
            base.run([exe],env=self.environment)

    def test_trimmed_defaults_and_raw_policies(self):
        x=np.asfortranarray(np.arange(12.).reshape(4,3)+1)
        for method in METHODS:
            options=dict(proportiontocut=.2) if method=='trim_mean' else {}
            expected=getattr(stats,method)(x,**options)
            actual=getattr(self.api,method)(x,**options)
            np.testing.assert_allclose(actual.outputs['value'],expected,rtol=8e-13,atol=3e-14)
            raw_options=(dict(proportiontocut=.2) if method=='trim_mean' else
                         dict(has_lower=0,lower_limit=0.,include_lower=1) if method=='tmin' else
                         dict(has_upper=0,upper_limit=0.,include_upper=1) if method=='tmax' else
                         dict(has_lower=0,lower_limit=0.,has_upper=0,upper_limit=0.,
                              include_lower=1,include_upper=1))
            if method in ('tvar','tstd','tsem'):raw_options['ddof']=1
            data=x.copy(order='F');data[3,2]=np.nan
            for policy,status in ((2,2),(7,1)):
                out=np.full(3,95.)
                result=getattr(self.raw,method)(data,nan_policy=policy,out={'value':out},**raw_options)
                self.assertEqual(result.status,status)
                np.testing.assert_array_equal(out,95.)
            if method in ('tvar','tstd','tsem'):
                out=np.full(3,96.)
                self.assertEqual(getattr(self.raw,method)(x,nan_policy=0,out={'value':out},
                                                          **dict(raw_options,ddof=-1)).status,1)
                np.testing.assert_array_equal(out,96.)
