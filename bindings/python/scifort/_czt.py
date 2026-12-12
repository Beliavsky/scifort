# SPDX-License-Identifier: MIT
"""Array/axis conventions and shared ownership for native chirp-Z transforms."""
import numpy as np
from ._filter_design import _count, _scalar, _vector
from ._signal_arrays import numeric, axis as resolve_axis

CZT_GROUPS=('czt_plan_ownership','signal_czt','signal_czt_nd')


def _length(value,name):
    return _count(value,name,minimum=1,maximum=2000000)


def _frequency(value):
    if np.ndim(value)==0:return _scalar(value,'fn',real=True),'scalar'
    value=_vector(value,'fn',real=True).copy()
    if value.size!=2:raise ValueError('fn must be a scalar or a pair of frequencies')
    return value,'pair'


class _TransformPlan:
    """Shared Python ownership and queries for native transform plans."""
    def __init__(self,owner,handle):self._owner=owner;self._handle=handle
    @property
    def closed(self):return self._handle.closed
    def close(self):self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('plan is closed')
        return self
    def __exit__(self,*exc):self.close()
    def _query(self,name):
        return self._owner._czt_call('signal_czt',self._label+'_plan_'+name,plan=self._handle)['value']
    @property
    def is_valid(self):return False if self.closed else bool(self._query('is_valid'))
    @property
    def input_length(self):return int(self._query('input_length'))
    @property
    def output_length(self):return int(self._query('output_length'))
    def transform(self,x,axis=-1):return self._owner._czt_transform(x,axis,plan=self)
    def __call__(self,x,axis=-1):return self.transform(x,axis)


class CZTPlan(_TransformPlan):
    """Caller-owned reusable CZT plan; initialization commits only on success."""
    _label='czt'
    def initialize(self,n,m=None,w=None,a=None):
        self._owner._czt_call('signal_czt','czt_plan_initialize',plan=self._handle,
            n=_length(n,'n'),m=None if m is None else _length(m,'m'),w=w,a=a)
        return self
    def points(self):
        return self._owner._czt_call('signal_czt','czt_plan_points',plan=self._handle,
            n_value1=self.output_length)['value'].copy()


class ZoomFFTPlan(_TransformPlan):
    """Caller-owned reusable zoom-FFT plan with native frequency-grid queries."""
    _label='zoom'
    def initialize(self,n,fn,m=None,fs=None,endpoint=None):
        fn,mode=_frequency(fn)
        self._owner._czt_call('signal_czt','zoom_plan_initialize_'+mode,plan=self._handle,
            n=_length(n,'n'),fn=fn,m=None if m is None else _length(m,'m'),fs=fs,endpoint=endpoint)
        return self
    def frequencies(self):
        return self._owner._czt_call('signal_czt','zoom_plan_frequencies',plan=self._handle,
            n_value1=self.output_length)['value'].copy()


class ChirpTransforms:
    """CZT and zoom transforms along Python axes, for ranks one through fifteen."""
    def _czt_call(self,group,name,**options):
        result=getattr(self._design_groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs
    def _czt_transform(self,x,axis=-1,m=None,w=None,a=None,fn=None,fs=None,endpoint=None,plan=None):
        x=numeric(x,'x').copy();ax=resolve_axis(axis,x.ndim)
        _length(x.shape[ax],'input axis length')
        if plan is not None:
            if plan._owner is not self:raise ValueError('plan belongs to another interface instance')
            if x.shape[ax]!=plan.input_length:raise ValueError('input axis length disagrees with plan')
            count=plan.output_length
        else:count=x.shape[ax] if m is None else _length(m,'m')
        output_shape=list(x.shape);output_shape[ax]=count
        options=dict(x_shape=np.array(x.shape,dtype=np.intc),y_shape=np.array(output_shape,dtype=np.intc),
            x=x.reshape(-1,order='F'),n_y=int(np.prod(output_shape,dtype=object)),axis=ax+1)
        category='complex' if np.iscomplexobj(x) else 'real'
        if plan is not None:
            method=('czt_plan_into_' if plan._label=='czt' else 'zoom_plan_into_')+category
            options['plan']=plan._handle
        elif fn is None:
            method='czt_into_'+category;options.update(m=m,w=w,a=a)
        else:
            fn,mode=_frequency(fn);method='zoom_into_'+category+'_'+mode
            options.update(fn=fn,m=m,fs=fs,endpoint=endpoint)
        out=self._czt_call('signal_czt_nd',method,**options)
        return out['y'].reshape(output_shape,order='F').copy()
    def czt(self,x,m=None,w=None,a=None,axis=-1):
        return self._czt_transform(x,axis,m,w,a)
    def zoom_fft(self,x,fn,m=None,fs=None,endpoint=None,axis=-1):
        fn,_=_frequency(fn)
        return self._czt_transform(x,axis,m,fn=fn,fs=fs,endpoint=endpoint)
    def czt_points(self,m,w=None,a=None):
        m=_length(m,'m')
        return self._czt_call('signal_czt','czt_points',m=m,w=w,a=a,n_value1=m)['value'].copy()
    def prepare_czt(self,n,m=None,w=None,a=None):
        result=self._czt_call('czt_plan_ownership','czt_create');handle=result['handle']
        plan=CZTPlan(self,handle)
        try:return plan.initialize(n,m,w,a)
        except BaseException:handle.close();raise
    def prepare_zoom_fft(self,n,fn,m=None,fs=None,endpoint=None):
        result=self._czt_call('czt_plan_ownership','zoom_create');handle=result['handle']
        plan=ZoomFFTPlan(self,handle)
        try:return plan.initialize(n,fn,m,fs,endpoint)
        except BaseException:handle.close();raise
