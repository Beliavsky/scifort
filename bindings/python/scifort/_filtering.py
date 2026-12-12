# SPDX-License-Identifier: MIT
"""Python array conventions for generated digital-filter interfaces."""
import numpy as np
from ._signal_arrays import numeric, axis as resolve_axis

FILTERING_GROUPS=('signal_filter','signal_sos_filter','signal_filtfilt',
                  'signal_gust_filter','signal_filt_nd')


def _checked(result):
    if result.status:
        raise ValueError('native filtering failed: status '+str(result.status))
    return result.outputs


def _vector(value,name):
    result=numeric(value,name,maximum_rank=1)
    if not result.size:raise ValueError(name+' must be nonempty')
    return result


def _copies(*arrays):
    dtype=np.complex128 if any(np.iscomplexobj(a) for a in arrays if a is not None) else np.float64
    return tuple(None if a is None else np.array(a,dtype=dtype,copy=True) for a in arrays)


def _shape(shape):return np.asarray(shape,dtype=np.int32)


def _state_requested(zi,return_state):
    if return_state is None:return zi is not None
    if not isinstance(return_state,(bool,np.bool_)):
        raise TypeError('return_state must be boolean or None')
    return bool(return_state)


class Filtering:
    """Digital filters for ranks 1 through 15, using Python axis numbering.

    ``return_state`` is a SciFort extension: request final states independently
    of whether initial states were supplied. With None, supplying zi selects
    the usual (samples, final_states) return value.
    """
    def _configure_filtering(self,groups):self._filtering_groups=groups

    def _filter_call(self,group,name,**options):
        return _checked(getattr(self._filtering_groups[group],name)(**options))

    def _filter(self,x,axis,zi,return_state,*,b=None,a=None,sos=None):
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim)
        want=_state_requested(zi,return_state)
        seed=None if zi is None else numeric(zi,'zi',maximum_rank=16)
        if sos is None:
            b=_vector(b,'b');a=_vector(a,'a')
            b,a,x,seed=_copies(b,a,x,seed)
            state_shape=list(x.shape);state_shape[axis]=max(b.size,a.size)-1
            options=dict(b=b,a=a);group='signal_filter';target='lfilter_nd'
        else:
            sos=numeric(sos,'sos',maximum_rank=2)
            if sos.ndim!=2 or sos.shape[1]!=6 or not sos.shape[0]:
                raise ValueError('sos must have shape (nsections,6), nsections >= 1')
            sos,x,seed=_copies(sos,x,seed)
            state_shape=[sos.shape[0],*x.shape];state_shape[axis+1]=2
            options=dict(sos=sos);group='signal_sos_filter';target='sosfilt_nd'
        state_shape=tuple(state_shape)
        if seed is not None:
            if seed.ndim!=len(state_shape):raise ValueError('zi has an invalid rank')
            state_axis=axis+1 if sos is not None else axis
            if seed.shape[state_axis]!=state_shape[state_axis]:
                raise ValueError('zi has an invalid delay extent')
            if sos is not None and seed.shape[0]!=state_shape[0]:
                raise ValueError('zi has an invalid section extent')
            try:seed=np.broadcast_to(seed,state_shape).copy()
            except ValueError as error:raise ValueError('zi has an invalid shape') from error
        count=int(np.prod(state_shape,dtype=object))
        native_state=(count,) if sos is not None else state_shape
        suffix='complex' if np.iscomplexobj(x) else 'real'
        out=self._filter_call(group,target+'_'+suffix,**options,
            x_shape=_shape(x.shape),y_shape=_shape(x.shape),x=x.ravel(order='F'),
            zi_shape=_shape(native_state if seed is not None else ()),
            zf_shape=_shape(native_state if want else ()),
            zi=None if seed is None else seed.ravel(order='F'),want_zf=int(want),
            n_y=x.size,n_zf=count if want else 0,axis=axis+1)
        values=out['y'].reshape(x.shape,order='F')
        return (values,out['zf'].reshape(state_shape,order='F')) if want else values

    def lfilter(self,b,a,x,axis=-1,zi=None,*,return_state=None):
        return self._filter(x,axis,zi,return_state,b=b,a=a)

    def sosfilt(self,sos,x,axis=-1,zi=None,*,return_state=None):
        return self._filter(x,axis,zi,return_state,sos=sos)

    def lfilter_zi(self,b,a):
        b,a=_copies(_vector(b,'b'),_vector(a,'a'))
        suffix='complex' if np.iscomplexobj(b) else 'real'
        return self._filter_call('signal_filter','lfilter_zi_'+suffix,
            b=b,a=a,n_values1=max(b.size,a.size)-1)['values']

    def lfiltic(self,b,a,y,x=None):
        b=_vector(b,'b');a=_vector(a,'a')
        y=numeric(y,'y',maximum_rank=1)
        x=None if x is None else numeric(x,'x',maximum_rank=1)
        b,a,y,x=_copies(b,a,y,x)
        suffix='complex' if np.iscomplexobj(b) else 'real'
        return self._filter_call('signal_filter','lfiltic_'+suffix,
            b=b,a=a,y=y,x=x,n_values1=max(b.size,a.size)-1)['values']

    def sosfilt_zi(self,sos):
        sos=numeric(sos,'sos',maximum_rank=2)
        if sos.ndim!=2 or sos.shape[1]!=6 or not sos.shape[0]:
            raise ValueError('sos must have shape (nsections,6), nsections >= 1')
        sos=sos.copy();suffix='complex' if np.iscomplexobj(sos) else 'real'
        return self._filter_call('signal_sos_filter','sosfilt_zi_'+suffix,
            sos=sos,n_values1=sos.shape[0],n_values2=2)['values']

    def _forward_backward(self,x,axis,padtype,padlen,method,irlen,*,b=None,a=None,sos=None):
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim)
        if sos is None:
            b,a,x=_copies(_vector(b,'b'),_vector(a,'a'),x)
            options=dict(b=b,a=a);target='filtfilt_nd'
        else:
            sos=numeric(sos,'sos',maximum_rank=2)
            if sos.ndim!=2 or sos.shape[1]!=6 or not sos.shape[0]:
                raise ValueError('sos must have shape (nsections,6), nsections >= 1')
            sos,x=_copies(sos,x);options=dict(sos=sos);target='sosfiltfilt_nd'
        suffix='complex' if np.iscomplexobj(x) else 'real'
        out=self._filter_call('signal_filt_nd',target+'_'+suffix,**options,
            x_shape=_shape(x.shape),y_shape=_shape(x.shape),x=x.ravel(order='F'),
            axis=axis+1,padtype='none' if padtype is None else padtype,
            padlen=padlen,method=method,irlen=irlen,n_y=x.size)
        return out['y'].reshape(x.shape,order='F')

    def filtfilt(self,b,a,x,axis=-1,padtype='odd',padlen=None,method='pad',irlen=None):
        return self._forward_backward(x,axis,padtype,padlen,method,irlen,b=b,a=a)

    def sosfiltfilt(self,sos,x,axis=-1,padtype='odd',padlen=None,*,method='pad',irlen=None):
        """Forward/backward SOS filtering; method='gust' and irlen are SciFort extensions."""
        return self._forward_backward(x,axis,padtype,padlen,method,irlen,sos=sos)
