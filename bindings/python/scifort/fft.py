# SPDX-License-Identifier: MIT
"""Native Fourier, real-to-real and Hankel transforms with Python axis conventions."""
import math
import numpy as np


FFT_GROUPS=('fft_vectors_real','fft_vectors_complex','fft_nd_real','fft_nd_complex',
            'fft_utilities','fft_hankel','fft_plans')


def _index(value,name):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
        raise TypeError(name+' must be an integer')
    return int(value)


def _indices(values,name):
    try:return tuple(_index(v,name) for v in values)
    except TypeError as error:raise TypeError(name+' must be an integer sequence') from error


def _norm(norm):
    if norm is None:return 'backward'
    if norm not in ('backward','forward','ortho'):raise ValueError('norm must be backward, forward or ortho')
    return norm


def _array(a):
    a=np.asarray(a)
    if a.dtype.kind not in 'biufc':raise TypeError('transform input must be numeric')
    if not 1<=a.ndim<=15:raise ValueError('transform rank must be in 1..15')
    return a.astype(np.complex128 if a.dtype.kind=='c' else np.float64,copy=False)


def _axis(axis,rank):
    axis=_index(axis,'axis')
    if not -rank<=axis<rank:raise ValueError('axis is outside the input rank')
    return axis%rank


def _axes(axes,rank):
    if axes is None:return None
    return tuple(_axis(v,rank) for v in _indices(axes,'axes'))


def _checked(result):
    if result.status:raise ValueError('native transform failed: status '+str(result.status))
    return result.outputs


class FFTPlan:
    """SciFort extension: one owned complex FFT plan; close or use a with block."""
    def __init__(self,group,n=None):
        self._group=group
        result=_checked(group.plan_create(n=None if n is None else _index(n,'n')))
        self._handle=result['handle']

    @property
    def closed(self):return self._handle.closed

    @property
    def length(self):return _checked(self._group.plan_length(self._handle))['n']

    def initialize(self,n):
        """Prepare a new length; a failed native initialization retains the old plan."""
        _checked(self._group.plan_initialize(self._handle,_index(n,'n')))
        return self

    def clear(self):
        """Release scratch storage; keep the live object available for initialization."""
        _checked(self._group.plan_clear(self._handle))

    def execute(self,x):
        """Return an unscaled forward transform without modifying x."""
        return self._execute(x,False)

    def inverse(self,x):
        """Return the inverse transform divided by the prepared length."""
        return self._execute(x,True)

    def _execute(self,x,inverse):
        x=_array(x)
        if x.ndim!=1:raise ValueError('a plan operates on a vector')
        return _checked(self._group.plan_execute(self._handle,x,inverse))['y']

    def close(self):self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('FFT plan is closed')
        return self
    def __exit__(self,*exc):self.close()


class Transforms:
    """Array shape and zero-based axis conventions above generated interfaces."""
    def __init__(self,groups):self._groups=groups

    def _call(self,group,method,**args):return _checked(getattr(self._groups[group],method)(**args))

    def _one(self,method,a,n,axis,norm,kind=None,orthogonalize=None):
        a=_array(a);axis=_axis(axis,a.ndim);norm=_norm(norm)
        n=None if n is None else _index(n,'n')
        if method in ('rfft','ihfft') and a.dtype.kind=='c':raise TypeError(method+' requires real input')
        if a.ndim!=1:
            return self._many(method+'n',a,None if n is None else (n,),(axis,),norm,kind,orthogonalize)
        category='complex' if a.dtype.kind=='c' else 'real'
        raw=method if method in ('rfft','ihfft') else method+'_'+category
        length=n if n is not None else 2*(a.size-1) if method in ('irfft','hfft') else a.size
        output=length//2+1 if method in ('rfft','ihfft') and length>0 else max(0,length)
        options=dict(x=a,n=n,norm=norm,n_output=output)
        if kind is not None:
            options.update(type=_index(kind,'type'),orthogonalize=orthogonalize)
        return self._call('fft_vectors_'+category,raw,**options)['y']

    def _many(self,method,a,s,axes,norm,kind=None,orthogonalize=None):
        a=_array(a);norm=_norm(norm);s=None if s is None else _indices(s,'s');axes=_axes(axes,a.ndim)
        if method.endswith('2'):
            if a.ndim<2:raise ValueError('two-axis transforms require input rank >=2')
            if s is not None and len(s)!=2:raise ValueError('s must contain two lengths')
            if axes is None:axes=(a.ndim-2,a.ndim-1)
            if len(axes)!=2:raise ValueError('axes must contain two indices')
        selected=axes
        if selected is None:
            count=a.ndim if s is None else len(s)
            if count>a.ndim:raise ValueError('too many transform lengths')
            selected=tuple(range(a.ndim-count,a.ndim))
        if len(set(selected))!=len(selected):raise ValueError('axes must be distinct')
        if s is not None and len(s)!=len(selected):raise ValueError('s and axes must have matching lengths')
        if s is not None and any(n<1 for n in s):raise ValueError('transform lengths must be positive')
        short=method.startswith(('rfft','ihfft'));full=method.startswith(('irfft','hfft'))
        if short and a.dtype.kind=='c':raise TypeError(method+' requires real input')
        if (short or full) and not selected:raise ValueError('a half transform requires an axis')
        lengths=list(s) if s is not None else [a.shape[k] for k in selected]
        if full and s is None:lengths[-1]=2*(a.shape[selected[-1]]-1)
        shape=list(a.shape)
        for k,n in zip(selected,lengths):shape[k]=max(0,n)
        if short:shape[selected[-1]]=max(0,lengths[-1]//2+1)
        category='complex' if a.dtype.kind=='c' else 'real'
        options=dict(x_shape=np.asarray(a.shape,dtype=np.int64),y_shape=np.asarray(shape,dtype=np.int64),
                     x=a.reshape(-1,order='F'),n_output=math.prod(shape),
                     s=None if s is None else np.asarray(s,dtype=np.int64),
                     axes=None if axes is None else np.asarray(axes,dtype=np.int64)+1,norm=norm)
        if kind is not None:options.update(type=_index(kind,'type'),orthogonalize=orthogonalize)
        result=self._call('fft_nd_'+category,method+'_'+category,**options)['y']
        return result.reshape(shape,order='F')

    def fft(self,a,n=None,axis=-1,norm=None):return self._one('fft',a,n,axis,norm)
    def ifft(self,a,n=None,axis=-1,norm=None):return self._one('ifft',a,n,axis,norm)
    def rfft(self,a,n=None,axis=-1,norm=None):return self._one('rfft',a,n,axis,norm)
    def irfft(self,a,n=None,axis=-1,norm=None):return self._one('irfft',a,n,axis,norm)
    def hfft(self,a,n=None,axis=-1,norm=None):return self._one('hfft',a,n,axis,norm)
    def ihfft(self,a,n=None,axis=-1,norm=None):return self._one('ihfft',a,n,axis,norm)
    def fftn(self,a,s=None,axes=None,norm=None):return self._many('fftn',a,s,axes,norm)
    def ifftn(self,a,s=None,axes=None,norm=None):return self._many('ifftn',a,s,axes,norm)
    def rfftn(self,a,s=None,axes=None,norm=None):return self._many('rfftn',a,s,axes,norm)
    def irfftn(self,a,s=None,axes=None,norm=None):return self._many('irfftn',a,s,axes,norm)
    def hfftn(self,a,s=None,axes=None,norm=None):return self._many('hfftn',a,s,axes,norm)
    def ihfftn(self,a,s=None,axes=None,norm=None):return self._many('ihfftn',a,s,axes,norm)
    def fft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('fft2',a,s,axes,norm)
    def ifft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('ifft2',a,s,axes,norm)
    def rfft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('rfft2',a,s,axes,norm)
    def irfft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('irfft2',a,s,axes,norm)
    def hfft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('hfft2',a,s,axes,norm)
    def ihfft2(self,a,s=None,axes=(-2,-1),norm=None):return self._many('ihfft2',a,s,axes,norm)
    def dct(self,a,type=2,n=None,axis=-1,norm=None,orthogonalize=None):
        return self._one('dct',a,n,axis,norm,type,orthogonalize)
    def idct(self,a,type=2,n=None,axis=-1,norm=None,orthogonalize=None):
        return self._one('idct',a,n,axis,norm,type,orthogonalize)
    def dst(self,a,type=2,n=None,axis=-1,norm=None,orthogonalize=None):
        return self._one('dst',a,n,axis,norm,type,orthogonalize)
    def idst(self,a,type=2,n=None,axis=-1,norm=None,orthogonalize=None):
        return self._one('idst',a,n,axis,norm,type,orthogonalize)
    def dctn(self,a,type=2,s=None,axes=None,norm=None,orthogonalize=None):
        return self._many('dctn',a,s,axes,norm,type,orthogonalize)
    def idctn(self,a,type=2,s=None,axes=None,norm=None,orthogonalize=None):
        return self._many('idctn',a,s,axes,norm,type,orthogonalize)
    def dstn(self,a,type=2,s=None,axes=None,norm=None,orthogonalize=None):
        return self._many('dstn',a,s,axes,norm,type,orthogonalize)
    def idstn(self,a,type=2,s=None,axes=None,norm=None,orthogonalize=None):
        return self._many('idstn',a,s,axes,norm,type,orthogonalize)

    def _shift(self,a,axes,inverse):
        a=_array(a);category='complex' if a.dtype.kind=='c' else 'real';method='ifftshift' if inverse else 'fftshift'
        if a.ndim==1 and axes is None:return self._call('fft_vectors_'+category,method+'_'+category,x=a)['y']
        if isinstance(axes,(int,np.integer)):axes=(axes,)
        selected=_axes(axes,a.ndim)
        result=self._call('fft_nd_'+category,method+'_nd_'+category,
            x_shape=np.asarray(a.shape,dtype=np.int64),y_shape=np.array(a.shape,dtype=np.int64),
            x=a.reshape(-1,order='F'),n_output=a.size,
            axes=None if selected is None else np.asarray(selected,dtype=np.int64)+1)['y']
        return result.reshape(a.shape,order='F')

    def fftshift(self,x,axes=None):return self._shift(x,axes,False)
    def ifftshift(self,x,axes=None):return self._shift(x,axes,True)
    def fftfreq(self,n,d=None):
        n=_index(n,'n');return self._call('fft_utilities','fftfreq',n=n,d=d,n_output=max(0,n))['y']
    def rfftfreq(self,n,d=None):
        n=_index(n,'n');return self._call('fft_utilities','rfftfreq',n=n,d=d,n_output=n//2+1 if n>0 else 0)['y']
    def next_fast_len(self,target,real=None):
        return self._call('fft_utilities','next_fast_len',target=_index(target,'target'),real=real)['value']
    def prev_fast_len(self,target,real=None):
        return self._call('fft_utilities','prev_fast_len',target=_index(target,'target'),real=real)['value']

    def _hankel(self,method,a,dln,mu,offset,bias,axis):
        a=_array(a)
        if a.dtype.kind=='c':raise TypeError('Hankel input must be real')
        axis=_axis(axis,a.ndim)
        if a.ndim==1:return self._call('fft_hankel',method,a=a,dln=dln,mu=mu,offset=offset,bias=bias)['y']
        result=self._call('fft_hankel',method+'_nd',a_shape=np.asarray(a.shape,dtype=np.int64),
            b_shape=np.array(a.shape,dtype=np.int64),a=a.reshape(-1,order='F'),
            n_output=a.size,dln=dln,mu=mu,offset=offset,bias=bias,axis=axis+1)['b']
        return result.reshape(a.shape,order='F')

    def fht(self,a,dln,mu,offset=None,bias=None,*,axis=-1):
        return self._hankel('fht',a,dln,mu,offset,bias,axis)
    def ifht(self,a,dln,mu,offset=None,bias=None,*,axis=-1):
        return self._hankel('ifht',a,dln,mu,offset,bias,axis)
    def fhtoffset(self,dln,mu,initial=None,bias=None):
        return self._call('fft_hankel','fhtoffset',dln=dln,mu=mu,initial=initial,bias=bias)['value']
    def plan(self,n=None):return FFTPlan(self._groups['fft_plans'],n)
