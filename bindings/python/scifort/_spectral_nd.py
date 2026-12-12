# SPDX-License-Identifier: MIT
"""Array layout and dtype dispatch for generated multidimensional spectra."""
import math
import numpy as np
from ._signal_arrays import numeric,axis as resolve_axis
from ._spectral import _geometry,_prepare_detrend


def estimate(api,method,x,y,axis,options):
    time_frequency=method in ('stft','spectrogram')
    x=numeric(x,'x',14 if time_frequency else 15)
    y=None if y is None else numeric(y,'y')
    a=resolve_axis(axis,x.ndim)
    if y is not None:
        if y.ndim!=x.ndim:raise ValueError('paired signals must have the same rank')
        if any(x.shape[j]!=y.shape[j] for j in range(x.ndim) if j!=a):
            raise ValueError('paired signals must agree outside the signal axis')
    if any(n==0 for n in x.shape) or y is not None and any(n==0 for n in y.shape):
        raise ValueError('native multidimensional spectra require positive extents')
    xc=x.dtype.kind=='c';yc=y is not None and y.dtype.kind=='c'
    complex_input=xc or yc
    if time_frequency:
        group='signal_timefreq_nd'
        suffix=('c' if xc else 'r')+('c' if options.get('mode')=='complex' else 'r')
        name=method+('_complex' if xc else '_real') if method=='stft' else method+'_'+suffix
    else:
        group='signal_spectral_nd_complex' if complex_input else 'signal_spectral_nd_real'
        suffix=('c' if xc else 'r')+('c' if yc else 'r')
        name=method+'_'+suffix if y is not None else method+('_complex' if xc else '_real')
    if group not in api._spectral_groups:
        raise RuntimeError('multidimensional spectral interfaces are absent from this library configuration')
    _prepare_detrend(options)
    n=max(x.shape[a],0 if y is None else y.shape[a])
    nf,nt=_geometry(method,n,complex_input,options)
    shape=list(x.shape);shape[a]=nf
    if time_frequency:shape.append(nt)
    arguments=dict(options,x=x.reshape(-1,order='F'),x_shape=list(x.shape),
        result_shape=shape,n_result=math.prod(shape),n_frequencies=nf,axis=a+1)
    if y is not None:arguments.update(y=y.reshape(-1,order='F'),y_shape=list(y.shape))
    if time_frequency:arguments['n_times']=nt
    result=getattr(api._spectral_groups[group],name)(**arguments)
    if result.status:raise ValueError('native multidimensional spectral procedure failed: status '+str(result.status))
    out=result.outputs
    values=out['result'].reshape(shape,order='F').copy()
    frequencies=out['frequencies'].copy()
    if time_frequency:return frequencies,out['times'].copy(),values
    return frequencies,values
