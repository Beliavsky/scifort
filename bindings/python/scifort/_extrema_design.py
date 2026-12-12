# SPDX-License-Identifier: MIT
"""Python shape, index and callback conventions for extrema and FIR design."""
import numpy as np
from ._filter_design import _count, _flag, _scalar, _vector
from ._signal_arrays import numeric, axis as resolve_axis

EXTREMA_DESIGN_GROUPS=('signal_relative_extrema','signal_fir2d','signal_remez')


def _predicate(function):
    if not callable(function):raise TypeError('comparator must be callable')
    def decide(a,b):
        value=function(a,b)
        if not isinstance(value,(bool,np.bool_)):
            raise TypeError('comparator must return a boolean scalar')
        return float(value)
    return decide


def _window(value,parameter):
    if isinstance(value,tuple):
        if len(value)!=2 or parameter is not None:
            raise ValueError('use one window parameter, in a tuple or a separate argument')
        value,parameter=value
    return value,parameter


class ExtremaAndDesign:
    """Relative extrema and native two-dimensional/windowed/equiripple FIR design."""
    def _extrema_design_call(self,group,name,**options):
        result=getattr(self._design_groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def _relative_extrema(self,name,x,axis,order,mode,comparator=None,mask=False):
        x=numeric(x,'x')
        if np.iscomplexobj(x):raise TypeError('relative extrema require real values')
        ax=resolve_axis(axis,x.ndim);order=_count(order,'order',minimum=1)
        options=dict(x=x,order=order,mode=mode)
        if comparator is not None:options['comparator']=_predicate(comparator)
        if x.ndim==1 and not mask:
            out=self._extrema_design_call('signal_relative_extrema',name,n_value1=x.size,**options)
            indices=out['value'][:out['value_used1']].astype(np.intp,copy=True)-1
            return (indices,)
        options.update(x_shape=np.array(x.shape,np.intc),mask_shape=np.array(x.shape,np.intc),
                       x=x.reshape(-1,order='F'),axis=ax+1,n_mask=x.size)
        out=self._extrema_design_call('signal_relative_extrema',name+'_mask_into',**options)
        value=out['mask'].reshape(x.shape,order='F').copy()
        return value if mask else np.nonzero(value)

    def argrelmax(self,x,axis=0,order=1,mode='clip'):
        return self._relative_extrema('argrelmax',x,axis,order,mode)

    def argrelmin(self,x,axis=0,order=1,mode='clip'):
        return self._relative_extrema('argrelmin',x,axis,order,mode)

    def argrelextrema(self,x,comparator,axis=0,order=1,mode='clip'):
        if not callable(comparator):raise TypeError('comparator must be callable')
        return self._relative_extrema('argrelextrema',x,axis,order,mode,comparator)

    def argrelmax_mask(self,x,axis=0,order=1,mode='clip'):
        """SciFort extension: return a boolean array with the input shape."""
        return self._relative_extrema('argrelmax',x,axis,order,mode,mask=True)

    def argrelmin_mask(self,x,axis=0,order=1,mode='clip'):
        """SciFort extension: return a boolean array with the input shape."""
        return self._relative_extrema('argrelmin',x,axis,order,mode,mask=True)

    def argrelextrema_mask(self,x,comparator,axis=0,order=1,mode='clip'):
        """SciFort extension: use a pure scalar predicate and return a boolean mask."""
        if not callable(comparator):raise TypeError('comparator must be callable')
        return self._relative_extrema('argrelextrema',x,axis,order,mode,comparator,mask=True)

    def firwin_2d(self,hsize,window,fc,*,window2=None,circular=None,fs=None,pass_zero=None,
                  scale=None,window_parameter=None,window_parameter2=None,fc2=None,fs2=None,
                  pass_zero2=None,scale2=None,ellipse_axes=None,ellipse_angle=None):
        hsize=np.asarray(hsize)
        if hsize.shape!=(2,):raise ValueError('hsize must contain two extents')
        sizes=[_count(v,'hsize',minimum=1,maximum=100000) for v in hsize]
        if sizes[0]*sizes[1]>20000000:raise ValueError('filter exceeds the native element limit')
        window,window_parameter=_window(window,window_parameter)
        window2,window_parameter2=_window(window2,window_parameter2)
        radial=False if circular is None else _flag(circular,'circular')
        scalar=np.ndim(fc)==0
        fc=_scalar(fc,'fc',real=True) if scalar else _vector(fc,'fc',real=True)
        shape=sizes[::-1] if radial else sizes
        out=self._extrema_design_call('signal_fir2d','firwin_2d_scalar' if scalar else 'firwin_2d_vector',
            hsize=np.array(sizes,np.intc),window=window,fc=fc,window2=window2,circular=circular,fs=fs,
            pass_zero=pass_zero,scale=scale,window_parameter=window_parameter,
            window_parameter2=window_parameter2,fc2=None if fc2 is None else _vector(fc2,'fc2',real=True),
            fs2=fs2,pass_zero2=pass_zero2,scale2=scale2,ellipse_axes=ellipse_axes,ellipse_angle=ellipse_angle,
            n_value1=shape[0],n_value2=shape[1])
        return out['value'].copy()

    def remez(self,numtaps,bands,desired,*,weight=None,type='bandpass',maxiter=None,
              grid_density=None,fs=None,return_info=False):
        """Return taps; return_info adds native iteration count and grid ripple."""
        n=_count(numtaps,'numtaps',minimum=2,maximum=2000000)
        out=self._extrema_design_call('signal_remez','remez',numtaps=n,
            bands=_vector(bands,'bands',real=True),desired=_vector(desired,'desired',real=True),
            weight=None if weight is None else _vector(weight,'weight',real=True),filter_type=type,
            maxiter=maxiter,grid_density=grid_density,fs=fs,n_value1=n)
        taps=out['value'].copy()
        return (taps,int(out['iterations']),float(out['ripple'])) if return_info else taps
