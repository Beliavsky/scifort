# SPDX-License-Identifier: MIT
"""Python overload, shape and coordinate conventions for native signal splines."""
import numpy as np
from ._filter_design import _scalar, _vector
from ._signal_arrays import numeric

SIGNAL_SPLINE_GROUPS=('signal_spline','signal_spline2d','signal_spline2d_eval')


def _matrix(value,name):
    result=numeric(value,name,maximum_rank=2)
    if result.ndim!=2:raise ValueError(name+' must be a matrix')
    return result


def _points(value,name):
    value=np.asarray(value)
    if value.dtype.kind not in 'biuf':raise TypeError(name+' must be real numeric coordinates')
    if value.ndim>15:raise ValueError(name+' must have rank at most fifteen')
    return value.astype(np.float64,copy=False)


def _category(value):return 'complex' if np.iscomplexobj(value) else 'real'


class SignalSplines:
    """Cardinal splines with physical 1D coordinates and zero-based 2D coordinates."""
    def _signal_spline_call(self,group,name,**options):
        result=getattr(self._design_groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs['value']

    def _spline_coeff1d(self,prefix,signal,lamb):
        signal=_vector(signal,'signal')
        return self._signal_spline_call('signal_spline',prefix+'_coeff_'+_category(signal),
            signal=signal,lamb=lamb,n_value1=signal.size).copy()

    def cspline1d(self,signal,lamb=None):return self._spline_coeff1d('cubic',signal,lamb)
    def qspline1d(self,signal,lamb=None):return self._spline_coeff1d('quadratic',signal,lamb)

    def _spline_eval1d(self,prefix,cj,newx,dx,x0):
        cj=_vector(cj,'cj');points=_points(newx,'newx');shape=points.shape
        name=prefix+'_eval_'+_category(cj);options=dict(cj=cj,dx=dx,x0=x0)
        if points.ndim==0:name+='_scalar';options['newx']=float(points)
        else:options.update(newx=points.reshape(-1,order='F').copy(),n_value1=points.size)
        value=self._signal_spline_call('signal_spline',name,**options)
        return value if points.ndim==0 else value.reshape(shape,order='F').copy()

    def cspline1d_eval(self,cj,newx,dx=None,x0=None):
        return self._spline_eval1d('cubic',cj,newx,dx,x0)

    def qspline1d_eval(self,cj,newx,dx=None,x0=None):
        return self._spline_eval1d('quadratic',cj,newx,dx,x0)

    def _spline_coeff2d(self,prefix,signal,**options):
        signal=_matrix(signal,'signal')
        return self._signal_spline_call('signal_spline2d',prefix+'_'+_category(signal),
            signal=signal,n_value1=signal.shape[0],n_value2=signal.shape[1],**options).copy()

    def cspline2d(self,signal,lamb=None,precision=None):
        return self._spline_coeff2d('cspline2d',signal,lamb=lamb,precision=precision)

    def qspline2d(self,signal,lamb=None,precision=None):
        return self._spline_coeff2d('qspline2d',signal,lamb=lamb,precision=precision)

    def spline_filter(self,signal,lmbda=None):
        return self._spline_coeff2d('spline_filter',signal,lmbda=lmbda)

    def _spline_eval2d(self,prefix,coeff,rows,cols,grid=False):
        coeff=_matrix(coeff,'coeff');rows=_points(rows,'rows');cols=_points(cols,'cols')
        options=dict(coeff=coeff);category=_category(coeff)
        if grid:
            if rows.ndim!=1 or cols.ndim!=1:raise ValueError('grid coordinates must be vectors')
            shape=(rows.size,cols.size);name=prefix+'_grid_'+category+'_matrix'
        else:
            rows,cols=np.broadcast_arrays(rows,cols);shape=rows.shape
            mode='scalar' if rows.ndim==0 else 'vector' if rows.ndim!=2 else 'matrix'
            name=prefix+'_eval_'+category+'_'+mode
        if not grid and rows.ndim==0:
            options.update(rows=float(rows)+1.,cols=float(cols)+1.)
        else:
            if not grid and rows.ndim>2:
                rows=rows.reshape(-1,order='F');cols=cols.reshape(-1,order='F')
            # Native coordinate buffers use one-based positions. Independent
            # copies also preserve the C ABI's no-overlap input contract.
            options.update(rows=np.array(rows+1.,order='F',copy=True),
                           cols=np.array(cols+1.,order='F',copy=True))
            extents=shape if grid or len(shape)<=2 else (int(np.prod(shape,dtype=object)),)
            options.update({'n_value'+str(i+1):n for i,n in enumerate(extents)})
        value=self._signal_spline_call('signal_spline2d_eval',name,**options)
        return value if not shape else value.reshape(shape,order='F').copy()

    def cspline2d_eval(self,coeff,rows,cols):return self._spline_eval2d('c',coeff,rows,cols)
    def qspline2d_eval(self,coeff,rows,cols):return self._spline_eval2d('q',coeff,rows,cols)
    def cspline2d_grid(self,coeff,rows,cols):return self._spline_eval2d('c',coeff,rows,cols,True)
    def qspline2d_grid(self,coeff,rows,cols):return self._spline_eval2d('q',coeff,rows,cols,True)

    def _symmetric_iir(self,name,signal,**options):
        signal=_vector(signal,'signal').astype(np.complex128,copy=False)
        options={n:_scalar(v,n,real=True) for n,v in options.items()}
        return self._signal_spline_call('signal_spline2d',name,signal=signal,
            n_value1=signal.size,**options).copy()

    def symmetric_iir1(self,signal,r,gain,eps):
        return self._symmetric_iir('symmetric_iir1',signal,r=r,gain=gain,eps=eps)

    def symmetric_iir2(self,signal,r,omega,eps):
        return self._symmetric_iir('symmetric_iir2',signal,r=r,omega=omega,eps=eps)
