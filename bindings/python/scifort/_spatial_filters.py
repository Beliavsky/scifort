# SPDX-License-Identifier: MIT
"""Python dtype conventions for spatial, symmetric-IIR and penalized filters."""
from typing import NamedTuple
import numpy as np
from ._filter_design import _count, _vector
from ._signal_arrays import numeric

SPATIAL_FILTER_GROUPS=('signal_spatial','signal_symiir','signal_whittaker')


class WhittakerResult(NamedTuple):
    x: np.ndarray
    lamb: float


def _typed(value,name,maximum_rank=3):
    value=np.asarray(value)
    if not 1<=value.ndim<=maximum_rank:raise ValueError(name+' has unsupported rank')
    if value.dtype.kind not in 'biufc':raise TypeError(name+' must be numeric')
    if value.dtype.kind in 'biu':
        if value.size and (np.any(value<np.iinfo(np.intc).min) or np.any(value>np.iinfo(np.intc).max)):
            raise ValueError(name+' is outside the native C-int range')
        return value.astype(np.intc,copy=False),'int'
    category='complex' if value.dtype.kind=='c' else 'real'
    return value.astype(np.complex128 if category=='complex' else np.float64,copy=False),category


class SpatialFilters:
    """Zero-padded order filters, reflected FIR filters, IIR and weighted smoothers."""
    def _spatial_filter_call(self,group,name,**options):
        result=getattr(self._design_groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def order_filter(self,x,domain,rank):
        x,category=_typed(x,'x')
        if category=='complex':raise TypeError('order_filter requires real or integer samples')
        domain=np.asarray(domain)
        if domain.ndim!=x.ndim:raise ValueError('domain and x must have the same rank')
        if domain.dtype.kind=='b':domain=domain.astype(np.intc);footprint='logical'
        else:domain,footprint=_typed(domain,'domain')
        if footprint=='complex':raise TypeError('domain must be real, integer or boolean')
        rank=_count(rank,'rank')
        options=dict(x=x,domain=domain,rank=rank)
        options.update({'n_value'+str(i+1):n for i,n in enumerate(x.shape)})
        return self._spatial_filter_call('signal_spatial',
            'order_'+category+'_'+footprint+'_'+str(x.ndim)+'d',**options)['value'].copy()

    def sepfir2d(self,x,hrow,hcol):
        x,category=_typed(x,'x',maximum_rank=2)
        if x.ndim!=2:raise ValueError('x must be a matrix')
        hrow=_vector(hrow,'hrow');hcol=_vector(hcol,'hcol')
        row='complex' if np.iscomplexobj(hrow) else 'real'
        col='complex' if np.iscomplexobj(hcol) else 'real'
        return self._spatial_filter_call('signal_spatial','sep_'+category+'_'+row+'_'+col,
            x=x,hrow=hrow,hcol=hcol,n_value1=x.shape[0],n_value2=x.shape[1])['value'].copy()

    def _symiirorder(self,order,signal,precision,**parameters):
        signal=numeric(signal,'signal',maximum_rank=2)
        category='complex' if np.iscomplexobj(signal) else 'real'
        name='symiirorder'+str(order)+'_'+category+('2d' if signal.ndim==2 else '')
        parameters.update(signal=signal,precision=precision)
        parameters.update({'n_value'+str(i+1):n for i,n in enumerate(signal.shape)})
        return self._spatial_filter_call('signal_symiir',name,**parameters)['value'].copy()

    def symiirorder1(self,signal,c0,z1,precision=None):
        return self._symiirorder(1,signal,precision,c0=c0,z1=z1)

    def symiirorder2(self,signal,r,omega,precision=None):
        return self._symiirorder(2,signal,precision,r=r,omega=omega)

    def whittaker_henderson(self,signal,lamb=None,order=None,weights=None):
        signal=_vector(signal,'signal',real=True)
        if weights is not None:weights=_vector(weights,'weights',real=True)
        result=self._spatial_filter_call('signal_whittaker','whittaker_henderson',
            signal=signal,lamb=lamb,order=order,weights=weights,n_value1=signal.size)
        return WhittakerResult(result['value'][:result['value_used1']].copy(),result['penalty'])
