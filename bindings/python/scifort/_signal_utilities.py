# SPDX-License-Identifier: MIT
"""Python conventions for generated resampling and signal-utility interfaces."""
import numpy as np
from ._signal_arrays import numeric, axis as resolve_axis
from ._spectral import _integer, _window_options
from ._filtering import _copies

UTILITY_GROUPS=('signal_multirate','signal_fourier_rate','signal_analytic',
                'signal_analytic_nd','signal_detrending','signal_polynomial','signal_rate_nd')


def _positive(value,name):
    value=_integer(value,name)
    if not 1<=value<=np.iinfo(np.int32).max:raise ValueError(name+' must be a positive C integer')
    return value


def _vector(value,name):return numeric(value,name,maximum_rank=1).copy()


def _boolean(value,name):
    if value is not None and not isinstance(value,(bool,np.bool_)):
        raise TypeError(name+' must be boolean or None')
    return value


class SignalUtilities:
    """Native signal utilities; Python axes and column-major native transport."""
    def _configure_utilities(self,groups):self._utility_groups=groups

    def _utility_call(self,group,name,**options):
        result=getattr(self._utility_groups[group],name)(**options)
        if result.status:raise ValueError('native signal utility failed: status '+str(result.status))
        return result.outputs

    def _utility_select(self,group,prefix,arrays):
        for name,spec in self._utility_groups[group]._specs.items():
            if not name.startswith(prefix):continue
            if all(spec['metadata'].get(arg,{}).get('category')==
                   ('complex' if np.iscomplexobj(value) else 'real') for arg,value in arrays.items()):
                return name
        raise TypeError('no native overload matches the supplied numeric categories')

    def _utility_nd(self,group,name,x,shape,axis,**options):
        shape=tuple(int(n) for n in shape)
        count=int(np.prod(shape,dtype=object))
        maximum=np.iinfo(np.int32).max
        category=self._utility_groups[group]._specs[name]['metadata']['y']['category']
        if (any(n<0 or n>maximum for n in (*shape,*x.shape)) or
                count>maximum//(2 if category=='complex' else 1) or
                x.size>maximum//(2 if np.iscomplexobj(x) else 1)):
            raise ValueError('output shape exceeds the C integer transport range')
        out=self._utility_call(group,name,x_shape=np.array(x.shape,dtype=np.int32),
            y_shape=np.array(shape,dtype=np.int32),x=x.ravel(order='F'),
            n_y=count,**({'axis':axis+1} if axis is not None else {}),**options)
        out['y']=out['y'].reshape(shape,order='F')
        return out

    def upfirdn(self,h,x,up=1,down=1,axis=-1,mode='constant',cval=0):
        h=_vector(h,'h');x=numeric(x,'x');axis=resolve_axis(axis,x.ndim)
        up=_positive(up,'up');down=_positive(down,'down')
        h,x=_copies(h,x)
        if np.iscomplexobj(cval) and not np.iscomplexobj(x):h,x=_copies(h.astype(complex),x)
        if not h.size or not x.shape[axis]:raise ValueError('kernel and input axis must be nonempty')
        shape=list(x.shape);shape[axis]=((shape[axis]-1)*up+h.size-1)//down+1
        name=self._utility_select('signal_rate_nd','upfirdn_into_',dict(h=h,x=x))
        return self._utility_nd('signal_rate_nd',name,x,shape,axis,
            h=h,up=up,down=down,mode=mode,cval=cval)['y']

    def resample_poly(self,x,up,down,axis=0,window=('kaiser',5.),padtype='constant',cval=None):
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim)
        up=_positive(up,'up');down=_positive(down,'down')
        options={};taps=None
        if isinstance(window,(str,tuple)):
            options=_window_options(window,{})
            options.pop('window_values')
        else:taps=_vector(window,'window')
        if taps is None:x=x.copy()
        else:x,taps=_copies(x,taps)
        if np.iscomplexobj(cval) and not np.iscomplexobj(x):x=x.astype(complex)
        shape=list(x.shape);shape[axis]=(shape[axis]*up+down-1)//down
        name=self._utility_select('signal_rate_nd','poly_into_',
            dict(x=x,taps=np.empty(0) if taps is None else taps))
        return self._utility_nd('signal_rate_nd',name,x,shape,axis,
            up=up,down=down,taps=taps,padtype=padtype,cval=cval,**options)['y']

    def decimate(self,x,q,n=None,ftype=None,axis=-1,zero_phase=None,*,taps=None,sos=None,b=None,a=None):
        """Custom taps/SOS/transfer coefficients are SciFort extensions."""
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim);q=_positive(q,'q')
        if n is not None:n=_integer(n,'n')
        _boolean(zero_phase,'zero_phase')
        if (b is None)!=(a is None):raise ValueError('b and a must be supplied together')
        if sum((taps is not None,sos is not None,b is not None))>1:
            raise ValueError('custom coefficient forms are alternatives')
        if taps is not None:taps=_vector(taps,'taps')
        if sos is not None:
            sos=numeric(sos,'sos',maximum_rank=2)
            if sos.ndim!=2 or sos.shape[1]!=6:raise ValueError('sos must have shape (nsections,6)')
        if b is not None:b=_vector(b,'b');a=_vector(a,'a')
        if taps is not None and np.iscomplexobj(taps):
            raise TypeError('custom decimation FIR taps must be real; use resample_poly for complex taps')
        # The base overload supports real SOS/taps with real or complex transfer coefficients.
        if sos is not None and np.iscomplexobj(sos):
            x,sos=_copies(x,sos)
            prefix='decimate_into_complex_sos';options=dict(sos=sos,zero_phase=zero_phase)
            if n is not None or ftype is not None:raise ValueError('custom SOS excludes n and ftype')
        else:
            x,b,a=_copies(x,b,a);sos=None if sos is None else sos.copy()
            prefix='decimate_into_complex' if np.iscomplexobj(x) else 'decimate_into_real'
            options=dict(n=n,ftype=ftype,zero_phase=zero_phase,taps=taps,sos=sos,b=b,a=a)
        name=prefix
        shape=list(x.shape);shape[axis]=(shape[axis]+q-1)//q
        return self._utility_nd('signal_rate_nd',name,x,shape,axis,q=q,**options)['y']

    def resample(self,x,num,t=None,axis=0,window=None,domain='time',**window_options):
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim);num=_positive(num,'num')
        if domain not in ('time','freq'):raise ValueError('domain must be time or freq')
        if domain=='freq':x=x.astype(complex)
        x=x.copy();options={}
        if callable(window):
            if window_options:raise ValueError('a callable window excludes other window options')
            options['complex_window_function' if np.iscomplexobj(x) else 'window_function']=window
        elif window is not None and not isinstance(window,(str,tuple)):
            weights=_vector(window,'window')
            if np.iscomplexobj(weights) and not np.iscomplexobj(x):
                raise TypeError('the native real-input resampler requires real window weights')
            options['complex_window' if np.iscomplexobj(weights) else 'frequency_window']=weights
            if window_options:raise ValueError('window samples exclude named window options')
        else:
            options=_window_options(window,window_options)
            values=options.pop('window_values')
            if values is not None:options['frequency_window']=values
        times=None if t is None else _vector(t,'t')
        if times is not None and np.iscomplexobj(times):raise TypeError('t must be real')
        suffix='complex' if np.iscomplexobj(x) else 'real'
        if suffix=='complex':options['domain']=domain
        shape=list(x.shape);shape[axis]=num
        out=self._utility_nd('signal_rate_nd','resample_into_'+suffix,x,shape,axis,
            num=num,t=times,n_output_times1=num if times is not None else 0,**options)
        return (out['y'],out['output_times']) if times is not None else out['y']

    def hilbert(self,x,N=None,axis=-1):
        x=numeric(x,'x')
        if np.iscomplexobj(x):raise TypeError('hilbert requires real input')
        x=x.copy();axis=resolve_axis(axis,x.ndim)
        n=x.shape[axis] if N is None else _positive(N,'N')
        shape=list(x.shape);shape[axis]=n
        return self._utility_nd('signal_analytic_nd','hilbert_into',x,shape,axis,n=n)['y']

    def hilbert2(self,x,N=None,*,axes=(-2,-1)):
        """Arbitrary batch axes are a SciFort extension; native Nyquist masking applies."""
        x=numeric(x,'x')
        if np.iscomplexobj(x) or x.ndim<2:raise ValueError('hilbert2 requires a real tensor of rank >= 2')
        axes=tuple(resolve_axis(v,x.ndim,'axes') for v in axes)
        if len(axes)!=2 or len(set(axes))!=2:raise ValueError('axes must contain two distinct indices')
        if N is None:lengths=[x.shape[i] for i in axes]
        elif isinstance(N,(int,np.integer)):lengths=[_positive(N,'N')]*2
        else:
            lengths=[_positive(v,'N') for v in N]
            if len(lengths)!=2:raise ValueError('N must contain two lengths')
        shape=list(x.shape)
        for ax,n in zip(axes,lengths):shape[ax]=n
        return self._utility_nd('signal_analytic_nd','hilbert2_into',x.copy(),shape,None,
            axes=np.array(axes,dtype=np.int32)+1,n=np.array(lengths,dtype=np.int32))['y']

    def detrend(self,data,axis=-1,type='linear',bp=0,overwrite_data=False):
        """Breakpoints are zero based here; overwrite_data is accepted as a copy hint."""
        _boolean(overwrite_data,'overwrite_data')
        x=numeric(data,'data',maximum_rank=3).copy();axis=resolve_axis(axis,x.ndim)
        kind={'l':'linear','c':'constant'}.get(type,type)
        breaks=np.atleast_1d(bp)
        if breaks.ndim!=1 or breaks.dtype.kind not in 'iu':raise TypeError('bp must contain integers')
        if breaks.size and (np.any(breaks<0) or np.any(breaks>np.iinfo(np.int32).max-1)):
            raise ValueError('breakpoints exceed native indexing range')
        name='detrend_'+('complex' if np.iscomplexobj(x) else 'real')+'_'+str(x.ndim)+'d'
        options=dict(kind=kind,breaks=breaks.astype(np.int32)+1)
        if x.ndim>1:options['axis']=axis+1
        dims={'n_values'+str(i+1):n for i,n in enumerate(x.shape)}
        return self._utility_call('signal_detrending',name,x=x,**dims,**options)['values']

    def savgol_coeffs(self,window_length,polyorder,deriv=0,delta=1.,pos=None,use='conv'):
        window_length=_positive(window_length,'window_length');polyorder=_integer(polyorder,'polyorder')
        if pos is not None:pos=_integer(pos,'pos')+1
        return self._utility_call('signal_polynomial','savgol_coeffs',window_length=window_length,
            polyorder=polyorder,deriv=_integer(deriv,'deriv'),delta=delta,pos=pos,use=use,
            n_values1=window_length)['values']

    def savgol_filter(self,x,window_length,polyorder,deriv=0,delta=1.,axis=-1,mode='interp',cval=0.):
        x=numeric(x,'x').copy();axis=resolve_axis(axis,x.ndim)
        if np.iscomplexobj(cval) and not np.iscomplexobj(x):x=x.astype(complex)
        suffix='complex' if np.iscomplexobj(x) else 'real'
        return self._utility_nd('signal_polynomial','savgol_filter_nd_'+suffix,x,x.shape,axis,
            window_length=_positive(window_length,'window_length'),polyorder=_integer(polyorder,'polyorder'),
            deriv=_integer(deriv,'deriv'),delta=delta,mode=mode,cval=cval)['y']

    def savgol_irregular(self,x,y,window_length,polyorder,deriv=0,*,weights=None,query=None):
        """SciFort extension: weighted local-polynomial fits at irregular times."""
        x=_vector(x,'x');y=_vector(y,'y')
        if np.iscomplexobj(x):raise TypeError('observation times must be real')
        weights=None if weights is None else _vector(weights,'weights')
        query=None if query is None else _vector(query,'query')
        if any(np.iscomplexobj(v) for v in (weights,query) if v is not None):
            raise TypeError('weights and query times must be real')
        return self._utility_call('signal_polynomial',
            'savgol_irregular_'+('complex' if np.iscomplexobj(y) else 'real'),x=x,y=y,
            window_length=_positive(window_length,'window_length'),polyorder=_integer(polyorder,'polyorder'),
            deriv=_integer(deriv,'deriv'),weights=weights,query=query,
            n_values1=len(x) if query is None else len(query))['values']
