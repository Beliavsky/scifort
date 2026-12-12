# SPDX-License-Identifier: MIT
"""Python sizing, axes and warning policy for generated inverse transforms."""
import math
import warnings
import numpy as np
from ._signal_arrays import numeric,axis as resolve_axis
from ._spectral import _integer,_boolean,_window_options

INVERSE_STFT_GROUPS=('signal_inverse_stft','signal_overlap_checks','signal_inverse_stft_nd')


def _length(nf,nt,onesided,boundary,options):
    for name in ('nperseg','noverlap','nfft'):
        if options.get(name) is not None:
            options[name]=_integer(options[name],name)
            if options[name]<(0 if name=='noverlap' else 1):raise ValueError(name+' is outside its valid range')
    default_fft=max(1,2*(nf-1)) if onesided else nf
    nw=options.get('nperseg') or default_fft
    nfft=options.get('nfft')
    if nfft is None:nfft=nw if onesided and nw==default_fft+1 else default_fft
    if nfft<nw or nf!=(nfft//2+1 if onesided else nfft):
        raise ValueError('transform frequency count disagrees with nperseg/nfft')
    overlap=options.get('noverlap')
    if overlap is None:overlap=nw//2
    if overlap>=nw:raise ValueError('noverlap must be smaller than nperseg')
    if options.get('window_values') is not None and len(options['window_values'])!=nw:
        raise ValueError('synthesis window must match the selected nperseg')
    return nw+(nt-1)*(nw-overlap)-(2*(nw//2) if boundary else 0)


class InverseSTFT:
    """Generated inverse transforms and overlap checks with NumPy axis conventions."""
    def _configure_inverse(self,groups):
        self._inverse_groups={n:groups[n] for n in INVERSE_STFT_GROUPS if n in groups}

    def _inverse_group(self,name):
        if name not in self._inverse_groups:
            raise RuntimeError('inverse/overlap interfaces are absent from this library configuration')
        return self._inverse_groups[name]

    def istft(self,zxx,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,
              input_onesided=True,boundary=None,time_axis=-1,freq_axis=-2,scaling=None,
              *,complex_output=None,**window_options):
        data=numeric(zxx,'zxx')
        if data.ndim<2:raise ValueError('zxx must have at least two axes')
        if any(n==0 for n in data.shape):raise ValueError('native inverse transforms require positive extents')
        fa=resolve_axis(freq_axis,data.ndim,'freq_axis');ta=resolve_axis(time_axis,data.ndim,'time_axis')
        if fa==ta:raise ValueError('frequency and time axes must be distinct')
        if complex_output is None:
            onesided=_boolean(input_onesided,'input_onesided',True);complex_output=not onesided
        else:
            complex_output=_boolean(complex_output,'complex_output',False)
            onesided=_boolean(input_onesided,'input_onesided',not complex_output)
        if not complex_output and not onesided:raise ValueError('real output requires one-sided input')
        edges=_boolean(boundary,'boundary',True)
        options=_window_options(window,window_options)
        options.update(fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,
                       input_onesided=input_onesided,boundary=boundary,scaling=scaling)
        count=_length(data.shape[fa],data.shape[ta],onesided,edges,options)
        suffix='complex' if complex_output else 'real'
        data=data.astype(np.complex128,copy=False)
        if data.ndim==2:
            group=self._inverse_group('signal_inverse_stft')
            canonical=np.moveaxis(data,(fa,ta),(0,1))
            result=getattr(group,'istft_'+suffix)(canonical,n_samples=count,n_times=count,**options)
            field='samples';shape=(count,)
        else:
            group=self._inverse_group('signal_inverse_stft_nd')
            shape=list(data.shape);shape.pop(ta);shape[fa-(fa>ta)]=count
            result=getattr(group,'istft_into_'+suffix)(zxx_shape=list(data.shape),result_shape=shape,
                zxx=data.reshape(-1,order='F'),time_axis=ta+1,freq_axis=fa+1,
                n_result=math.prod(shape),n_times=count,**options)
            field='result'
        if result.status:raise ValueError('native inverse STFT failed: status '+str(result.status))
        out=result.outputs
        if out.get('native_status',0)==2:
            warnings.warn('Native inverse STFT encountered incomplete overlap normalization',
                          RuntimeWarning,stacklevel=2)
        return out['times'].copy(),out[field].reshape(shape,order='F').copy()

    def _overlap(self,method,window,nperseg,noverlap,tol,window_options):
        options=_window_options(window,window_options)
        nperseg=_integer(nperseg,'nperseg');noverlap=_integer(noverlap,'noverlap')
        raw=self._inverse_group('signal_overlap_checks')
        if options['window_values'] is not None:
            result=getattr(raw,method+'_values')(options['window_values'],nperseg,noverlap,tol=tol)
        else:
            if options['window'] is None:raise TypeError('window must be a name, tuple or sample vector')
            result=getattr(raw,method+'_named')(options['window'],nperseg,noverlap,tol=tol,
                window_parameter=options['window_parameter'],window_parameter2=options['window_parameter2'],
                window_coefficients=options['window_coefficients'])
        if result.status:raise ValueError('native overlap check failed: status '+str(result.status))
        return bool(result.outputs['valid'])

    def check_cola(self,window,nperseg,noverlap,tol=None,**window_options):
        return self._overlap('check_cola',window,nperseg,noverlap,tol,window_options)

    def check_nola(self,window,nperseg,noverlap,tol=None,**window_options):
        return self._overlap('check_nola',window,nperseg,noverlap,tol,window_options)

    check_COLA=check_cola
    check_NOLA=check_nola
