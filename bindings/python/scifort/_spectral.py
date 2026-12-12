# SPDX-License-Identifier: MIT
"""Native spectral results with Python buffer/layout policy."""
import numpy as np
from ._signal_arrays import axis as resolve_axis

SPECTRAL_GROUPS=('signal_spectral_real','signal_spectral_complex')
MULTIDIM_SPECTRAL_GROUPS=('signal_spectral_nd_real','signal_spectral_nd_complex','signal_timefreq_nd')


def _integer(value,name):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
        raise TypeError(name+' must be an integer')
    return int(value)


def _data(value,name,real=False):
    array=np.asarray(value)
    if array.ndim!=1:raise ValueError(name+' must be one-dimensional')
    if array.dtype.kind not in ('biuf' if real else 'biufc'):raise TypeError(name+' must be numeric')
    return array.astype(np.complex128 if array.dtype.kind=='c' else np.float64,copy=False)


def _boolean(value,name,default):
    if value is None:return default
    if not isinstance(value,(bool,np.bool_)):raise TypeError(name+' must be boolean or None')
    return bool(value)


def _window_options(window,extra):
    names={'window_parameter','window_parameter2','window_coefficients','window_values'}
    unknown=set(extra)-names
    if unknown:raise TypeError('unexpected window options: '+', '.join(sorted(unknown)))
    options={key:extra.get(key) for key in names}
    if isinstance(window,tuple):
        if not window or not isinstance(window[0],str):raise TypeError('window tuple must start with a name')
        name,*parameters=window
        if any(value is not None for value in options.values()):raise ValueError('window tuple conflicts with explicit window options')
        if name in ('general_cosine','general cosine'):
            if len(parameters)!=1:raise ValueError('general_cosine needs one coefficient vector')
            options['window_coefficients']=parameters[0]
        elif name in ('exponential','poisson'):
            if len(parameters)>2:raise ValueError('exponential accepts center and tau')
            options['window_parameter']=parameters[1] if len(parameters)==2 else 1.
            options['window_parameter2']=parameters[0] if parameters else None
        else:
            if len(parameters)>2:raise ValueError('window factory supports at most two scalar parameters')
            for key,value in zip(('window_parameter','window_parameter2'),parameters):options[key]=value
        window=name
    elif window is not None and not isinstance(window,str):
        if options['window_values'] is not None:raise ValueError('window samples supplied twice')
        options['window_values']=window;window=None
    for name in ('window_values','window_coefficients'):
        if options[name] is not None:options[name]=_data(options[name],name,real=True)
    if options['window_values'] is not None and (window is not None or
            options['window_parameter'] is not None or options['window_parameter2'] is not None or
            options['window_coefficients'] is not None):
        raise ValueError('explicit window samples exclude a named window or its parameters')
    options['window']=window
    return options


def _geometry(method,n,complex_input,options):
    for key in ('nperseg','noverlap','nfft'):
        if options.get(key) is not None:
            options[key]=_integer(options[key],key)
            if options[key]<(0 if key=='noverlap' else 1):raise ValueError(key+' is outside its valid range')
    onesided=_boolean(options.get('return_onesided'),'return_onesided',True)
    padded=_boolean(options.get('padded'),'padded',True)
    if n==0:return 0,0
    nfft=options.get('nfft')
    weights=options.get('window_values')
    if method=='periodogram':
        nw=min(n,nfft) if nfft is not None else n
        if weights is not None and len(weights)!=nw:raise ValueError('window must match retained periodogram input')
        noverlap=0
    else:
        if weights is not None:
            nw=len(weights)
            if not 1<=nw<=n:raise ValueError('window length must fit the input')
            if options.get('nperseg') is not None and options['nperseg']!=nw:
                raise ValueError('nperseg must equal the explicit window length')
        else:nw=min(n,options.get('nperseg') or 256)
        noverlap=options.get('noverlap')
        if noverlap is None:noverlap=nw//(8 if method=='spectrogram' else 2)
        if noverlap>=nw:raise ValueError('noverlap must be smaller than nperseg')
    nf=nfft if nfft is not None else nw
    if nf<nw:raise ValueError('nfft must be at least the segment length')
    frequencies=nf if complex_input or not onesided else nf//2+1
    frames=0
    if method in ('stft','spectrogram'):
        edges='none' if method=='spectrogram' else options.get('boundary') or 'zeros'
        left=0 if edges=='none' else nw//2
        hop=nw-noverlap;nall=n+2*left
        append=False if method=='spectrogram' else padded
        frames=max(1,1+(nall-nw+(hop-1 if append else 0))//hop)
    return frequencies,frames


def _prepare_detrend(options):
    detrend=options.get('detrend')
    if callable(detrend):
        def transform(segment):
            work=np.array(segment,copy=True)
            result=detrend(work)
            return work if result is None else result
        options['detrend_callback']=transform;options['detrend']=None
    elif isinstance(detrend,(bool,np.bool_)):
        if detrend:raise ValueError('detrend must be a name, False, callable or None')
        options['detrend']='none'
    elif detrend is not None and not isinstance(detrend,str):
        raise TypeError('detrend must be a name, False, callable or None')


class Spectral:
    """Generated real, complex and mixed spectral estimators."""
    def _configure_spectral(self,groups):
        self._spectral_groups={name:groups[name] for name in SPECTRAL_GROUPS+MULTIDIM_SPECTRAL_GROUPS if name in groups}

    def _estimate(self,method,x,y=None,axis=-1,**options):
        if np.ndim(x)>1 or y is not None and np.ndim(y)>1:
            from ._spectral_nd import estimate
            return estimate(self,method,x,y,axis,options)
        resolve_axis(axis,1)
        x=_data(x,'x');y=None if y is None else _data(y,'y')
        is_complex=x.dtype.kind=='c' or y is not None and y.dtype.kind=='c'
        raw_name=method
        if is_complex:
            if y is None or x.dtype.kind==y.dtype.kind:raw_name+='_complex'
            elif x.dtype.kind=='c':raw_name+='_complex_real'
            else:raw_name+='_real_complex'
        group='signal_spectral_complex' if is_complex else 'signal_spectral_real'
        if group not in self._spectral_groups:raise RuntimeError('spectral interfaces are absent from this library configuration')
        _prepare_detrend(options)
        n=max(x.size,0 if y is None else y.size)
        nf,nt=_geometry(method,n,is_complex,options)
        arguments=dict(options,x=x,f_capacity=nf)
        if y is not None:arguments['y']=y
        if method in ('periodogram','welch','csd','coherence'):arguments['p_capacity']=nf
        else:
            arguments['t_capacity']=nt
            if method=='stft':arguments.update(v_f_capacity=nf,v_t_capacity=nt)
            elif options.get('mode')=='complex':
                arguments.update(p_f_capacity=0,p_t_capacity=0,v_f_capacity=nf,v_t_capacity=nt)
            else:arguments.update(p_f_capacity=nf,p_t_capacity=nt,v_f_capacity=0,v_t_capacity=0)
        result=getattr(self._spectral_groups[group],raw_name)(**arguments)
        if result.status:raise ValueError('native spectral procedure failed: status '+str(result.status))
        out=result.outputs
        frequencies=out['frequencies'][:out['frequencies_used1']].copy()
        if method in ('periodogram','welch','csd','coherence'):
            power=out['power'][:out['power_used1']].copy()
            if power.size!=frequencies.size:raise RuntimeError('native spectrum/frequency sizes disagree')
            return frequencies,power
        times=out['times'][:out['times_used1']].copy()
        field='values' if method=='stft' or options.get('mode')=='complex' else 'power'
        values=out[field][:out[field+'_used1'],:out[field+'_used2']].copy()
        if values.shape!=(frequencies.size,times.size):raise RuntimeError('native time/frequency result shapes disagree')
        return frequencies,times,values

    def periodogram(self,x,fs=None,window=None,nfft=None,detrend=None,return_onesided=None,scaling=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('periodogram',x,axis=axis,fs=fs,nfft=nfft,detrend=detrend,
                              return_onesided=return_onesided,scaling=scaling,**options)

    def welch(self,x,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,detrend=None,
              return_onesided=None,scaling=None,average=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('welch',x,axis=axis,fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,
            detrend=detrend,return_onesided=return_onesided,scaling=scaling,average=average,**options)

    def csd(self,x,y,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,detrend=None,
            return_onesided=None,scaling=None,average=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('csd',x,y,axis=axis,fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,
            detrend=detrend,return_onesided=return_onesided,scaling=scaling,average=average,**options)

    def coherence(self,x,y,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,detrend=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('coherence',x,y,axis=axis,fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,detrend=detrend,**options)

    def stft(self,x,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,detrend=None,
             return_onesided=None,boundary='zeros',padded=None,scaling=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('stft',x,axis=axis,fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,
            detrend=detrend,return_onesided=return_onesided,boundary='none' if boundary is None else boundary,
            padded=padded,scaling=scaling,**options)

    def spectrogram(self,x,fs=None,window=None,nperseg=None,noverlap=None,nfft=None,detrend=None,
                    return_onesided=None,scaling=None,mode=None,*,axis=-1,**window_options):
        options=_window_options(window,window_options)
        return self._estimate('spectrogram',x,axis=axis,fs=fs,nperseg=nperseg,noverlap=noverlap,nfft=nfft,
            detrend=detrend,return_onesided=return_onesided,scaling=scaling,mode=mode,**options)
