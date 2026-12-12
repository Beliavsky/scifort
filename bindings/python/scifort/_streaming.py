# SPDX-License-Identifier: MIT
"""Owned streaming transforms; buffer and layout policy lives in Python."""
from threading import RLock
import warnings
import numpy as np
from ._signal_arrays import numeric, axis as resolve_axis
from ._spectral import _integer, _boolean

STREAM_GROUPS=('signal_forward_stream','signal_inverse_stream',
               'signal_forward_stream_multi','signal_inverse_stream_multi')


class _Stream:
    def __init__(self,raw,options,*,nchannels,axis,inverse,complex_data,power=False):
        self._raw=raw
        self._multi=nchannels is not None
        self._channels=_integer(nchannels,'nchannels') if self._multi else 1
        if self._channels<1:raise ValueError('nchannels must be positive')
        self._axis=resolve_axis(axis,2 if self._multi else 1)
        self._inverse=inverse
        self._complex=complex_data
        self._power=power
        self._lock=RLock()
        self._capacities={}
        self._handle=None
        created=raw.create()
        if created.status:raise RuntimeError('stream allocation failed: '+str(created.status))
        self._handle=created.outputs['handle']
        try:
            if self._multi:options['nchannels']=self._channels
            self._call('initialize_spectrogram' if power else 'initialize',**options)
            if not inverse:
                self._frequencies=self._call('frequency_grid',fields={'frequencies':1})['frequencies']
        except BaseException:
            self.close()
            raise

    @property
    def closed(self):
        """Whether the owning native allocation has been released."""
        return self._handle is None or self._handle.closed

    def close(self):
        """Release the stream; repeated close calls are harmless."""
        with self._lock:
            if self._handle is not None:self._handle.close()

    def __enter__(self):
        if self.closed:raise ValueError('stream is closed')
        return self

    def __exit__(self,*exception):self.close()

    def _call(self,name,fields=None,**options):
        # A failed capacity check discards the generated bridge's trial state.
        # Retrying identical input therefore consumes it exactly once.
        with self._lock:
            if self.closed:raise ValueError('stream is closed')
            fields=fields or {}
            capacities=self._capacities.setdefault(name,{
                field+'_capacity'+str(i):0 for field,rank in fields.items()
                for i in range(1,rank+1)})
            for attempt in range(2):
                result=getattr(self._raw,name)(state=self._handle,**options,**capacities)
                required={field+'_capacity'+str(i):int(result.outputs[field+'_used'+str(i)])
                          for field,rank in fields.items() for i in range(1,rank+1)}
                if result.status==9 and attempt==0 and any(
                        required[key]>capacities[key] for key in required):
                    capacities.update({key:max(value,capacities[key]) for key,value in required.items()})
                    continue
                if result.status:raise ValueError('native stream '+name+' failed: status '+str(result.status))
                outputs={field:result.outputs[field][tuple(
                    slice(int(result.outputs[field+'_used'+str(i)])) for i in range(1,rank+1))].copy()
                    for field,rank in fields.items()}
                if result.outputs.get('native_status',0)==2:
                    warnings.warn('inverse stream has incomplete overlap normalization',RuntimeWarning,stacklevel=3)
                return outputs

    def _data(self,value,name):
        data=numeric(value,name,2 if self._multi else 1)
        if data.ndim!=(2 if self._multi else 1):raise ValueError(name+' has the wrong rank')
        if self._multi:
            data=np.moveaxis(data,self._axis,0)
            if data.shape[1]!=self._channels:raise ValueError(name+' has the wrong channel count')
        if not self._inverse and not self._complex and np.iscomplexobj(data):
            raise TypeError('real stream requires real chunks; select input_complex=True')
        return data


class ForwardStream(_Stream):
    """Incremental STFT or PSD spectrogram with a fixed analysis configuration.

    push(chunk) and finish() return (times, values). Frequencies are available
    separately. With nchannels, axis selects samples in each rank-two chunk;
    output replaces that axis with frequency and appends frame as the last axis.
    Empty chunks are permitted. Finish flushes once; close releases ownership.
    """
    @property
    def frequencies(self):return self._frequencies.copy()

    def _result(self,name,**options):
        field='power' if self._power else 'values'
        out=self._call(name,fields={field:3 if self._multi else 2,'times':1},**options)
        values=out[field]
        if values.size==0:
            values=np.empty((len(self._frequencies),self._channels,0) if self._multi
                            else (len(self._frequencies),0),dtype=values.dtype)
        if self._multi:values=np.moveaxis(values,0,self._axis)
        return out['times'],values

    def push(self,chunk):
        name=('spectrogram_' if self._power else '')+('push_complex' if self._complex else 'push_real')
        return self._result(name,x=self._data(chunk,'chunk'))

    def finish(self):
        return self._result('spectrogram_finish' if self._power else 'finish')


class InverseStream(_Stream):
    """Incremental inverse STFT; push accepts one frequency frame.

    push(frame) and finish() return (times, samples). With nchannels, axis
    selects frequency in each rank-two frame and samples in returned chunks.
    Native completion code 2 emits a RuntimeWarning while retaining the data.
    """
    def _result(self,name,**options):
        out=self._call(name,fields={'samples':2 if self._multi else 1,'times':1},**options)
        values=out['samples']
        if self._multi:values=np.moveaxis(values,0,self._axis)
        return out['times'],values

    def push(self,frame):
        return self._result('push_complex' if self._complex else 'push_real',frame=self._data(frame,'frame'))

    def finish(self):return self._result('finish_complex' if self._complex else 'finish_real')


class Streaming:
    def _configure_streaming(self,groups):self._stream_groups=groups

    def _forward_stream(self,nperseg,*,nchannels=None,axis=-1,input_complex=False,power=False,**options):
        complex_data=_boolean(input_complex,'input_complex',False)
        group='signal_forward_stream'+('_multi' if nchannels is not None else '')
        options.update(nperseg=_integer(nperseg,'nperseg'),input_complex=complex_data)
        window=options.get('window')
        if window is not None and not isinstance(window,str):
            if 'window_values' in options:raise ValueError('window conflicts with window_values')
            if isinstance(window,tuple):
                raise TypeError('use get_window to create parameterized window samples')
            options.pop('window');options['window_values']=window
        return ForwardStream(self._stream_groups[group],options,nchannels=nchannels,axis=axis,
                             inverse=False,complex_data=complex_data,power=power)

    def stft_stream(self,nperseg,*,nchannels=None,axis=-1,input_complex=False,**options):
        """Create an owned STFT stream; nperseg is required before receiving data."""
        return self._forward_stream(nperseg,nchannels=nchannels,axis=axis,
                                    input_complex=input_complex,**options)

    def spectrogram_stream(self,nperseg,*,nchannels=None,axis=-1,input_complex=False,**options):
        """Create an owned PSD stream; omitted window uses native Tukey alpha 0.25."""
        return self._forward_stream(nperseg,nchannels=nchannels,axis=axis,
                                    input_complex=input_complex,power=True,**options)

    def istft_stream(self,nfreq,*,nchannels=None,axis=-1,input_onesided=True,complex_output=None,**options):
        """Create an inverse stream with fixed positive input frequency count.

        Complex output defaults to the inverse of input_onesided. Named or
        explicit window_values use the same native synthesis rules as istft.
        """
        onesided=_boolean(input_onesided,'input_onesided',True)
        complex_data=_boolean(complex_output,'complex_output',not onesided)
        if not onesided and not complex_data:raise ValueError('two-sided input requires complex output')
        group='signal_inverse_stream'+('_multi' if nchannels is not None else '')
        options.update(nfreq=_integer(nfreq,'nfreq'),input_onesided=onesided)
        window=options.get('window')
        if window is not None and not isinstance(window,str):
            if 'window_values' in options:raise ValueError('window conflicts with window_values')
            if isinstance(window,tuple):raise TypeError('use get_window to create parameterized window samples')
            options.pop('window');options['window_values']=window
        return InverseStream(self._stream_groups[group],options,nchannels=nchannels,axis=axis,
                             inverse=True,complex_data=complex_data)
