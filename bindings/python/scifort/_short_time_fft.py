# SPDX-License-Identifier: MIT
"""Python ownership and sizing for the generated native ShortTimeFFT methods."""
from threading import RLock
import numpy as np
from ._signal_arrays import numeric
from ._spectral import _integer

SHORT_TIME_FFT_GROUPS=('signal_short_time_fft',)


def _vector(value,name):
    result=numeric(value,name,1)
    return result


class ShortTimeFFT:
    """Owned one-dimensional centered STFT configuration.

    Use the factories on api.signal. Coordinate/sample indices are zero-based.
    Transform methods return arrays; the raw generated group also returns axes,
    first-slice metadata and integer statuses. Use close or a context manager.
    """
    def __init__(self,raw,method,options,nw):
        self._raw=raw
        self._lock=RLock()
        self._handle=None
        self._nw=nw
        self._hop=_integer(options['hop'],'hop')
        if options.get('fft_mode') is not None and not isinstance(options['fft_mode'],str):
            raise TypeError('fft_mode must be a native mode name or None')
        self._complex_output=options.get('fft_mode') in ('twosided','centered')
        created=raw.create()
        if created.status:raise RuntimeError('ShortTimeFFT allocation failed: '+str(created.status))
        self._handle=created.outputs['handle']
        try:
            self._call(method,**options)
            self._p_min=self.p_range(nw)[0]
        except BaseException:
            self.close()
            raise

    @property
    def closed(self):return self._handle is None or self._handle.closed

    def close(self):
        """Release native ownership; repeated close calls are harmless."""
        with self._lock:
            if self._handle is not None:self._handle.close()

    def __enter__(self):
        if self.closed:raise ValueError('ShortTimeFFT is closed')
        return self

    def __exit__(self,*exception):self.close()

    def __copy__(self):raise TypeError('ShortTimeFFT ownership cannot be copied')

    def __deepcopy__(self,memo):return self.__copy__()

    def __reduce_ex__(self,protocol):raise TypeError('ShortTimeFFT ownership cannot be pickled')

    def _call(self,method,**options):
        with self._lock:
            if self.closed:raise ValueError('ShortTimeFFT is closed')
            result=getattr(self._raw,method)(plan=self._handle,**options)
            if result.status:raise ValueError('native ShortTimeFFT '+method+' failed: status '+str(result.status))
            return result.outputs

    def _value(self,method,**options):return self._call(method,**options)['value']

    @property
    def p_min(self):return self._p_min

    @property
    def f_pts(self):return int(self._value('frequency_count'))

    @property
    def f(self):
        with self._lock:return self._value('frequency_points',value_capacity1=self.f_pts)

    @property
    def delta_t(self):return float(self._value('delta_t'))

    @property
    def delta_f(self):return float(self._value('delta_f'))

    @property
    def invertible(self):return bool(self._value('invertible'))

    @property
    def k_min(self):return int(self._value('k_min'))

    @property
    def lower_border_end(self):return tuple(int(v) for v in self._value('lower_border_end'))

    def p_max(self,n):return int(self._value('p_max',n=_integer(n,'n')))

    def p_num(self,n):return int(self._value('p_num',n=_integer(n,'n')))

    def k_max(self,n):return int(self._value('k_max',n=_integer(n,'n')))

    def upper_border_begin(self,n):
        return tuple(int(v) for v in self._value('upper_border_begin',n=_integer(n,'n')))

    def nearest_k_p(self,k,left=None):return int(self._value('nearest_k_p',k=_integer(k,'k'),left=left))

    def p_range(self,n,p0=None,p1=None):
        out=self._call('p_range',n=_integer(n,'n'),p0=p0,p1=p1)
        return int(out['first']),int(out['last'])

    def t(self,n,p0=None,p1=None,k_offset=None):
        with self._lock:
            first,last=self.p_range(n,p0,p1)
            return self._value('time_points',n=_integer(n,'n'),p0=p0,p1=p1,
                               k_offset=k_offset,value_capacity1=last-first)

    def extent(self,n,axes_seq=None,center_bins=None):
        return tuple(float(v) for v in self._call('extent',n=_integer(n,'n'),
            axes_seq=axes_seq,center_bins=center_bins)['bounds'])

    def _transform(self,kind,x,*,p0=None,p1=None,k_offset=None,padding=None,detrend=None):
        data=_vector(x,'x')
        with self._lock:
            first,last=self.p_range(data.size,p0,p1)
            nf=self.f_pts;nt=last-first
            method=kind+('_complex' if np.iscomplexobj(data) else '_real')
            options=dict(x=data,p0=p0,p1=p1,padding=padding,
                         frequencies_capacity1=nf,times_capacity1=nt)
            field='power' if kind=='spectrogram' else 'values'
            options.update({field+'_capacity1':nf,field+'_capacity2':nt})
            if kind!='spectrogram':options['k_offset']=k_offset
            if kind.startswith('stft_detrend'):options['detrend']=detrend
            # Size once before entering foreign callbacks. Their side effects
            # must not be repeated by an implicit capacity-query invocation.
            return self._call(method,**options)[field]

    def stft(self,x,*,p0=None,p1=None,k_offset=None,padding=None):
        return self._transform('stft',x,p0=p0,p1=p1,k_offset=k_offset,padding=padding)

    def stft_detrend(self,x,detrend,*,p0=None,p1=None,k_offset=None,padding=None):
        """Use a built-in trend name or a synchronous segment-to-segment callable.

        A callable receives a read-only independent slice and returns its
        transformed samples. The native plan is snapshotted before callbacks.
        """
        return self._transform('stft_detrend_callable' if callable(detrend) else 'stft_detrend',x,
            p0=p0,p1=p1,k_offset=k_offset,padding=padding,detrend='none' if detrend is None else detrend)

    def spectrogram(self,x,y=None,*,p0=None,p1=None,padding=None):
        if y is None:return self._transform('spectrogram',x,p0=p0,p1=p1,padding=padding)
        # Python accepts shared input views; the C ABI requires disjoint buffers.
        a=_vector(x,'x').copy();b=_vector(y,'y').copy()
        if a.size!=b.size:raise ValueError('cross-spectrogram inputs must have equal lengths')
        with self._lock:
            first,last=self.p_range(a.size,p0,p1);nf=self.f_pts
            ca,cb=np.iscomplexobj(a),np.iscomplexobj(b)
            suffix=('complex' if ca else 'real') if ca==cb else ('complex_real' if ca else 'real_complex')
            return self._call('cross_spectrogram_'+suffix,x=a,y=b,p0=p0,p1=p1,padding=padding,
                              values_capacity1=nf,values_capacity2=last-first)['values']

    def istft(self,s,*,k0=None,k1=None,p0=None):
        coefficients=numeric(s,'s',2)
        if coefficients.ndim!=2:raise ValueError('s must be a frequency-by-slice matrix')
        coefficients=coefficients.astype(np.complex128,copy=False)
        start=0 if k0 is None else _integer(k0,'k0')
        first=self._p_min if p0 is None else _integer(p0,'p0')
        finish=((first+coefficients.shape[1]-1)*self._hop+self._nw-self._nw//2
                if k1 is None else _integer(k1,'k1'))
        return self._call('istft_complex' if self._complex_output else 'istft_real',s=coefficients,
                          k0=k0,k1=k1,p0=p0,x_capacity1=max(0,finish-start))['x']


class ShortTimeTransforms:
    def _configure_short_time_fft(self,groups):self._short_time_groups=groups

    def _short_time_factory(self,method,options,nw):
        return ShortTimeFFT(self._short_time_groups['signal_short_time_fft'],method,options,nw)

    def short_time_fft(self,window,hop,fs,**options):
        """Create a plan from real or complex analysis-window samples."""
        values=_vector(window,'window')
        if np.iscomplexobj(options.get('dual_window')):
            values=values.astype(np.complex128,copy=False)
        return self._short_time_factory('initialize_complex' if np.iscomplexobj(values) else 'initialize_real',
            dict(options,window=values,hop=hop,fs=fs),values.size)

    def short_time_fft_from_window(self,name,nperseg,hop,fs,**options):
        """Create a plan with the native named-window factory."""
        nw=_integer(nperseg,'nperseg')
        return self._short_time_factory('initialize_window',dict(options,name=name,nperseg=nw,hop=hop,fs=fs),nw)

    def short_time_fft_from_dual(self,dual_window,hop,fs,**options):
        """Create a plan from real or complex synthesis-window samples."""
        values=_vector(dual_window,'dual_window')
        return self._short_time_factory('initialize_from_dual_complex' if np.iscomplexobj(values)
            else 'initialize_from_dual_real',dict(options,dual_window=values,hop=hop,fs=fs),values.size)

    def short_time_fft_equal_dual(self,desired_window,hop,fs,**options):
        """Create a native tight-window plan with equal analysis and dual windows."""
        values=_vector(desired_window,'desired_window')
        return self._short_time_factory('equal_dual_complex' if np.iscomplexobj(values) else 'equal_dual_real',
            dict(options,desired_window=values,hop=hop,fs=fs),values.size)
