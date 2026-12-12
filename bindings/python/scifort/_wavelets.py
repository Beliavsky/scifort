# SPDX-License-Identifier: MIT
"""Python capacities and callback conventions for native wavelet methods."""
import numpy as np
from ._filter_design import _scalar, _vector
from ._signal_arrays import numeric

WAVELET_GROUPS=('signal_cwt_peaks',)


def _kernel(function):
    if function is None:return None
    if not callable(function):raise TypeError('wavelet must be callable')
    return lambda values:function(float(values[0]),float(values[1]))


class Wavelets:
    """Native wavelet transforms and ridge peaks, with zero-based peak indices."""
    def _wavelet_call(self,name,**options):
        result=getattr(self._design_groups['signal_cwt_peaks'],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def _wavelet_samples(self,name,points,width):
        points=_scalar(points,'points',real=True);width=_scalar(width,'width',real=True)
        if not np.isfinite(points) or not 0<points<=np.iinfo(np.int32).max-1:
            raise ValueError('points is outside the native length range')
        if not np.isfinite(width) or width<=0:raise ValueError('width must be finite and positive')
        return self._wavelet_call(name,points=points,width=width,
            n_value1=int(np.ceil(points)))['value'].copy()

    def ricker_wavelet(self,points,width):
        return self._wavelet_samples('ricker_wavelet',points,width)

    def morlet2_wavelet(self,points,width):
        """Native complex Morlet samples with angular center frequency five."""
        return self._wavelet_samples('morlet2_wavelet',points,width)

    def _wavelet_transform(self,x,widths,*,complex_wavelet=False,wavelet=None,omega0=None):
        x=_vector(x,'x',real=not complex_wavelet);widths=_vector(widths,'widths',real=True)
        options=dict(x=x,widths=widths,n_value1=widths.size,n_value2=x.size)
        if complex_wavelet:
            suffix='complex' if np.iscomplexobj(x) else 'real'
            name=('cwt_complex_wavelet_' if wavelet is not None else 'cwt_morlet2_')+suffix
            if wavelet is None:options['omega0']=omega0
        else:name='cwt_wavelet' if wavelet is not None else 'cwt_ricker'
        if wavelet is not None:options['wavelet']=_kernel(wavelet)
        return self._wavelet_call(name,**options)['value'].copy()

    def cwt_ricker(self,x,widths):return self._wavelet_transform(x,widths)

    def cwt_wavelet(self,x,widths,wavelet):
        if wavelet is None:raise TypeError('wavelet must be callable')
        return self._wavelet_transform(x,widths,wavelet=wavelet)

    def cwt_morlet2(self,x,widths,omega0=None):
        return self._wavelet_transform(x,widths,complex_wavelet=True,omega0=omega0)

    def cwt_complex_wavelet(self,x,widths,wavelet):
        if wavelet is None:raise TypeError('wavelet must be callable')
        return self._wavelet_transform(x,widths,complex_wavelet=True,wavelet=wavelet)

    def _wavelet_peaks(self,name,widths,options,*,x=None,coefficients=None):
        widths=_vector(widths,'widths',real=True)
        if x is not None:
            x=_vector(x,'x',real=name=='find_peaks_cwt');options.update(x=x)
            if name=='find_peaks_cwt_complex':name+='_' + ('complex' if np.iscomplexobj(x) else 'real')
            n=x.size
        else:
            coefficients=numeric(coefficients,'coefficients',maximum_rank=2)
            if coefficients.ndim!=2:raise ValueError('coefficients must be a matrix')
            options['coefficients']=coefficients.astype(np.complex128,copy=False);n=coefficients.shape[1]
        if options.get('max_distances') is not None:
            options['max_distances']=_vector(options['max_distances'],'max_distances',real=True)
        if 'wavelet' in options:options['wavelet']=_kernel(options['wavelet'])
        out=self._wavelet_call(name,widths=widths,n_value1=n,**options)
        return out['value'][:out['value_used1']].astype(np.intp,copy=True)-1

    def find_peaks_cwt(self,x,widths,max_distances=None,gap_thresh=None,min_length=None,
                       min_snr=None,noise_perc=None,window_size=None,wavelet=None):
        return self._wavelet_peaks('find_peaks_cwt',widths,dict(max_distances=max_distances,
            gap_thresh=gap_thresh,min_length=min_length,min_snr=min_snr,noise_perc=noise_perc,
            window_size=window_size,wavelet=wavelet),x=x)

    def find_peaks_cwt_complex(self,x,widths,max_distances=None,gap_thresh=None,min_length=None,
                               min_snr=None,noise_perc=None,window_size=None,wavelet=None,omega0=None):
        """SciFort extension: ridge detection uses complex coefficient magnitudes."""
        return self._wavelet_peaks('find_peaks_cwt_complex',widths,dict(max_distances=max_distances,
            gap_thresh=gap_thresh,min_length=min_length,min_snr=min_snr,noise_perc=noise_perc,
            window_size=window_size,wavelet=wavelet,omega0=omega0),x=x)

    def find_peaks_cwt_magnitude(self,coefficients,widths,max_distances=None,gap_thresh=None,
                                min_length=None,min_snr=None,noise_perc=None,window_size=None):
        """SciFort extension: detect ridges in the modulus of a coefficient matrix."""
        return self._wavelet_peaks('find_peaks_cwt_magnitude',widths,dict(max_distances=max_distances,
            gap_thresh=gap_thresh,min_length=min_length,min_snr=min_snr,noise_perc=noise_perc,
            window_size=window_size),coefficients=coefficients)
