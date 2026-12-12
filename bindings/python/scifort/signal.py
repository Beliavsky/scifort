# SPDX-License-Identifier: MIT
"""Windows, spectra and inverse transforms through generated numeric interfaces."""
import numpy as np
from ._state_space import StateSpace
from ._lti_frequency import LTIFrequency
from ._signal_tools import SignalTools
from ._czt import ChirpTransforms
from ._wavelets import Wavelets
from ._extrema_design import ExtremaAndDesign
from ._signal_splines import SignalSplines
from ._spatial_filters import SpatialFilters
from ._spectral import Spectral
from ._inverse_stft import InverseSTFT
from ._streaming import Streaming
from ._short_time_fft import ShortTimeTransforms
from ._convolution import Convolution
from ._filtering import Filtering
from ._signal_utilities import SignalUtilities
from ._filter_design import FilterDesign

SIGNAL_GROUPS=('signal_windows','signal_window_factory','signal_dpss')


def _integer(value,name):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
        raise TypeError(name+' must be an integer')
    return int(value)


def _checked(result):
    if result.status:raise ValueError('native signal procedure failed: status '+str(result.status))
    return result.outputs


def _periodic(sym):
    if not isinstance(sym,(bool,np.bool_)):raise TypeError('sym must be boolean')
    return not bool(sym)


class Windows:
    """Binary64 windows; individual window methods default to symmetric output."""
    def __init__(self,groups):self._groups=groups

    def _window(self,method,m,**options):
        m=_integer(m,'M')
        return _checked(getattr(self._groups['signal_windows'],method)(
            n=m,n_values=max(0,m),**options))['values']

    def window_samples(self,name,M,*,fftbins=None,parameter=None,parameter2=None):
        """Native named-window parameters; omitted fftbins means periodic output."""
        return self._window('window_samples',M,name=name,fftbins=fftbins,
                            parameter=parameter,parameter2=parameter2)

    def get_window(self,name,Nx,fftbins=None,*,parameter=None,parameter2=None,coefficients=None):
        """Native factory: scalar shape parameters or an independent coefficient vector."""
        Nx=_integer(Nx,'Nx')
        return _checked(self._groups['signal_window_factory'].get_window(name=name,n=Nx,
            fftbins=fftbins,parameter=parameter,parameter2=parameter2,
            coefficients=coefficients,n_values=max(0,Nx)))['values']

    def general_cosine(self,M,a,sym=True):
        return self._window('general_cosine',M,coefficients=a,sym=sym)

    def chebwin(self,M,at,sym=True):return self._window('chebwin',M,at=at,sym=sym)

    def taylor(self,M,nbar=None,sll=None,norm=None,sym=None):
        return self._window('taylor',M,nbar=nbar,sll=sll,norm=norm,sym=sym)

    def kaiser_bessel_derived(self,M,beta,sym=True):
        return self._window('kaiser_bessel_derived',M,beta=beta,sym=sym)

    def kaiser(self,M,beta,sym=True):
        return self.window_samples('kaiser',M,fftbins=_periodic(sym),parameter=beta)

    def gaussian(self,M,std,sym=True):
        return self.window_samples('gaussian',M,fftbins=_periodic(sym),parameter=std)

    def general_gaussian(self,M,p,sig,sym=True):
        return self.window_samples('general_gaussian',M,fftbins=_periodic(sym),parameter=p,parameter2=sig)

    def general_hamming(self,M,alpha,sym=True):
        return self.window_samples('general_hamming',M,fftbins=_periodic(sym),parameter=alpha)

    def tukey(self,M,alpha=.5,sym=True):
        return self.window_samples('tukey',M,fftbins=_periodic(sym),parameter=alpha)

    def exponential(self,M,center=None,tau=1.,sym=True):
        return self.window_samples('exponential',M,fftbins=_periodic(sym),parameter=tau,parameter2=center)

    def dpss(self,M,NW,Kmax=None,sym=None,norm=None,return_ratios=False,*,solver='auto',ratio_method='auto'):
        """Return SciPy-oriented tapers; solver and ratio_method are SciFort extensions."""
        M=_integer(M,'M');Kmax=None if Kmax is None else _integer(Kmax,'Kmax')
        if isinstance(norm,(int,np.integer)) and not isinstance(norm,(bool,np.bool_)) and norm==2:
            norm='l2'
        if norm is not None and not isinstance(norm,str):raise TypeError('norm must be None, 2 or a native name')
        if not isinstance(return_ratios,(bool,np.bool_)):raise TypeError('return_ratios must be boolean')
        count=0 if M==0 else max(0,1 if Kmax is None else min(max(0,M),Kmax))
        options=dict(m=M,nw=NW,kmax=Kmax,sym=sym,solver=solver,ratio_method=ratio_method,
                     sample_capacity=max(0,M),taper_capacity=count,ratio_capacity=count)
        method='dpss_native_default' if norm is None else 'dpss'
        if norm is not None:options['norm']=norm
        out=_checked(getattr(self._groups['signal_dpss'],method)(**options))
        rows,columns=out['samples_used'],out['tapers_used']
        if out['ratios_used']!=columns:raise RuntimeError('native taper/ratio counts disagree')
        tapers=out['tapers'][:rows,:columns].T.copy()
        ratios=out['ratios'][:columns].copy()
        if Kmax is None:
            tapers=tapers[0] if columns else np.empty(0,dtype=np.float64)
            ratios=float(ratios[0]) if columns else np.empty(0,dtype=np.float64)
        return (tapers,ratios) if return_ratios else tapers


def _fixed_window(name):
    def window(self,M,sym=True):return self.window_samples(name,M,fftbins=_periodic(sym))
    window.__name__=name
    window.__doc__='Return the native '+name+' window; symmetric by default.'
    return window


for _name in ('boxcar','hann','hamming','blackman','bartlett','flattop','triang','parzen',
              'bohman','blackmanharris','nuttall','barthann','cosine','lanczos'):
    setattr(Windows,_name,_fixed_window(_name))
del _name


class Signal(Spectral,InverseSTFT,Streaming,ShortTimeTransforms,Convolution,Filtering,SignalUtilities,FilterDesign,StateSpace,LTIFrequency,SignalTools,ChirpTransforms,Wavelets,ExtremaAndDesign,SignalSplines,SpatialFilters):
    """Signal interfaces backed by reviewed generated groups."""
    def __init__(self,groups):
        self.windows=Windows(groups)
        self._configure_spectral(groups)
        self._configure_inverse(groups)
        self._configure_streaming(groups)
        self._configure_short_time_fft(groups)
        self._configure_convolution(groups)
        self._configure_filtering(groups)
        self._configure_utilities(groups)
        self._configure_design(groups)

    def get_window(self,name,Nx,fftbins=None,**options):
        return self.windows.get_window(name,Nx,fftbins,**options)
