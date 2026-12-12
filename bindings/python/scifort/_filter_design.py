# SPDX-License-Identifier: MIT
"""Python argument/result conventions for generated native filter-design groups."""
import math
import numpy as np
from ._signal_arrays import numeric
from ._spectral import _integer

DESIGN_GROUPS=('signal_design','signal_analog_design','signal_analog_prototypes',
    'signal_bessel_design','signal_frequency_transforms','signal_zpk_conversion',
    'signal_iir_extra','signal_analog_sos','signal_elliptic','signal_zpk_design',
    'signal_analog','signal_bilinear','signal_ellipap')


def _count(value,name,minimum=0,maximum=None):
    value=_integer(value,name)
    maximum=np.iinfo(np.int32).max if maximum is None else maximum
    if not minimum<=value<=maximum:raise ValueError(name+' is outside the native size range')
    return value


def _flag(value,name):
    if not isinstance(value,(bool,np.bool_)):raise TypeError(name+' must be boolean')
    return bool(value)


def _vector(value,name,real=False):
    result=numeric(np.atleast_1d(value),name,maximum_rank=1)
    if real and np.iscomplexobj(result):raise TypeError(name+' must be real')
    return result


def _pair(b,a):
    b=_vector(b,'b');a=_vector(a,'a')
    category='complex' if np.iscomplexobj(b) or np.iscomplexobj(a) else 'real'
    dtype=np.complex128 if category=='complex' else np.float64
    return b.astype(dtype,copy=False),a.astype(dtype,copy=False),category


def _scalar(value,name,real=False):
    array=np.asarray(value)
    if array.ndim or array.dtype.kind not in 'iufc':raise TypeError(name+' must be a numeric scalar')
    if real and np.iscomplexobj(array):raise TypeError(name+' must be real')
    return complex(value) if np.iscomplexobj(array) else float(value)


def _sos(value,real=False):
    result=numeric(value,'sos',maximum_rank=2)
    if result.ndim!=2 or result.shape[1]!=6:raise ValueError('sos must have shape (nsec,6)')
    if real and np.iscomplexobj(result):raise TypeError('native sos2tf requires real SOS coefficients')
    return result


def _band(value):
    if not isinstance(value,str):raise TypeError('btype must be a string')
    names={'low':'lowpass','lp':'lowpass','lowpass':'lowpass',
        'high':'highpass','hp':'highpass','highpass':'highpass',
        'band':'bandpass','bp':'bandpass','bandpass':'bandpass',
        'stop':'bandstop','bs':'bandstop','bandstop':'bandstop'}
    try:return names[value.lower()]
    except KeyError:raise ValueError('unknown filter band type') from None


def _roots(z,p,k):
    z=_vector(z,'z');p=_vector(p,'p')
    if np.iscomplexobj(z) or np.iscomplexobj(p):
        z=z.astype(complex,copy=False);p=p.astype(complex,copy=False)
    return dict(z=z,p=p,k=_scalar(k,'k'))


def _capacity(value):
    # Complex transport requires two C-addressed real elements per native value.
    return _count(value,'result capacity',maximum=np.iinfo(np.int32).max//2)


def _field(out,name):
    value=np.asarray(out['out_'+name])
    if not value.ndim:return value.item()
    used=tuple(int(out['out_'+name+'_used'+str(i+1)]) for i in range(value.ndim))
    if any(n<0 or n>extent for n,extent in zip(used,value.shape)):
        raise RuntimeError('native result extent exceeds its allocated buffer')
    result=value[tuple(slice(0,n) for n in used)].copy()
    # No tolerance-based removal of genuine small imaginary components.
    if np.iscomplexobj(result) and np.all(result.imag==0):result=result.real.copy()
    return result


def _ba(out):return _field(out,'b'),_field(out,'a')
def _zpk(out):return _field(out,'zeros'),_field(out,'poles'),_field(out,'gain')


def _grid(value):
    if value is None:value=512
    if isinstance(value,(bool,np.bool_)):raise TypeError('frequency grid must be a count or real vector')
    if isinstance(value,(int,np.integer)):
        n=_count(value,'frequency-bin count')
        if n==0:return dict(w=np.empty(0)),0
        return dict(worn=n),_capacity(n)
    w=_vector(value,'frequency grid',real=True)
    return dict(w=w),_capacity(w.size)


class FilterDesign:
    """Native filter design with automatically sized, independently owned results."""
    def _configure_design(self,groups):self._design_groups=groups

    def _fd_call(self,group,name,**options):
        result=getattr(self._design_groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def _fd_select(self,group,prefix,values):
        for name,spec in self._design_groups[group]._specs.items():
            if not name.startswith(prefix+'_'):continue
            if all(spec['metadata'].get(arg,{}).get('category')==
                ('complex' if np.iscomplexobj(value) else 'real') for arg,value in values.items()):
                return name
        raise TypeError('no native '+prefix+' overload matches the numeric categories')

    def firwin(self,numtaps,cutoff,*,width=None,window='hamming',pass_zero=True,scale=True,fs=2.):
        """Return FIR coefficients; native string/boolean passband and named-window options."""
        n=_count(numtaps,'numtaps',minimum=1);cutoff=_vector(cutoff,'cutoff',real=True)
        parameter=None
        if isinstance(window,tuple):
            if len(window)!=2:raise ValueError('native FIR windows accept one shape parameter')
            window,parameter=window
        if not isinstance(window,str):raise TypeError('window must be a name or (name,parameter)')
        logical=isinstance(pass_zero,(bool,np.bool_))
        if not logical and not isinstance(pass_zero,str):raise TypeError('pass_zero must be boolean or a name')
        name='firwin_vector_logical' if logical else 'firwin_vector'
        out=self._fd_call('signal_design',name,numtaps=n,cutoff=cutoff,pass_zero=pass_zero,
            window=window,window_parameter=parameter,width=width,scale=_flag(scale,'scale'),
            fs=fs,n_values1=_capacity(n))
        return out['values'].copy()

    def kaiser_beta(self,a):
        """Return native Kaiser beta for attenuation a in dB."""
        return self._fd_call('signal_design','kaiser_beta',attenuation=a)['values']

    def kaiser_atten(self,numtaps,width):
        """Return native Kaiser attenuation estimate for a normalized transition width."""
        return self._fd_call('signal_design','kaiser_atten',
            numtaps=_count(numtaps,'numtaps',minimum=1),width=width)['values']

    def kaiserord(self,ripple,width):
        """Return recommended FIR length and Kaiser beta."""
        out=self._fd_call('signal_design','kaiserord',ripple=ripple,width=width)
        return _field(out,'numtaps'),_field(out,'beta')

    def _fd_response(self,name,values,grid,whole,fs,include_nyquist=None):
        options,n=_grid(grid)
        method=self._fd_select('signal_design',name,values)
        options.update(values,whole=_flag(whole,'whole'),fs=fs,
            n_out_frequencies1=n)
        field='delay' if name.startswith('group_delay') else 'response'
        options['n_out_'+field+'1']=n
        if include_nyquist is not None:options['include_nyquist']=_flag(include_nyquist,'include_nyquist')
        out=self._fd_call('signal_design',method,**options)
        return _field(out,'frequencies'),_field(out,field)

    def freqz(self,b,a=1,worN=512,whole=False,fs=2*np.pi,include_nyquist=False):
        """Return digital frequency grid and complex response for real/complex coefficients."""
        b,a,_=_pair(b,a)
        return self._fd_response('freqz',dict(b=b,a=a),worN,whole,fs,include_nyquist)

    def freqz_zpk(self,z,p,k,worN=512,whole=False,fs=2*np.pi):
        """Return the response of an independently sized zero/pole/gain representation."""
        return self._fd_response('freqz_zpk',dict(z=_vector(z,'z'),p=_vector(p,'p'),
            k=_scalar(k,'k')),worN,whole,fs)

    def sosfreqz(self,sos,worN=512,whole=False,fs=2*np.pi):
        """Return frequency response of native real/complex normalized SOS rows."""
        return self._fd_response('sosfreqz',dict(sos=_sos(sos)),worN,whole,fs)

    def group_delay(self,system,w=512,whole=False,fs=2*np.pi):
        """Return group delay for a pair (b,a); singular points retain native failure behavior."""
        if len(system)!=2:raise ValueError('system must be a pair (b,a)')
        b,a,_=_pair(*system)
        return self._fd_response('group_delay',dict(b=b,a=a),w,whole,fs)

    def group_delay_zpk(self,z,p,k,w=512,whole=False,fs=2*np.pi):
        """SciFort extension: evaluate group delay directly from roots and gain."""
        return self._fd_response('group_delay_zpk',dict(z=_vector(z,'z'),p=_vector(p,'p'),
            k=_scalar(k,'k')),w,whole,fs)

    def group_delay_sos(self,sos,w=512,whole=False,fs=2*np.pi):
        """SciFort extension: evaluate group delay directly from normalized SOS rows."""
        return self._fd_response('group_delay_sos',dict(sos=_sos(sos)),w,whole,fs)

    def sosfreqs(self,sos,w):
        """SciFort extension: evaluate analog SOS rows on an explicit rad/s grid."""
        sos=_sos(sos);w=_vector(w,'w',real=True);n=_capacity(w.size)
        if np.iscomplexobj(sos):raise TypeError('native analog SOS response requires real coefficients')
        out=self._fd_call('signal_analog_sos','sosfreqs',sos=sos,w=w,
            n_out_frequencies1=n,n_out_response1=n)
        return _field(out,'frequencies'),_field(out,'response')

    def _fd_format(self,out,output,analog=False):
        if output=='ba':return _ba(out)
        if output=='sos':
            sos=_field(out,'sos')
            return sos if sos.size else self.tf2sos(*_ba(out),analog=analog)
        raise ValueError('output must be ba, zpk or sos')

    def _fd_zpk_design(self,N,cutoff,btype,analog,fs,ftype,rp=None,rs=None,norm=None):
        final=N*(2 if cutoff.size==2 else 1)
        return _zpk(self._fd_call('signal_zpk_design','iirfilter_zpk',order=N,cutoff=cutoff,
            btype=btype,analog=analog,fs=fs,ftype=ftype,rp=rp,rs=rs,norm=norm,
            n_out_zeros1=final,n_out_poles1=final))

    def _fd_design(self,family,N,Wn,btype,analog,output,fs,rp=None,rs=None,norm=None):
        N=_count(N,'N',minimum=1,maximum=20);cutoff=_vector(Wn,'Wn',real=True)
        analog=_flag(analog,'analog')
        btype=_band(btype)
        if output not in ('ba','zpk','sos'):raise ValueError('output must be ba, zpk or sos')
        if cutoff.size not in (1,2):raise ValueError('Wn must contain one or two frequencies')
        if analog and fs is not None:raise ValueError('fs is only valid for digital designs')
        if output=='zpk' or analog and output=='sos':
            roots=self._fd_zpk_design(N,cutoff,btype,analog,fs,family,rp,rs,norm)
            return roots if output=='zpk' else self.zpk2sos_analog(*roots)
        final=N*(2 if cutoff.size==2 else 1)
        options=dict(order=N,cutoff=cutoff,btype=btype,analog=analog,fs=fs,
            n_out_b1=final+1,n_out_a1=final+1,n_out_sos1=(final+1)//2,n_out_sos2=6)
        if family=='bessel':
            options['norm']=norm;group='signal_bessel_design'
        elif family in ('butter','cheby1'):group='signal_design'
        else:group='signal_iir_extra'
        if family in ('cheby1','ellip'):options['rp']=rp
        if family in ('cheby2','ellip'):options['rs']=rs
        out=self._fd_call(group,family+'_vector',**options)
        return self._fd_format(out,output,analog)

    def butter(self,N,Wn,btype='low',analog=False,output='ba',fs=None):
        """Design a native Butterworth filter; SOS output avoids polynomial conditioning."""
        return self._fd_design('butter',N,Wn,btype,analog,output,fs)

    def cheby1(self,N,rp,Wn,btype='low',analog=False,output='ba',fs=None):
        """Design a native Chebyshev-I filter, with ripple rp in dB."""
        return self._fd_design('cheby1',N,Wn,btype,analog,output,fs,rp=rp)

    def cheby2(self,N,rs,Wn,btype='low',analog=False,output='ba',fs=None):
        """Design a native Chebyshev-II filter, with stop attenuation rs in dB."""
        return self._fd_design('cheby2',N,Wn,btype,analog,output,fs,rs=rs)

    def ellip(self,N,rp,rs,Wn,btype='low',analog=False,output='ba',fs=None):
        """Design a native elliptic filter with pass/stop losses in dB."""
        return self._fd_design('ellip',N,Wn,btype,analog,output,fs,rp=rp,rs=rs)

    def bessel(self,N,Wn,btype='low',analog=False,output='ba',norm='phase',fs=None):
        """Design a Bessel filter with native phase/delay/magnitude normalization."""
        return self._fd_design('bessel',N,Wn,btype,analog,output,fs,norm=norm)

    def iirfilter(self,N,Wn,rp=None,rs=None,btype='band',analog=False,ftype='butter',output='ba',fs=None):
        """Design the selected IIR family; default band type follows SciPy."""
        N=_count(N,'N',minimum=1,maximum=20);cutoff=_vector(Wn,'Wn',real=True)
        analog=_flag(analog,'analog')
        btype=_band(btype)
        if cutoff.size not in (1,2):raise ValueError('Wn must contain one or two frequencies')
        if output not in ('ba','zpk','sos'):raise ValueError('output must be ba, zpk or sos')
        if analog and fs is not None:raise ValueError('fs is only valid for digital designs')
        if output=='zpk':
            return self._fd_zpk_design(N,cutoff,btype,analog,fs,ftype,rp,rs)
        final=N*(2 if cutoff.size==2 else 1)
        if analog and output=='sos':
            options=dict(order=N,cutoff=cutoff,btype=btype,ftype=ftype,rp=rp,rs=rs)
            options.update(n_out_sos1=(final+1)//2,n_out_sos2=6)
            return _field(self._fd_call('signal_analog_sos','iirfilter_sos_vector',**options),'sos')
        out=self._fd_call('signal_iir_extra','iirfilter_vector',order=N,cutoff=cutoff,
            btype=btype,ftype=ftype,rp=rp,rs=rs,fs=fs,analog=analog,
            n_out_b1=final+1,n_out_a1=final+1,n_out_sos1=(final+1)//2,n_out_sos2=6)
        return self._fd_format(out,output,analog)

    def _fd_prototype(self,name,N,**options):
        n=_count(N,'N',maximum=20 if name=='besselap' else 64)
        return _zpk(self._fd_call('signal_analog_prototypes',name,n=n,
            n_out_zeros1=n,n_out_poles1=n,**options))

    def buttap(self,N):
        """Return analog Butterworth prototype roots and gain, orders 0..64."""
        return self._fd_prototype('buttap',N)

    def cheb1ap(self,N,rp):
        """Return analog Chebyshev-I prototype roots and gain, orders 0..64."""
        return self._fd_prototype('cheb1ap',N,rp=rp)

    def cheb2ap(self,N,rs):
        """Return analog Chebyshev-II prototype roots and gain, orders 0..64."""
        return self._fd_prototype('cheb2ap',N,rs=rs)

    def besselap(self,N,norm='phase'):
        """Return analog Bessel prototype roots and gain, orders 0..20."""
        return self._fd_prototype('besselap',N,norm=norm)

    def _fd_order(self,family,wp,ws,gpass,gstop,analog,fs):
        scalar=np.ndim(wp)==0 and np.ndim(ws)==0
        wp=_vector(wp,'wp',real=True);ws=_vector(ws,'ws',real=True)
        out=self._fd_call('signal_iir_extra',family+'_vector',wp=wp,ws=ws,gpass=gpass,
            gstop=gstop,analog=_flag(analog,'analog'),fs=fs,n_out_cutoffs1=2)
        cutoff=_field(out,'cutoffs')
        return _field(out,'order'),float(cutoff[0]) if scalar else cutoff

    def buttord(self,wp,ws,gpass,gstop,analog=False,fs=None):
        """Select a native Butterworth order and critical frequencies."""
        return self._fd_order('buttord',wp,ws,gpass,gstop,analog,fs)

    def cheb1ord(self,wp,ws,gpass,gstop,analog=False,fs=None):
        """Select a native Chebyshev-I order and critical frequencies."""
        return self._fd_order('cheb1ord',wp,ws,gpass,gstop,analog,fs)

    def cheb2ord(self,wp,ws,gpass,gstop,analog=False,fs=None):
        """Select a native Chebyshev-II order and critical frequencies."""
        return self._fd_order('cheb2ord',wp,ws,gpass,gstop,analog,fs)

    def ellipord(self,wp,ws,gpass,gstop,analog=False,fs=None):
        """Select a native elliptic order and critical frequencies."""
        return self._fd_order('ellipord',wp,ws,gpass,gstop,analog,fs)

    def iirdesign(self,wp,ws,gpass,gstop,analog=False,ftype='ellip',output='ba',fs=None):
        """Select and design an IIR filter; convenience default is SciPy's elliptic family."""
        if output not in ('ba','zpk','sos'):raise ValueError('output must be ba, zpk or sos')
        analog=_flag(analog,'analog')
        wp=_vector(wp,'wp',real=True);ws=_vector(ws,'ws',real=True)
        if output=='zpk' or analog and output=='sos':
            family={'butterworth':'buttord','butter':'buttord','cheby1':'cheb1ord',
                'chebyshev1':'cheb1ord','cheby2':'cheb2ord','chebyshev2':'cheb2ord',
                'ellip':'ellipord','elliptic':'ellipord','cauer':'ellipord'}.get(ftype)
            if family is None:raise ValueError('unsupported order-selection family')
            n,cutoff=self._fd_order(family,wp,ws,gpass,gstop,analog,fs)
            mode='lowpass' if wp[0]<ws[0] else 'highpass'
            if wp.size==2:mode='bandstop' if wp[0]<ws[0] else 'bandpass'
            roots=self.iirfilter(n,cutoff,rp=gpass,rs=gstop,btype=mode,analog=analog,
                ftype=ftype,output='zpk',fs=fs)
            return roots if output=='zpk' else self.zpk2sos_analog(*roots)
        out=self._fd_call('signal_iir_extra','iirdesign_vector',wp=wp,
            ws=ws,gpass=gpass,gstop=gstop,ftype=ftype,analog=analog,fs=fs,
            n_out_b1=41,n_out_a1=41,n_out_sos1=20,n_out_sos2=6)
        return self._fd_format(out,output,analog)

    def _fd_transform(self,mode,b,a,**options):
        b,a,category=_pair(b,a)
        band=mode in ('lp2bp','lp2bs');factor=2 if band else 1
        cap=_capacity(min(65 if band else 33,factor*max(0,max(b.size,a.size)-1)+1))
        return _ba(self._fd_call('signal_frequency_transforms',mode+'_'+category,
            b=b,a=a,n_out_b1=cap,n_out_a1=cap,**options))

    def lp2lp(self,b,a,wo=1.):
        """Transform an analog lowpass transfer function to a new lowpass cutoff."""
        return self._fd_transform('lp2lp',b,a,wo=wo)

    def lp2hp(self,b,a,wo=1.):
        """Transform an analog lowpass transfer function to highpass."""
        return self._fd_transform('lp2hp',b,a,wo=wo)

    def lp2bp(self,b,a,wo=1.,bw=1.):
        """Transform an analog lowpass transfer function to bandpass."""
        return self._fd_transform('lp2bp',b,a,wo=wo,bw=bw)

    def lp2bs(self,b,a,wo=1.,bw=1.):
        """Transform an analog lowpass transfer function to bandstop."""
        return self._fd_transform('lp2bs',b,a,wo=wo,bw=bw)

    def _fd_root_transform(self,mode,z,p,k,**options):
        z=_vector(z,'z').astype(complex);p=_vector(p,'p').astype(complex);k=_scalar(k,'k')
        factor=2 if mode in ('lp2bp_zpk','lp2bs_zpk') else 1;cap=_capacity(factor*p.size)
        suffix='complex_gain' if np.iscomplexobj(k) else 'real_gain'
        return _zpk(self._fd_call('signal_frequency_transforms',mode+'_'+suffix,z=z,p=p,k=k,
            n_out_zeros1=cap,n_out_poles1=cap,**options))

    def lp2lp_zpk(self,z,p,k,wo=1.):
        """Transform analog lowpass roots and gain to a new lowpass cutoff."""
        return self._fd_root_transform('lp2lp_zpk',z,p,k,wo=wo)

    def lp2hp_zpk(self,z,p,k,wo=1.):
        """Transform analog lowpass roots and gain to highpass."""
        return self._fd_root_transform('lp2hp_zpk',z,p,k,wo=wo)

    def lp2bp_zpk(self,z,p,k,wo=1.,bw=1.):
        """Transform analog lowpass roots and gain to bandpass."""
        return self._fd_root_transform('lp2bp_zpk',z,p,k,wo=wo,bw=bw)

    def lp2bs_zpk(self,z,p,k,wo=1.,bw=1.):
        """Transform analog lowpass roots and gain to bandstop."""
        return self._fd_root_transform('lp2bs_zpk',z,p,k,wo=wo,bw=bw)

    def tf2zpk(self,b,a):
        """Find native polynomial roots and gain; high-order BA conditioning still applies."""
        b,a,category=_pair(b,a)
        return _zpk(self._fd_call('signal_zpk_conversion','tf2zpk_'+category,b=b,a=a,
            n_out_zeros1=_capacity(max(0,b.size-1)),n_out_poles1=_capacity(max(0,a.size-1))))

    def zpk2tf(self,z,p,k):
        """Expand independently sized root lists to descending polynomial coefficients."""
        values=_roots(z,p,k)
        name=self._fd_select('signal_zpk_conversion','zpk2tf',values)
        return _ba(self._fd_call('signal_zpk_conversion',name,**values,
            n_out_b1=_capacity(values['z'].size+1),n_out_a1=_capacity(values['p'].size+1)))

    def zpk2sos(self,z,p,k,pairing=None,*,analog=False):
        """Group roots into SOS; analog mode uses native real conjugate-pair factors."""
        if _flag(analog,'analog'):
            if pairing not in (None,'minimal'):raise ValueError('analog SOS requires minimal pairing')
            return self.zpk2sos_analog(z,p,k)
        values=_roots(z,p,k)
        name=self._fd_select('signal_zpk_conversion','zpk2sos',values)
        n=max(1,(max(values['z'].size,values['p'].size)+1)//2)
        _capacity(6*n)
        return _field(self._fd_call('signal_zpk_conversion',name,**values,pairing=pairing,
            n_out_sos1=n,n_out_sos2=6),'sos')

    def tf2sos(self,b,a,pairing=None,*,analog=False):
        """Convert real/complex polynomials to native digital or analog SOS factors."""
        b,a,category=_pair(b,a);n=max(1,max(b.size,a.size)//2);_capacity(6*n)
        result=_field(self._fd_call('signal_zpk_conversion','tf2sos_'+category,b=b,a=a,
            pairing=pairing,analog=_flag(analog,'analog'),n_out_sos1=n,n_out_sos2=6),'sos')
        # Real coefficient inputs imply real conjugate-pair factors; remove only
        # their root-solver roundoff, never imaginary parts of complex inputs.
        return np.real_if_close(result,tol=1000) if category=='real' else result

    def sos2zpk(self,sos):
        """Return native roots, including two roots per section and padded origins."""
        sos=_sos(sos);category='complex' if np.iscomplexobj(sos) else 'real'
        n=_capacity(2*sos.shape[0])
        return _zpk(self._fd_call('signal_zpk_conversion','sos2zpk_'+category,sos=sos,
            n_out_zeros1=n,n_out_poles1=n))

    def sos2tf(self,sos):
        """Expand native real SOS rows; empty cascades return unit polynomials."""
        sos=_sos(sos,real=True);n=sos.shape[0];cap=_capacity(2*n+1)
        return _ba(self._fd_call('signal_design','sos2tf',sos=sos,n_out_b1=cap,n_out_a1=cap,
            n_out_sos1=n,n_out_sos2=6))

    def zpk2sos_analog(self,z,p,k):
        """SciFort extension: real analog factors from proper conjugate-symmetric roots."""
        z=_vector(z,'z').astype(complex);p=_vector(p,'p').astype(complex)
        k=_scalar(k,'k',real=True);n=max(1,(p.size+1)//2);_capacity(6*n)
        return _field(self._fd_call('signal_analog_sos','zpk2sos_analog',z=z,p=p,k=k,
            n_out_sos1=n,n_out_sos2=6),'sos')

    def analog_iir(self,N,Wn,*,family,btype='lowpass',attenuation=None,roots_only=False):
        """SciFort extension: native analog Butterworth/Chebyshev BA or roots-only output."""
        n=_count(N,'N',minimum=1,maximum=20);cutoff=_vector(Wn,'Wn',real=True)
        if cutoff.size not in (1,2):raise ValueError('Wn must have one or two frequencies')
        roots_only=_flag(roots_only,'roots_only');final=n*(2 if cutoff.size==2 else 1)
        cap=0 if roots_only else final+1
        out=self._fd_call('signal_analog_design','analog_iir',order=n,cutoff=cutoff,
            family=family,btype=btype,attenuation=attenuation,roots_only=roots_only,
            n_out_b1=cap,n_out_a1=cap,n_out_zeros1=final,n_out_poles1=final)
        return _zpk(out) if roots_only else _ba(out)

    def elliptic_analog_zpk(self,N,rp,rs,Wn,btype='lowpass'):
        """SciFort extension: native analog elliptic roots without polynomial expansion."""
        n=_count(N,'N',minimum=1,maximum=20);cutoff=_vector(Wn,'Wn',real=True)
        if cutoff.size not in (1,2):raise ValueError('Wn must have one or two frequencies')
        final=n*(2 if cutoff.size==2 else 1)
        return _zpk(self._fd_call('signal_elliptic','elliptic_analog_zpk',order=n,rp=rp,rs=rs,
            cutoff=cutoff,btype=btype,n_out_zeros1=final,n_out_poles1=final))

    def elliptic_k(self,m):
        """SciFort extension: scalar complete elliptic integral K(m); native invalids return NaN."""
        return self._fd_call('signal_elliptic','elliptic_k',m=m)['values']

    def elliptic_k_complement(self,m):
        """SciFort extension: scalar K(1-m), evaluated by the native complementary method."""
        return self._fd_call('signal_elliptic','elliptic_k_complement',m=m)['values']

    def _fd_resonator(self,name,w0,Q,fs):
        out=self._fd_call('signal_iir_extra',name,w0=w0,qfactor=Q,fs=fs,
            n_out_b1=3,n_out_a1=3,n_out_sos1=1,n_out_sos2=6)
        return _ba(out)

    def iirnotch(self,w0,Q,fs=2.):
        """Return native notch biquad numerator and denominator."""
        return self._fd_resonator('iirnotch',w0,Q,fs)

    def iirpeak(self,w0,Q,fs=2.):
        """Return native peak biquad numerator and denominator."""
        return self._fd_resonator('iirpeak',w0,Q,fs)

    def iircomb(self,w0,Q,ftype='notch',fs=2.,*,pass_zero=False):
        """Return native comb coefficients; fs/w0 must be integral within native tolerance."""
        rate=_scalar(fs,'fs',real=True);w0=_scalar(w0,'w0',real=True)
        if not math.isfinite(rate) or not math.isfinite(w0) or rate<=0 or w0<=0:
            raise ValueError('fs and w0 must be positive and finite')
        ratio=rate/w0
        if not math.isfinite(ratio) or ratio>1000000:raise ValueError('comb period exceeds native bounds')
        cap=_capacity(math.ceil(ratio)+1)
        out=self._fd_call('signal_iir_extra','iircomb',w0=w0,qfactor=Q,ftype=ftype,fs=rate,
            pass_zero=_flag(pass_zero,'pass_zero'),n_out_b1=cap,n_out_a1=cap,
            n_out_sos1=0,n_out_sos2=6)
        return _ba(out)

    def gammatone(self,freq,ftype,order=None,numtaps=None,fs=None):
        """Return native FIR or eighth-order IIR gammatone coefficients."""
        if ftype not in ('fir','iir'):raise ValueError('ftype must be fir or iir')
        if ftype=='fir':
            rate=2. if fs is None else _scalar(fs,'fs',real=True)
            if not math.isfinite(rate) or not 0<rate<=6.66666666e7:
                raise ValueError('fs is outside the native FIR gammatone range')
            taps=max(int(rate*.015),15) if numtaps is None else _count(numtaps,'numtaps',minimum=1,maximum=1000000)
            bcap=taps;acap=1
        else:bcap=5;acap=9
        out=self._fd_call('signal_iir_extra','gammatone',freq=freq,ftype=ftype,order=order,
            numtaps=numtaps,fs=fs,n_out_b1=bcap,n_out_a1=acap,n_out_sos1=0,n_out_sos2=6)
        return _ba(out)

    def freqs(self,b,a=1,worN=200,plot=None):
        """Return an analog rad/s response; SciFort extension: omitted a means [1]."""
        if plot is not None and not callable(plot):raise TypeError('plot must be callable or None')
        b,a,_=_pair(b,a);values=dict(b=b,a=a)
        options,n=_grid(200 if worN is None else worN)
        name=self._fd_select('signal_analog','freqs',values)
        out=self._fd_call('signal_analog',name,**values,**options,
            n_out_frequencies1=n,n_out_response1=n)
        result=_field(out,'frequencies'),_field(out,'response')
        if plot is not None:plot(*result)
        return result

    def freqs_zpk(self,z,p,k,worN=200):
        """Return an analog root-domain response on an automatic or explicit rad/s grid."""
        values=_roots(z,p,k);options,n=_grid(200 if worN is None else worN)
        name=self._fd_select('signal_analog','freqs_zpk',values)
        out=self._fd_call('signal_analog',name,**values,**options,
            n_out_frequencies1=n,n_out_response1=n)
        return _field(out,'frequencies'),_field(out,'response')

    def findfreqs(self,num,den,N,kind='ba'):
        """Select N >= 1 native logarithmic rad/s frequencies from coefficients or roots."""
        num,den,category=_pair(num,den);n=_count(N,'N',minimum=1)
        out=self._fd_call('signal_analog','findfreqs_'+category,num=num,den=den,n=n,
            kind=kind,n_values1=_capacity(n))
        return out['values'].copy()

    def bilinear(self,b,a,fs=1.):
        """Map analog coefficients to digital coefficients; prewarping is not performed."""
        b,a,category=_pair(b,a);n=_capacity(min(33,max(b.size,a.size)))
        return _ba(self._fd_call('signal_bilinear','bilinear_'+category,b=b,a=a,fs=fs,
            n_out_b1=n,n_out_a1=n))

    def bilinear_zpk(self,z,p,k,fs):
        """Map proper analog roots and gain to digital roots; no frequency prewarping."""
        z=_vector(z,'z').astype(complex);p=_vector(p,'p').astype(complex);k=_scalar(k,'k')
        suffix='complex_gain' if np.iscomplexobj(k) else 'real_gain';n=_capacity(p.size)
        return _zpk(self._fd_call('signal_bilinear','bilinear_zpk_'+suffix,z=z,p=p,k=k,
            fs=fs,n_out_zeros1=n,n_out_poles1=n))

    def ellipap(self,N,rp,rs):
        """Return the native elliptic lowpass prototype, orders 0..20 and 0 < rp < rs <= 100 dB."""
        n=_count(N,'N',maximum=20)
        return _zpk(self._fd_call('signal_ellipap','ellipap',n=n,rp=rp,rs=rs,
            n_out_zeros1=n,n_out_poles1=n))

    def polynomial_roots(self,c):
        """SciFort extension: native polynomial roots; raise when the numerical ok flag is false."""
        c=_vector(c,'c').astype(complex);n=_capacity(max(0,c.size-1))
        out=self._fd_call('signal_analog','polynomial_roots',c=c,n_roots1=n)
        if not out['ok']:raise ValueError('native polynomial_roots could not resolve the coefficients')
        used=int(out['roots_used1'])
        if not 0<=used<=out['roots'].size:raise RuntimeError('invalid native root extent')
        return out['roots'][:used].copy()
