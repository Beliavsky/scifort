# SPDX-License-Identifier: MIT
"""Python conventions for generated control, peak and waveform interfaces."""
from typing import NamedTuple
import numpy as np
from ._filter_design import _pair, _vector, _count, _flag

SIGNAL_TOOL_GROUPS=('signal_place_poles','signal_place_poles_mimo','signal_partial_fraction',
                   'signal_unique_roots','signal_peaks','signal_waveforms','signal_periodic')


class PolePlacementResult(NamedTuple):
    gain_matrix: np.ndarray
    requested_poles: np.ndarray
    nb_iter: int
    rtol: float
    det_transfer: float


def _result(outputs,name):
    value=outputs[name]
    if not isinstance(value,np.ndarray):return value
    sizes=[outputs.get(name+'_used'+str(i),value.shape[i-1]) for i in range(1,value.ndim+1)]
    return value[tuple(slice(0,int(n)) for n in sizes)].copy()


def _indices(value,name):
    array=np.asarray(value)
    if array.ndim!=1 or array.dtype.kind not in 'iu':raise TypeError(name+' must be an integer vector')
    if np.any(array<0) or np.any(array>=np.iinfo(np.int32).max):raise ValueError(name+' indices out of range')
    return array.astype(np.intc)+1


def _times(value):
    array=np.asarray(value)
    if array.dtype.kind not in 'iuf':raise TypeError('times must be real numeric values')
    return np.asarray(array,dtype=float).reshape(-1).copy(),array.shape


class SignalTools:
    """Capacity selection and zero-based Python indices over native raw methods."""
    def _tool_call(self,group,name,options,capacity=0):
        raw=self._design_groups[group];spec=raw._specs[name];kw=dict(options)
        for arg in spec['outputs']:
            rank=spec['metadata'][arg]['rank']
            if not rank:continue
            extent=capacity.get(arg,(0,)*rank) if isinstance(capacity,dict) else (capacity,)*rank
            for dim,n in zip(spec['shapes'][arg],extent):kw[dim]=_count(int(n),'capacity')
        result=getattr(raw,name)(**kw)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def place_poles(self,A,B,poles,method=None,rtol=None,maxiter=None):
        a=np.asarray(A);b=np.asarray(B);p=_vector(poles,'poles')
        if a.ndim!=2 or b.ndim!=2 or np.iscomplexobj(a) or np.iscomplexobj(b):
            raise TypeError('A and B must be real matrices')
        name='place_poles_complex' if np.iscomplexobj(p) else 'place_poles_real'
        out=self._tool_call('signal_place_poles',name,dict(a=a.copy(),b=b.copy(),poles=p.copy(),
            method=method,rtol=rtol,maxiter=maxiter),max(*a.shape,*b.shape,1))
        return PolePlacementResult(_result(out,'out_gain_matrix'),_result(out,'out_requested_poles'),
            int(out['out_nb_iter']),float(out['out_rtol']),float(out['out_det_transfer']))

    def _partial_forward(self,name,b,a,tol,rtype):
        b,a,category=_pair(b,a)
        out=self._tool_call('signal_partial_fraction',name+'_'+category,
            dict(b=b.copy(),a=a.copy(),tol=tol,rtype=rtype),max(b.size,a.size,1))
        return tuple(_result(out,'out_'+n) for n in ('residues','poles','direct'))

    def residue(self,b,a,tol=None,rtype=None):return self._partial_forward('residue',b,a,tol,rtype)
    def residuez(self,b,a,tol=None,rtype=None):return self._partial_forward('residuez',b,a,tol,rtype)

    def _partial_inverse(self,name,r,p,k,tol,rtype):
        r=np.asarray(_vector(r,'r'),dtype=complex).copy();p=np.asarray(_vector(p,'p'),dtype=complex).copy()
        k=None if k is None else _vector(k,'k').copy()
        suffix='complex' if k is None or np.iscomplexobj(k) else 'real_direct'
        out=self._tool_call('signal_partial_fraction',name+'_'+suffix,
            dict(r=r,p=p,k=k,tol=tol,rtype=rtype),r.size+(0 if k is None else k.size)+1)
        return _result(out,'out_b'),_result(out,'out_a')

    def invres(self,r,p,k=None,tol=None,rtype=None):return self._partial_inverse('invres',r,p,k,tol,rtype)
    def invresz(self,r,p,k=None,tol=None,rtype=None):return self._partial_inverse('invresz',r,p,k,tol,rtype)

    def unique_roots(self,p,tol=None,rtype=None):
        p=_vector(p,'p').copy();name='unique_roots_'+('complex' if np.iscomplexobj(p) else 'real')
        out=self._tool_call('signal_unique_roots',name,dict(p=p,tol=tol,rtype=rtype),p.size)
        return _result(out,'roots'),_result(out,'multiplicities').astype(np.intp)

    def chirp(self,t,f0,t1,f1,method=None,phi=None,vertex_zero=None,*,complex=False):
        t,shape=_times(t);name='chirp_complex' if _flag(complex,'complex') else 'chirp'
        out=self._tool_call('signal_waveforms',name,dict(t=t,f0=f0,t1=t1,f1=f1,method=method,
            phi=phi,vertex_zero=vertex_zero),t.size)
        return _result(out,'value').reshape(shape)

    def chirp_complex(self,t,f0,t1,f1,method=None,phi=None,vertex_zero=None):
        return self.chirp(t,f0,t1,f1,method,phi,vertex_zero,complex=True)

    def sweep_poly(self,t,poly,phi=None):
        t,shape=_times(t);poly=_vector(poly,'poly',real=True).copy()
        out=self._tool_call('signal_waveforms','sweep_poly',dict(t=t,poly=poly,phi=phi),t.size)
        return _result(out,'value').reshape(shape)

    def gausspulse(self,t,fc=None,bw=None,bwr=None,retquad=False,retenv=False):
        t,shape=_times(t);_flag(retquad,'retquad');_flag(retenv,'retenv')
        out=self._tool_call('signal_waveforms','gausspulse',dict(t=t,fc=fc,bw=bw,bwr=bwr),t.size)
        values=[_result(out,'value').reshape(shape)]
        if retquad:values.append(_result(out,'quadrature').reshape(shape))
        if retenv:values.append(_result(out,'envelope').reshape(shape))
        return values[0] if len(values)==1 else tuple(values)

    def gausspulse_cutoff(self,fc=None,bw=None,bwr=None,tpr=None):
        return self._tool_call('signal_waveforms','gausspulse_cutoff',dict(fc=fc,bw=bw,bwr=bwr,tpr=tpr))['value']

    def _periodic(self,name,t,fraction):
        t=np.asarray(t);fraction=np.asarray(fraction)
        if t.dtype.kind not in 'iuf' or fraction.dtype.kind not in 'iuf':raise TypeError('phases and fractions must be real')
        key='width' if name=='sawtooth' else 'duty'
        if fraction.ndim:
            t,fraction=np.broadcast_arrays(t,fraction);shape=t.shape
            values=dict(t=t.reshape(-1).copy(),**{key:fraction.reshape(-1).copy()});suffix='array'
        else:shape=t.shape;values=dict(t=t.reshape(-1).copy(),**{key:float(fraction)});suffix='scalar'
        return _result(self._tool_call('signal_periodic',name+'_'+suffix,values,t.size),'value').reshape(shape)

    def sawtooth(self,t,width=1.):return self._periodic('sawtooth',t,width)
    def square(self,t,duty=.5):return self._periodic('square',t,duty)

    def unit_impulse(self,shape,idx=None):
        dimensions=(_count(shape,'shape'),) if isinstance(shape,(int,np.integer)) else tuple(_count(v,'shape') for v in shape)
        if len(dimensions) not in (1,2):raise ValueError('native impulses support one or two dimensions')
        centered=idx=='mid' if isinstance(idx,str) else False
        if isinstance(idx,str) and not centered:raise ValueError('idx string must be mid')
        if idx is None or centered:indices=None
        elif len(dimensions)==1:indices=_count(idx,'idx')+1
        else:indices=_indices(idx,'idx')
        options=dict(centered=centered,idx=indices)
        if len(dimensions)==1:options['n']=dimensions[0]
        else:options['shape']=np.array(dimensions,dtype=np.intc)
        return _result(self._tool_call('signal_periodic','unit_impulse_'+str(len(dimensions))+'d',options,
            dict(value=dimensions)),'value')

    def find_peaks(self,x,height=None,threshold=None,distance=None,prominence=None,width=None,
                   wlen=None,rel_height=None,plateau_size=None):
        x=_vector(x,'x',real=True).copy();options=dict(x=x,wlen=wlen,rel_height=rel_height)
        if distance is not None:options['distance']=_count(distance,'distance',minimum=1)
        requested={}
        for name,bounds in dict(height=height,threshold=threshold,prominence=prominence,width=width,plateau_size=plateau_size).items():
            requested[name]=bounds is not None
            if bounds is None:continue
            pair=bounds if isinstance(bounds,(tuple,list)) and len(bounds)==2 else (bounds,None)
            options[name+'_open']=True
            for side,value in zip(('min','max'),pair):
                if value is None:continue
                a=np.asarray(value)
                if a.dtype.kind not in 'iuf':raise TypeError(name+' bounds must be real')
                if a.ndim:
                    options[name+'_'+side+'_samples']=_vector(a,name,real=True).copy()
                else:options[name+'_'+side]=_count(value,name) if name=='plateau_size' else float(value)
        out=self._tool_call('signal_peaks','find_peaks',options,x.size)
        groups=dict(height=('peak_heights',),threshold=('left_thresholds','right_thresholds'),
            prominence=('prominences','left_bases','right_bases'),width=('widths','width_heights','left_ips','right_ips'),
            plateau_size=('plateau_sizes','left_edges','right_edges'))
        if requested['width']:requested['prominence']=True
        properties={}
        for name,fields in groups.items():
            if not requested[name]:continue
            for field in fields:
                value=_result(out,'out_'+field)
                if field in ('left_bases','right_bases','left_edges','right_edges','left_ips','right_ips'):value=value-1
                if field in ('left_bases','right_bases','left_edges','right_edges'):value=value.astype(np.intp)
                properties[field]=value
        return (_result(out,'out_peaks')-1).astype(np.intp),properties

    def peak_prominences(self,x,peaks,wlen=None):
        x=_vector(x,'x',real=True).copy();peaks=_indices(peaks,'peaks')
        out=self._tool_call('signal_peaks','peak_prominences',dict(x=x,peaks=peaks,wlen=wlen),peaks.size)
        return _result(out,'prominences'),(_result(out,'left_bases')-1).astype(np.intp),(_result(out,'right_bases')-1).astype(np.intp)

    def peak_widths(self,x,peaks,rel_height=None,prominence_data=None,wlen=None):
        x=_vector(x,'x',real=True).copy();peaks=_indices(peaks,'peaks');options=dict(x=x,peaks=peaks,rel_height=rel_height,wlen=wlen)
        if prominence_data is not None:
            if len(prominence_data)!=3:raise ValueError('prominence_data must have three arrays')
            options.update(prominences=_vector(prominence_data[0],'prominences',real=True).copy(),
                left_bases=_indices(prominence_data[1],'left_bases'),right_bases=_indices(prominence_data[2],'right_bases'))
        out=self._tool_call('signal_peaks','peak_widths',options,peaks.size)
        return tuple(_result(out,n)-(1 if n in ('left_ips','right_ips') else 0) for n in ('widths','width_heights','left_ips','right_ips'))
