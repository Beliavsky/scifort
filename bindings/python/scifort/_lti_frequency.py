# SPDX-License-Identifier: MIT
"""Tuple conventions and ownership for generated native LTI frequency methods."""
import numpy as np
from ._filter_design import _capacity, _count, _field, _flag, _roots, _scalar, _vector
from ._state_space import _coefficients, _matrices

FREQUENCY_GROUPS=('signal_lti_frequency',)


def _grid(w,n):
    if w is None:
        count=_capacity(_count(n,'n',minimum=1));return dict(n=count),count
    w=_vector(w,'w',real=True).copy();return dict(w=w),w.size


def _system(system,discrete,dt):
    if not isinstance(system,(tuple,list)):raise TypeError('system must be a tuple or list')
    if discrete and dt is None:
        if len(system) in (3,4,5):system,dt=system[:-1],system[-1]
        elif len(system)==2:dt=1.
    if len(system) not in (2,3,4):raise ValueError('system must contain TF, ZPK or state-space data')
    if len(system)==2:
        values=_coefficients(*system,promote=True)
        if values['b'].ndim!=1:raise ValueError('SISO frequency methods require one numerator vector')
        suffix=('complex' if np.iscomplexobj(values['a']) else 'real')+'_tf'
    elif len(system)==3:
        values=_roots(*system);values['z']=values['z'].copy();values['p']=values['p'].copy()
        suffix='zpk_'+('c' if np.iscomplexobj(values['z']) else 'r')+('c' if np.iscomplexobj(values['k']) else 'r')
    else:
        values=_matrices(dict(zip('abcd',system)))
        suffix=('complex' if np.iscomplexobj(values['a']) else 'real')+'_ss'
    return values,suffix,dt


def _indices(value,name,maximum):
    if value is None:return None,maximum
    array=np.asarray(value)
    if array.ndim!=1 or array.dtype.kind not in 'iu':raise TypeError(name+' must be a vector of integer indices')
    if not array.size or np.any(array<0) or np.any(array>=maximum):raise ValueError(name+' indices are out of range')
    return array.astype(np.intc)+1,array.size


def _result_shapes(bode,count,nin=None,nout=None):
    shape=(count,) if nin is None else (nout,nin,count)
    fields=dict(magnitude=shape,phase=shape) if bode else dict(response=shape)
    return dict(frequencies=(count,),**fields)


def _result(out,bode):
    fields=('frequencies','magnitude','phase') if bode else ('frequencies','response')
    values=tuple(_field(out,n) for n in fields)
    return values if bode else (values[0],values[1].astype(complex,copy=False))


class MIMOFrequencyPlan:
    """SciFort extension: independently owned reusable Hessenberg/Schur reduction."""
    def __init__(self,owner,handle,nstates,ninputs,noutputs):
        self._owner=owner;self._handle=handle
        self._nstates=nstates;self._ninputs=ninputs;self._noutputs=noutputs

    @property
    def nstates(self):return self._nstates
    @property
    def ninputs(self):return self._ninputs
    @property
    def noutputs(self):return self._noutputs
    @property
    def closed(self):return self._handle.closed

    def close(self):self._handle.close()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()

    @property
    def actual_solver(self):
        code=self._owner._fd_call('signal_lti_frequency','plan_method',plan=self._handle)['value']
        try:return {0:'hessenberg',1:'schur'}[int(code)]
        except KeyError:raise RuntimeError('unrecognized native frequency solver') from None

    @property
    def analog_log_range(self):
        out=self._owner._fd_call('signal_lti_frequency','plan_analog_log_range',plan=self._handle,capacity1=2)
        return out['value'][:out['used1']].copy()

    def reduced_matrices(self):
        """Return independent copies of the native reduced H,B,C,D matrices."""
        shapes=((self.nstates,self.nstates),(self.nstates,self.ninputs),
                (self.noutputs,self.nstates),(self.noutputs,self.ninputs))
        values=[]
        for field,shape in zip(('h','br','cr','d'),shapes):
            out=self._owner._fd_call('signal_lti_frequency','plan_'+field,plan=self._handle,
                capacity1=_capacity(shape[0]),capacity2=_capacity(shape[1]))
            values.append(out['value'][:out['used1'],:out['used2']].copy())
        return tuple(values)

    def freqresp(self,w=None,n=10000,*,inputs=None,outputs=None):
        return self._owner.freqresp_mimo(self,w,n,inputs=inputs,outputs=outputs)
    def dfreqresp(self,w=None,n=10000,whole=False,*,dt=1.,inputs=None,outputs=None):
        return self._owner.dfreqresp_mimo(self,w,n,whole,dt=dt,inputs=inputs,outputs=outputs)
    def bode(self,w=None,n=100,*,inputs=None,outputs=None):
        return self._owner.bode_mimo(self,w,n,inputs=inputs,outputs=outputs)
    def dbode(self,w=None,n=100,*,dt=1.,inputs=None,outputs=None):
        return self._owner.dbode_mimo(self,w,n,dt=dt,inputs=inputs,outputs=outputs)


class LTIFrequency:
    """Frequency responses and Bode tuples backed by generated native adapters."""
    def _frequency(self,target,system,w,n,whole=False,dt=None):
        discrete=target.startswith('d');bode=target in ('bode','dbode')
        values,suffix,dt=_system(system,discrete,dt);options,count=_grid(w,n)
        options.update(values)
        if discrete:options['dt']=_scalar(dt,'dt',real=True)
        if target=='dfreqresp':options['whole']=_flag(whole,'whole')
        out=self._lti_call('signal_lti_frequency',target+'_'+suffix,options,_result_shapes(bode,count))
        return _result(out,bode)

    def freqresp(self,system,w=None,n=10000):return self._frequency('freqresp',system,w,n)
    def bode(self,system,w=None,n=100):return self._frequency('bode',system,w,n)
    def dfreqresp(self,system,w=None,n=10000,whole=False,*,dt=None):
        """Use SciPy tuples ending in dt, or a bare representation with explicit dt."""
        return self._frequency('dfreqresp',system,w,n,whole,dt)
    def dbode(self,system,w=None,n=100,*,dt=None):return self._frequency('dbode',system,w,n,dt=dt)

    def prepare_mimo_frequency(self,a,b,c,d,*,solver='hessenberg'):
        """SciFort extension: prepare an independently owned reusable frequency plan."""
        values=_matrices(dict(a=a,b=b,c=c,d=d));group='signal_lti_frequency'
        if not isinstance(solver,str):raise TypeError('solver must be a string')
        handle=self._fd_call(group,'plan_create')['handle']
        try:
            name='prepare_mimo_frequency_'+('complex' if np.iscomplexobj(values['a']) else 'real')
            self._fd_call(group,name,**values,solver=solver,destination=handle)
            return MIMOFrequencyPlan(self,handle,values['a'].shape[0],values['b'].shape[1],values['c'].shape[0])
        except BaseException:
            handle.close();raise

    def _mimo_frequency(self,target,system,w,n,whole=False,dt=1.,solver='auto',inputs=None,outputs=None):
        bode=target.startswith(('bode','dbode'));discrete=target.startswith('d')
        options,count=_grid(w,n)
        if isinstance(system,MIMOFrequencyPlan):
            if system._owner is not self:raise ValueError('frequency plan belongs to another API owner')
            options['plan']=system._handle;name=target+'_plan';nin=system.ninputs;nout=system.noutputs
        else:
            if not isinstance(system,(tuple,list)) or len(system)!=4:raise ValueError('MIMO requires an A,B,C,D tuple or plan')
            values=_matrices(dict(zip('abcd',system)));options.update(values,solver=solver)
            name=target+'_'+('complex' if np.iscomplexobj(values['a']) else 'real')
            nin=values['b'].shape[1];nout=values['c'].shape[0]
        ii,ni=_indices(inputs,'inputs',nin);oo,no=_indices(outputs,'outputs',nout)
        if ii is not None:options['inputs']=ii
        if oo is not None:options['outputs']=oo
        if discrete:options['dt']=_scalar(dt,'dt',real=True)
        if target=='dfreqresp_mimo':options['whole']=_flag(whole,'whole')
        out=self._lti_call('signal_lti_frequency',name,options,_result_shapes(bode,count,ni,no))
        return _result(out,bode)

    def freqresp_mimo(self,system,w=None,n=10000,*,solver='auto',inputs=None,outputs=None):
        """SciFort extension: return response arrays in output,input,frequency order."""
        return self._mimo_frequency('freqresp_mimo',system,w,n,solver=solver,inputs=inputs,outputs=outputs)
    def dfreqresp_mimo(self,system,w=None,n=10000,whole=False,*,dt=1.,solver='auto',inputs=None,outputs=None):
        """SciFort extension: digital MIMO frequency response in radians/sample."""
        return self._mimo_frequency('dfreqresp_mimo',system,w,n,whole,dt,solver,inputs,outputs)
    def bode_mimo(self,system,w=None,n=100,*,solver='auto',inputs=None,outputs=None):
        """SciFort extension: per-channel magnitude in dB and unwrapped phase in degrees."""
        return self._mimo_frequency('bode_mimo',system,w,n,solver=solver,inputs=inputs,outputs=outputs)
    def dbode_mimo(self,system,w=None,n=100,*,dt=1.,solver='auto',inputs=None,outputs=None):
        """SciFort extension: digital MIMO Bode output axis in radians/second."""
        return self._mimo_frequency('dbode_mimo',system,w,n,dt=dt,solver=solver,inputs=inputs,outputs=outputs)
