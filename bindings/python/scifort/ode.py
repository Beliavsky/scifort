# SPDX-License-Identifier: MIT
"""Python solver conventions above generated real and complex ODE transports."""
import operator
import warnings
import numpy as np
from ._runtime import OwnedHandle


def _real(value, name, rank=None):
    result = np.asarray(value)
    if result.dtype.kind not in 'biuf':
        raise TypeError(f'{name} must contain real numeric values')
    if rank is not None and result.ndim != rank:
        raise ValueError(f'{name} must have rank {rank}')
    return result


def _tolerance(value, name):
    if value is None:
        return ()
    value = _real(value,name)
    if value.ndim > 1:
        raise ValueError(f'{name} must be scalar or a vector')
    return value.reshape(-1)


def _complex(value, name, rank):
    result=np.asarray(value)
    if result.dtype.kind not in 'biufc':
        raise TypeError(f'{name} must contain numeric values')
    if result.ndim!=rank:
        raise ValueError(f'{name} must have rank {rank}')
    return result


class DenseSolution:
    """Retained native interpolant; shares its result's owner and close lifetime."""
    def __init__(self, raw, handle, n):
        self._raw, self._handle, self._n = raw, handle, n

    def __call__(self, times):
        points = _real(times,'times')
        if points.ndim > 1:
            raise ValueError('dense times must be scalar or a vector')
        with self._handle._lock:
            if self._handle.closed:
                raise ValueError('ODE result is closed')
            result = self._raw.dense(self._handle,points.reshape(-1),n=self._n)
        if result.status:
            raise ValueError(f'native dense evaluation failed: status {result.status}')
        states = result.outputs['states']
        return states[:,0] if points.ndim == 0 else states


class ODEResult:
    """Copied native results plus owned dense/grouped-event access.

    Use close() or a context manager for prompt release. Copied arrays remain
    valid after closing. Dense and grouped-event calls require a live owner.
    Native numerical failures return this object with success=False.
    """
    def __init__(self, raw, handle, *, complex_state=False):
        self._raw, self._handle = raw, handle
        try:
            with handle._lock:
                info = self._checked(raw.info(handle)).outputs
                if complex_state:
                    info=dict(info,family=3,d=0,imxer=-1,lenrw=0,leniw=0)
                self._info = info
                arrays = self._checked(raw.arrays(handle,n=info['n'],m=info['m'],
                    e=info['e'],k=info['k'])).outputs
                codes = self._checked(raw.message(handle,l=info['message_size'])).outputs['codes']
                tables = (dict(real_info=np.empty((4,0)),integer_info=np.empty((5,0),dtype=np.intc))
                          if complex_state else self._checked(raw.diagnostics(handle,d=info['d'])).outputs)
            self.t = arrays['times']
            self.y = arrays['states'] if info['family'] in (1,3) else arrays['states'].T.copy()
            self.status, self.success = info['native_status'], bool(info['success'])
            self.message = ''.join(chr(int(code)) for code in codes)
            for name in ('nfev','njev','nlu','nsteps','naccepted','nrejected','imxer','lenrw','leniw'):
                setattr(self,name,info[name])
            self.event_indices = arrays['event_indices']-1
            self.event_counts = arrays['event_counts']
            self.t_events = ([arrays['event_times'][self.event_indices==i].copy()
                              for i in range(info['k'])] if info['k'] else None)
            self.y_events = ([arrays['event_states'][:,self.event_indices==i].T.copy()
                              for i in range(info['k'])] if info['k'] else None)
            self.diagnostics = {name:tables['real_info'][i].copy()
                for i,name in enumerate(('hu','tcur','tolsf','tsw'))}
            self.diagnostics.update({name:tables['integer_info'][i].copy()
                for i,name in enumerate(('nst','nfe','nje','nqu','mused'))})
            self.sol = DenseSolution(raw,handle,info['n']) if info['dense'] else None
        except BaseException:
            handle.close()
            raise

    @staticmethod
    def _checked(result):
        if result.status:
            raise ValueError(f'ODE result transport failed: status {result.status}')
        return result

    @property
    def closed(self):
        return self._handle.closed

    def close(self):
        self._handle.close()

    def __copy__(self):
        raise TypeError('ODE result ownership cannot be copied')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('ODE results cannot be pickled')

    def __enter__(self):
        if self.closed:
            raise ValueError('ODE result is closed')
        return self

    def __exit__(self, *exc):
        self.close()

    def _event(self, index):
        index = operator.index(index)
        count = int(self.event_counts[index]) if 0<=index<self.event_counts.size else 0
        with self._handle._lock:
            if self.closed:
                raise ValueError('ODE result is closed')
            return self._checked(self._raw.event(self._handle,index+1,
                n=self._info['n'],p=count)).outputs

    def event_times_for(self, index):
        """SciFort extension: native grouping with a zero-based Python event index."""
        return self._event(index)['times']

    def event_states_for(self, index):
        """SciFort extension: grouped states as event rows, using a zero-based index."""
        return self._event(index)['states'].T.copy()


class ODESolvers:
    _methods = {'RK23':0,'RK45':1,'DOP853':2,'Radau':3,'BDF':4,'LSODA':5}

    def __init__(self, raw, complex_raw=None):
        self.raw = raw
        self.complex_raw = complex_raw

    def _result(self, value, complex_state=False):
        handle = value.outputs.get('handle')
        if value.status or handle is None:
            if handle is not None:
                handle.close()
            raise ValueError(f'ODE construction failed: transport status {value.status}')
        return ODEResult(self.complex_raw if complex_state else self.raw,handle,complex_state=complex_state)

    @staticmethod
    def _events(events, arguments):
        if events is None:
            return 0,(),(),(),lambda t,y:()
        single = callable(events)
        functions = (events,) if single else tuple(events)
        terminal, direction, limit = [], [], []
        for function in functions:
            if not callable(function):
                raise TypeError('events must be callable or a sequence of callables')
            flag = getattr(function,'terminal',False)
            if isinstance(flag,(bool,np.bool_)):
                terminal.append(int(flag))
                limit.append(int(flag))
            else:
                count = operator.index(flag)
                if count < 0:
                    raise ValueError('event terminal occurrence limit must be nonnegative')
                terminal.append(0)
                limit.append(count)
            direction.append(getattr(function,'direction',0.))
        def callback(t,y):
            return [function(t,y,*arguments) for function in functions]
        return (1 if single else 2) if functions else 0,terminal,direction,limit,callback

    def solve_ivp(self, fun, t_span, y0, method='RK45', t_eval=None, dense_output=False,
                  events=None, vectorized=False, args=None, *, rtol=1e-3, atol=1e-6,
                  first_step=None, max_step=np.inf, max_steps=100000, jac=None,
                  jac_sparsity=None, lband=None, uband=None, min_step=0., tcrit=None,
                  max_order_adams=None, max_order_bdf=None, print_switches=None,
                  max_hnil=None, output_limit=None, collect_output=False, jac_sparse=None):
        """Native solve_ivp; numerical failures retain native result statuses.

        max_steps and LSODA diagnostic/order/message controls are SciFort
        extensions. jac_sparse is a SciFort extension for state-dependent CSC
        Jacobians; it is mutually exclusive with jac.
        Complex initial states select RK23, RK45, DOP853 or BDF complex solvers.
        """
        if not callable(fun):
            raise TypeError('fun must be callable')
        if jac_sparse is not None:
            if not callable(jac_sparse):raise TypeError('jac_sparse must be callable')
            if jac is not None:raise ValueError('use only one of jac or jac_sparse')
        initial_input=np.asarray(y0)
        if initial_input.dtype.kind=='c':
            if self.complex_raw is None:
                raise TypeError('complex ODE transport is unavailable in this interface instance')
            if (lband is not None or uband is not None or min_step!=0 or tcrit is not None
                    or any(value is not None for value in
                           (max_order_adams,max_order_bdf,print_switches,max_hnil,output_limit))
                    or collect_output):
                raise ValueError('LSODA controls are unavailable for complex ODEs')
            return self._solve_complex(fun,t_span,initial_input,method,t_eval,dense_output,events,vectorized,args,
                rtol,atol,first_step,max_step,max_steps,jac,jac_sparsity,jac_sparse)
        if method not in self._methods:
            raise ValueError('unknown real ODE method')
        arguments = () if args is None else tuple(args)
        initial = _real(initial_input,'y0',1)
        span = _real(t_span,'t_span',1)
        if span.size != 2:
            raise ValueError('t_span must have two entries')
        def columns(t,y):
            return fun(t,y,*arguments)
        def rhs(t,y):
            if vectorized:
                value = _real(columns(t,y[:,None]),'vectorized RHS',2)
                if value.shape != (y.size,1):
                    raise ValueError('vectorized RHS must preserve state column shape')
                return value[:,0]
            return fun(t,y,*arguments)
        mode,term,directions,limits,event_callback = self._events(events,arguments)
        jac_mode, matrix = 0,np.empty((0,0))
        indptr, indices, data = np.empty(0,dtype=np.intc),np.empty(0,dtype=np.intc),()
        def jac_callback(t,y):
            return jac(t,y,*arguments)
        if jac is not None:
            if callable(jac):
                jac_mode = 1
            elif hasattr(jac,'tocsc'):
                sparse = jac.tocsc(copy=True)
                if sparse.shape != (initial.size,initial.size):
                    raise ValueError('constant CSC Jacobian must have shape (n,n)')
                jac_mode = 3
                indptr = np.asarray(sparse.indptr,dtype=np.int64)+1
                indices = np.asarray(sparse.indices,dtype=np.int64)+1
                data = sparse.data
            else:
                jac_mode, matrix = 2,_real(jac,'jac',2)
        pattern = np.empty((0,0),dtype=np.intc)
        if jac_sparsity is not None:
            source = jac_sparsity.toarray() if hasattr(jac_sparsity,'toarray') else jac_sparsity
            pattern = np.asarray(_real(source,'jac_sparsity',2)!=0,dtype=np.intc)
        has_controls = any(value is not None for value in
            (max_order_adams,max_order_bdf,print_switches,max_hnil))
        constructor=self.raw.solve
        extra={}
        if jac_sparse is not None:
            constructor=self.raw.solve_sparse
            jac_mode=4
            def sparse_callback(t,y):
                return self._csc_record(self.raw,jac_sparse(t,y,*arguments),False)
            extra['sparse_fun']=sparse_callback
        return self._result(constructor(fun=rhs,jac=jac_callback,vectorized_fun=columns,
            events_fun=event_callback,t_span=span,y0=initial,
            t_eval=() if t_eval is None else _real(t_eval,'t_eval',1),
            rtol=_tolerance(rtol,'rtol'),atol=_tolerance(atol,'atol'),
            event_terminal=np.asarray(term,dtype=np.int64),event_direction=directions,
            event_limit=np.asarray(limits,dtype=np.int64),
            jac_matrix=matrix,jac_pattern=pattern,indptr=indptr,indices=indices,data=data,
            tcrit=() if tcrit is None else _real(tcrit,'tcrit',1),method=self._methods[method],
            has_t_eval=int(t_eval is not None),dense_output=int(bool(dense_output)),
            vectorized=int(bool(vectorized)),event_mode=mode,jac_mode=jac_mode,
            has_pattern=int(jac_sparsity is not None),has_first_step=int(first_step is not None),
            first_step=0. if first_step is None else first_step,max_step=max_step,min_step=min_step,
            has_lband=int(lband is not None),lband=0 if lband is None else lband,
            has_uband=int(uband is not None),uband=0 if uband is None else uband,
            max_steps=max_steps,has_tcrit=int(tcrit is not None),has_lsoda_controls=int(has_controls),
            max_order_adams=12 if max_order_adams is None else max_order_adams,
            max_order_bdf=5 if max_order_bdf is None else max_order_bdf,
            print_switches=int(bool(print_switches)),max_hnil=0 if max_hnil is None else max_hnil,
            has_output_limit=int(output_limit is not None),output_limit=1 if output_limit is None else output_limit,
            collect_output=int(bool(collect_output)),**extra))

    @staticmethod
    def _csc_record(raw,value,complex_state):
        if isinstance(value,OwnedHandle):return value
        if not callable(getattr(value,'tocsc',None)):
            raise TypeError('jac_sparse must return a sparse matrix or a matching owned CSC record')
        source=value.tocsc(copy=True)
        for operation in ('sum_duplicates','sort_indices'):
            method=getattr(source,operation,None)
            if callable(method):method()
        if len(source.shape)!=2:raise ValueError('sparse Jacobian must be a matrix')
        pointers=np.asarray(source.indptr)
        indices=np.asarray(source.indices)
        if pointers.dtype.kind not in 'iu' or indices.dtype.kind not in 'iu':
            raise TypeError('sparse matrix pointers/indices must be integers')
        data=(_complex(source.data,'jac_sparse.data',1) if complex_state else
              _real(source.data,'jac_sparse.data',1))
        result=raw.csc_make(source.shape[0],source.shape[1],pointers.astype(np.int64)+1,
                            indices.astype(np.int64)+1,data)
        handle=result.outputs.get('handle')
        if result.status or handle is None:
            if handle is not None:handle.close()
            raise ValueError(f'CSC record creation failed: status {result.status}')
        return handle

    def _solve_complex(self,fun,t_span,y0,method,t_eval,dense_output,events,vectorized,args,
                       rtol,atol,first_step,max_step,max_steps,jac,jac_sparsity,jac_sparse=None):
        methods={'RK23':0,'RK45':1,'DOP853':2,'BDF':3}
        if method not in methods:
            raise ValueError('complex states require RK23, RK45, DOP853 or BDF')
        arguments=() if args is None else tuple(args)
        initial=_complex(y0,'y0',1)
        span=_real(t_span,'t_span',1)
        if span.size!=2:
            raise ValueError('t_span must have two entries')
        def columns(t,y):
            return fun(t,y,*arguments)
        def rhs(t,y):
            if vectorized:
                value=_complex(columns(t,y[:,None]),'vectorized RHS',2)
                if value.shape!=(y.size,1):
                    raise ValueError('vectorized RHS must preserve state column shape')
                return value[:,0]
            return fun(t,y,*arguments)
        mode,terminal,directions,limits,event_callback=self._events(events,arguments)
        jac_mode,matrix=0,np.empty((0,0),dtype=complex)
        indptr,indices,data=np.empty(0,dtype=np.intc),np.empty(0,dtype=np.intc),np.empty(0,dtype=complex)
        def jac_callback(t,y):
            return jac(t,y,*arguments)
        if jac is not None:
            if callable(jac):
                jac_mode=1
            elif hasattr(jac,'tocsc'):
                source=jac.tocsc(copy=True)
                if source.shape!=(initial.size,initial.size):
                    raise ValueError('constant CSC Jacobian must have shape (n,n)')
                jac_mode=3
                indptr=np.asarray(source.indptr,dtype=np.int64)+1
                indices=np.asarray(source.indices,dtype=np.int64)+1
                data=source.data
            else:
                jac_mode,matrix=2,_complex(jac,'jac',2)
        pattern=np.empty((0,0),dtype=np.intc)
        if jac_sparsity is not None:
            source=jac_sparsity.toarray() if hasattr(jac_sparsity,'toarray') else jac_sparsity
            pattern=np.asarray(_real(source,'jac_sparsity',2)!=0,dtype=np.intc)
        constructor=self.complex_raw.solve
        extra={}
        if jac_sparse is not None:
            constructor=self.complex_raw.solve_sparse
            jac_mode=4
            def sparse_callback(t,y):
                return self._csc_record(self.complex_raw,jac_sparse(t,y,*arguments),True)
            extra['sparse_fun']=sparse_callback
        value=constructor(fun=rhs,jac=jac_callback,vectorized_fun=columns,
            events_fun=event_callback,t_span=span,y0=initial,
            t_eval=() if t_eval is None else _real(t_eval,'t_eval',1),
            rtol=_tolerance(rtol,'rtol'),atol=_tolerance(atol,'atol'),
            event_terminal=np.asarray(terminal,dtype=np.int64),event_direction=directions,
            event_limit=np.asarray(limits,dtype=np.int64),jac_matrix=matrix,jac_pattern=pattern,
            indptr=indptr,indices=indices,data=data,method=methods[method],
            has_t_eval=int(t_eval is not None),dense_output=int(bool(dense_output)),
            vectorized=int(bool(vectorized)),event_mode=mode,jac_mode=jac_mode,
            has_pattern=int(jac_sparsity is not None),has_first_step=int(first_step is not None),
            first_step=0. if first_step is None else first_step,max_step=max_step,max_steps=max_steps,**extra)
        return self._result(value,complex_state=True)

    def odeint_result(self, func, y0, t, args=(), Dfun=None, col_deriv=False,
                      full_output=False, ml=None, mu=None, rtol=None, atol=None,
                      tcrit=None, h0=0., hmax=0., hmin=0., ixpr=False, mxstep=0,
                      mxhnil=0, mxordn=0, mxords=0, printmessg=False, tfirst=False):
        """SciFort extension: owned native odeint result with explicit success/status."""
        if not callable(func):
            raise TypeError('func must be callable')
        if Dfun is not None and not callable(Dfun):
            raise TypeError('Dfun must be callable')
        arguments = tuple(args)
        def rhs(time,state):
            return func(time,state,*arguments) if tfirst else func(state,time,*arguments)
        def jac(time,state):
            return Dfun(time,state,*arguments) if tfirst else Dfun(state,time,*arguments)
        return self._result(self.raw.odeint(fun=rhs,jac=jac,y0=_real(y0,'y0',1),
            times=_real(t,'t',1),rtol=_tolerance(rtol,'rtol'),atol=_tolerance(atol,'atol'),
            tcrit=() if tcrit is None else _real(tcrit,'tcrit',1),tfirst=int(bool(tfirst)),
            has_jac=int(Dfun is not None),col_deriv=int(bool(col_deriv)),
            has_ml=int(ml is not None),ml=0 if ml is None else ml,
            has_mu=int(mu is not None),mu=0 if mu is None else mu,mxstep=mxstep,
            has_tcrit=int(tcrit is not None),mxordn=mxordn,mxords=mxords,
            full_output=int(bool(full_output)),ixpr=int(bool(ixpr)),mxhnil=mxhnil,
            printmessg=int(bool(printmessg)),h0=h0,hmax=hmax,hmin=hmin))

    def odeint(self, *args, **kwargs):
        """SciPy-style copied states, or (states, diagnostics) with full_output=True."""
        with self.odeint_result(*args,**kwargs) as result:
            if not result.success:
                warnings.warn(result.message,RuntimeWarning,stacklevel=2)
            if kwargs.get('full_output',False) or len(args)>6 and args[6]:
                info = dict(result.diagnostics,message=result.message,imxer=result.imxer,
                    lenrw=result.lenrw,leniw=result.leniw,native_status=result.status)
                return result.y,info
            return result.y
