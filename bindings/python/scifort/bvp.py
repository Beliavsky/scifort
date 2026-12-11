# SPDX-License-Identifier: MIT
"""Python conventions above generated real/complex boundary-value transports."""
import operator
import numpy as np
from .ode import _real,_complex


class BVPDenseSolution:
    """Retained native cubic interpolant, sharing its result's close lifetime."""
    def __init__(self,raw,handle,n):
        self._raw,self._handle,self._n=raw,handle,n

    def __call__(self,x,nu=0,extrapolate=True):
        points=_real(x,'x')
        if points.ndim>1:raise ValueError('query coordinates must be scalar or a vector')
        with self._handle._lock:
            if self._handle.closed:raise ValueError('boundary-value result is closed')
            value=self._raw.dense(self._handle,points.reshape(-1),operator.index(nu),
                                  int(bool(extrapolate)),n=self._n)
        if value.status:raise ValueError(f'native dense evaluation failed: status {value.status}')
        result=value.outputs['values']
        return result[:,0] if points.ndim==0 else result


class BVPResult:
    """Copied native solution fields and explicit ownership of dense evaluation.

    Native numerical failures retain their status/message and return success=False.
    Copied fields remain valid after close(); retained interpolation requires a live owner.
    """
    def __init__(self,raw,handle,has_parameters):
        self._raw,self._handle=raw,handle
        try:
            with handle._lock:
                info=self._checked(raw.info(handle)).outputs
                arrays=self._checked(raw.arrays(handle,**{k:info[k] for k in ('n','m','k','d','r','b')})).outputs
                codes=self._checked(raw.message(handle,l=info['l'])).outputs['codes']
            self.x,self.y,self.yp=arrays['x'],arrays['y'],arrays['yp']
            self.p=arrays['p'] if has_parameters else None
            self.rms_residuals,self.bc_residuals=arrays['rms'],arrays['boundary']
            self.status,self.success=info['native_status'],bool(info['success'])
            self.message=''.join(chr(int(c)) for c in codes)
            self.niter,self.nfev,self.njev=info['niter'],info['nfev'],info['njev']
            self.tol=info['tol']
            self.sol=BVPDenseSolution(raw,handle,info['n']) if info['dense'] else None
        except BaseException:
            handle.close()
            raise

    @staticmethod
    def _checked(value):
        if value.status:raise ValueError(f'native boundary-value transport failed: status {value.status}')
        return value

    @property
    def closed(self):return self._handle.closed

    def close(self):self._handle.close()

    def __enter__(self):
        if self.closed:raise ValueError('boundary-value result is closed')
        return self

    def __exit__(self,*exc):self.close()

    def __copy__(self):raise TypeError('boundary-value result ownership cannot be copied')

    def __deepcopy__(self,memo):return self.__copy__()

    def __reduce_ex__(self,protocol):raise TypeError('boundary-value results cannot be pickled')


class BVPSolvers:
    def __init__(self,real,complex_raw=None):
        self.real,self.complex=real,complex_raw

    def solve_bvp(self,fun,bc,x,y,p=None,S=None,fun_jac=None,bc_jac=None,tol=1e-3,
                  max_nodes=1000,verbose=0,bc_tol=None):
        """Solve native real/complex two-point boundary-value equations.

        Callbacks use SciPy argument ordering, omitting p when it was absent.
        Analytic fun_jac returns df_dy or (df_dy,df_dp); bc_jac returns two or three
        arrays. Inputs are independent read-only copies. verbose=0 is supported.
        The owned result exposes native work counts and boundary residuals as
        SciFort extensions; use close() or a context manager for prompt release.
        """
        for name,value in (('fun',fun),('bc',bc),('fun_jac',fun_jac),('bc_jac',bc_jac)):
            if (value is None and name in ('fun_jac','bc_jac')):continue
            if not callable(value):raise TypeError(f'{name} must be callable')
        if operator.index(verbose)!=0:raise ValueError('only verbose=0 is implemented')
        complex_state=np.iscomplexobj(y)
        raw=self.complex if complex_state else self.real
        if raw is None:raise ValueError('requested boundary-value solver interface is unavailable')
        convert=_complex if complex_state else _real
        initial=convert(y,'y',2)
        has_parameters=p is not None
        parameters=np.empty(0,dtype=complex if complex_state else float) if p is None else convert(p,'p',1)
        singular=np.empty((0,0),dtype=complex if complex_state else float) if S is None else convert(S,'S',2)
        def call(function,arguments,par):
            return function(*arguments,par) if has_parameters else function(*arguments)
        def equation(xx,yy,par):return call(fun,(xx,yy),par)
        def boundary(ya,yb,par):return call(bc,(ya,yb),par)
        def equation_jac(xx,yy,par):
            result=call(fun_jac,(xx,yy),par)
            if has_parameters:return result
            return result,np.empty((yy.shape[0],0,xx.size),dtype=initial.dtype)
        def boundary_jac(ya,yb,par):
            result=call(bc_jac,(ya,yb),par)
            if has_parameters:return result
            if not isinstance(result,(tuple,list)) or len(result)!=2:
                raise ValueError('bc_jac must return two arrays when p is absent')
            return (*result,np.empty((ya.size,0),dtype=initial.dtype))
        value=raw.solve(equation,boundary,equation_jac,boundary_jac,
            _real(x,'x',1),initial,parameters,singular,int(has_parameters),int(S is not None),
            int(fun_jac is not None),int(bc_jac is not None),int(bc_tol is not None),
            tol,tol if bc_tol is None else bc_tol,operator.index(max_nodes))
        if value.status:
            owner=value.outputs.get('handle')
            if owner is not None:owner.close()
            raise ValueError(f'native boundary-value construction failed: status {value.status}')
        return BVPResult(raw,value.outputs['handle'],has_parameters)
