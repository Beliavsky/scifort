# SPDX-License-Identifier: MIT
"""SciFort operator conventions above generated callback and array interfaces."""
from typing import NamedTuple
import numpy as np


MATRIXFREE_GROUPS=tuple(prefix+category for prefix in
    ('operator_id_','operator_svd_','spectral_dense_','spectral_operator_',
     'rank_dense_','rank_operator_') for category in ('real','complex'))


class LinearOperator(NamedTuple):
    """Caller-owned products; rmatvec computes the conjugate transpose action."""
    shape: tuple
    matvec: object
    rmatvec: object
    dtype: np.dtype


class MatrixFree:
    """Select dense or callback methods without importing SciPy at runtime."""

    @staticmethod
    def _operator(value,adjoint=True):
        try:
            shape=tuple(value.shape);dtype=value.dtype;forward=value.matvec
            if dtype is None:raise TypeError('operator dtype must be explicit')
            dtype=np.dtype(dtype)
        except (AttributeError,TypeError) as error:
            raise TypeError('operator requires shape, numeric dtype and matvec') from error
        if len(shape)!=2:raise ValueError('operator shape must have two dimensions')
        dims=[]
        for extent in shape:
            if isinstance(extent,(bool,np.bool_)) or not isinstance(extent,(int,np.integer)):
                raise TypeError('operator dimensions must be integers')
            if extent<0:raise ValueError('operator dimensions must be nonnegative')
            dims.append(int(extent))
        if dtype.kind not in 'biufc':raise TypeError('operator dtype must be numeric')
        if not callable(forward):raise TypeError('matvec must be callable')
        reverse=getattr(value,'rmatvec',None)
        if adjoint and not callable(reverse):raise TypeError('rmatvec must be callable')
        return LinearOperator(tuple(dims),forward,reverse,
                              np.dtype(np.complex128 if dtype.kind=='c' else np.float64))

    def operator(self,shape,matvec,rmatvec=None,*,dtype=float):
        """Create a caller-owned operator; rank estimation permits no adjoint.

        Products receive a read-only vector and return a numeric vector. Shape
        and dtype are explicit; construction never calls the user's products.
        """
        return self._operator(LinearOperator(shape,matvec,rmatvec,dtype),adjoint=False)

    def _operator_options(self,seed,oversampling):
        return dict(seed=None if seed is None else self._estimator_seed(seed),
                    oversampling=None if oversampling is None else
                    self._factor_index(oversampling,'oversampling'))

    def interp_decomp_operator(self,operator,eps_or_k,*,seed=None,oversampling=None,
                               verification_probes=None,return_skeleton=False,return_error=False):
        """Return operator ID with zero-based indices and sampled Frobenius stopping.

        Integer targets return (idx,proj); floating targets return (k,idx,proj).
        Requested skeleton and error are appended, in that order. Error and
        verification_probes apply to floating targets only. Neither is a bound.
        """
        op=self._operator(operator);m,n=op.shape
        fixed,target=self._id_target(eps_or_k,op.shape)
        skeleton=self._map_bool(return_skeleton,'return_skeleton')
        error=self._map_bool(return_error,'return_error')
        if fixed and (verification_probes is not None or error):
            raise ValueError('verification_probes and return_error require a floating tolerance')
        options=self._operator_options(seed,oversampling)
        options.update(m=m,n=n,matvec=op.matvec,rmatvec=op.rmatvec,
                       cap=target if fixed else min(m,n),want_skeleton=int(skeleton))
        if fixed:options['k']=target
        else:
            options.update(eps=target,want_error=int(error),verification_probes=
                None if verification_probes is None else self._factor_index(verification_probes,'verification_probes'))
        category='complex' if op.dtype.kind=='c' else 'real'
        result=self._structure_call('operator_id_'+category,'id_fixed' if fixed else 'id_adaptive',**options)
        k=target if fixed else result['k']
        values=(result['idx'].astype(np.intp)-1,result['proj'][:k,:n-k].copy(order='F'))
        if not fixed:values=(k,)+values
        if skeleton:values+=(result['skeleton'][:,:k].copy(order='F'),)
        if error:values+=(result['estimated_error'],)
        return values

    def interpolative_svd_operator(self,operator,eps_or_k,*,seed=None,oversampling=None,
                                   verification_probes=None,return_error=False):
        """Return (U,s,V), optionally sampled error, for a matrix-free operator.

        Floating targets use sampled relative Frobenius residuals. V contains
        right singular vectors, so reconstruction is (U*s) @ V.conj().T.
        """
        op=self._operator(operator);fixed,target=self._id_target(eps_or_k,op.shape)
        error=self._map_bool(return_error,'return_error')
        if fixed and (verification_probes is not None or error):
            raise ValueError('verification_probes and return_error require a floating tolerance')
        options=self._operator_options(seed,oversampling)
        options.update(m=op.shape[0],n=op.shape[1],matvec=op.matvec,rmatvec=op.rmatvec,
                       cap=target if fixed else min(op.shape))
        if fixed:options['k']=target
        else:
            options.update(eps=target,want_error=int(error),verification_probes=
                None if verification_probes is None else self._factor_index(verification_probes,'verification_probes'))
        category='complex' if op.dtype.kind=='c' else 'real'
        result=self._structure_call('operator_svd_'+category,'svd_fixed' if fixed else 'svd_adaptive',**options)
        k=target if fixed else result['k']
        values=(result['u'][:,:k].copy(order='F'),result['s'][:k].copy(),result['v'][:,:k].copy(order='F'))
        if error:values+=(result['estimated_error'],)
        return values

    def _estimator_input(self,value,adjoint=True):
        if hasattr(value,'matvec'):return self._operator(value,adjoint)
        return self._structure_array(value,'a',(2,))

    @staticmethod
    def _as_operator(value):
        if isinstance(value,LinearOperator):return value
        return LinearOperator(value.shape,lambda x:value@x,lambda x:value.conj().T@x,value.dtype)

    def _estimator_seed(self,seed):
        if seed is None:raise TypeError('seed must be an explicit int64 integer')
        seed=self._factor_index(seed,'seed')
        if not -(2**63)<=seed<2**63:raise OverflowError('seed must fit signed int64')
        return seed

    def estimate_spectral_norm(self,a,its=None,*,seed=20261110,start=None):
        """Estimate the 2-norm; its>=0 defaults to 20, with an explicit local seed."""
        return self._spectral_estimate(a,None,its,seed,start)

    def estimate_spectral_norm_diff(self,a,b,its=None,*,seed=20261110,start=None):
        """Estimate ||A-B||_2; accept dense inputs, operators or a mixture."""
        if b is None:raise TypeError('b must be a matrix or operator')
        return self._spectral_estimate(a,b,its,seed,start)

    def _spectral_estimate(self,a,b,its,seed,start):
        a=self._estimator_input(a);b=None if b is None else self._estimator_input(b)
        if b is not None and a.shape!=b.shape:raise ValueError('a and b must have matching shapes')
        operator=isinstance(a,LinearOperator) or isinstance(b,LinearOperator)
        complex_values=a.dtype.kind=='c' or (b is not None and b.dtype.kind=='c')
        category='complex' if complex_values else 'real'
        options=dict(seed=self._estimator_seed(seed),
                     its=None if its is None else self._factor_index(its,'its'),start=start)
        method='estimate_spectral_norm'+('_diff' if b is not None else '')
        if operator:
            aa=self._as_operator(a);options.update(m=aa.shape[0],n=aa.shape[1])
            method+='_operator'+('_complex' if complex_values else '')
            if b is None:options.update(matvec=aa.matvec,rmatvec=aa.rmatvec)
            else:
                bb=self._as_operator(b)
                options.update(matvec_a=aa.matvec,rmatvec_a=aa.rmatvec,matvec_b=bb.matvec,rmatvec_b=bb.rmatvec)
        else:
            arrays=self._structure_separate(a=a,b=b,start=start)
            options['a']=arrays['a'];options['start']=arrays['start']
            if b is not None:options['b']=arrays['b']
        return self._structure_call('spectral_'+('operator_' if operator else 'dense_')+category,
                                    method,**options)['estimate']

    def estimate_rank(self,a,eps,*,seed=20261110,oversampling=None):
        """Estimate rank by relative random image residuals; not a certified rank.

        oversampling>=1 is the consecutive rejected-probe count, default 8.
        A forward-only operator is sufficient. An explicit seed avoids global RNG.
        """
        a=self._estimator_input(a,adjoint=False);operator=isinstance(a,LinearOperator)
        category='complex' if a.dtype.kind=='c' else 'real'
        options=dict(eps=eps,seed=self._estimator_seed(seed),oversampling=None if oversampling is None
                     else self._factor_index(oversampling,'oversampling'))
        method='estimate_rank'
        if operator:
            options.update(m=a.shape[0],n=a.shape[1],mv=a.matvec)
            method+='_operator'+('_complex' if category=='complex' else '')
        else:options['a']=a
        return self._structure_call('rank_'+('operator_' if operator else 'dense_')+category,method,**options)['rank']
