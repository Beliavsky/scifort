# SPDX-License-Identifier: MIT
"""Python layouts and result conventions above generated native SVD/QR calls."""
from typing import NamedTuple
import numpy as np


class LeastSquaresResult(NamedTuple):
    """Native solution and numerical rank; residuals/singular values are not recomputed."""
    x: np.ndarray
    rank: int


class QRFactor(NamedTuple):
    """Caller-owned compact factors; pivots are zero-based, or None without pivoting."""
    af: np.ndarray
    tau: np.ndarray
    pivots: object


def _numeric(value,name,rank):
    array=np.asarray(value)
    if array.dtype.kind not in 'biufc':raise TypeError(f'{name} must contain numeric values')
    if array.ndim!=rank:raise ValueError(f'{name} must have rank {rank}')
    return array


class LinearAlgebra:
    """Native dense SVD/QR operations and unchanged access to earlier linalg helpers.

    New convenience methods return arrays/tuples and raise LinAlgError on native
    failure. The generated groups remain available for status and caller-buffer use.
    """
    def __init__(self,raw,svd_real,svd_complex,qr_real,qr_complex,qr_real_matrix,qr_complex_matrix):
        self._raw=raw
        self._svd={False:svd_real,True:svd_complex}
        self._qr={False:qr_real,True:qr_complex}
        self._qr_matrix={False:qr_real_matrix,True:qr_complex_matrix}

    def __getattr__(self,name):return getattr(self._raw,name)

    def __dir__(self):return sorted(set(super().__dir__())|set(dir(self._raw)))

    @staticmethod
    def _checked(value):
        if value.status:raise np.linalg.LinAlgError(f'native linear algebra failed: status {value.status}')
        return value.outputs

    def svd(self,a,full_matrices=True,compute_uv=True,*,max_sweeps=None):
        """Return U,s,Vh from native Jacobi SVD, or singular values when compute_uv=False."""
        a=_numeric(a,'a',2)
        if not compute_uv:return self.svdvals(a,max_sweeps=max_sweeps)
        m,n=a.shape;k=min(m,n)
        out=self._checked(self._svd[np.iscomplexobj(a)].svd(a,max_sweeps=max_sweeps,
            full_matrices=bool(full_matrices),k=k,nu=m if full_matrices else k,nv=n if full_matrices else k))
        return out['u'],out['s'],out['vh']

    def svdvals(self,a,*,max_sweeps=None):
        """Return all native singular values without constructing singular vectors."""
        a=_numeric(a,'a',2)
        return self._checked(self._svd[np.iscomplexobj(a)].svdvals(a,max_sweeps=max_sweeps,k=min(a.shape)))['s']

    def pinv(self,a,*,rtol=None,return_rank=False):
        """Return a native pseudoinverse, optionally paired with its numerical rank.

        Absolute cutoff selection and check_finite=False are not exposed. Omitted
        rtol preserves the native default; no separate singular-value call is made.
        """
        a=_numeric(a,'a',2)
        out=self._checked(self._svd[np.iscomplexobj(a)].pinv(a,want_rank=int(bool(return_rank)),rcond=rtol))
        return (out['ap'],out['rank']) if return_rank else out['ap']

    def matrix_rank(self,a,tol=None,*,max_sweeps=None):
        """SciFort extension: native numerical rank with optional absolute cutoff."""
        a=_numeric(a,'a',2)
        return self._checked(self._svd[np.iscomplexobj(a)].matrix_rank(a,tol=tol,max_sweeps=max_sweeps))['rank']

    def cond2(self,a,*,max_sweeps=None):
        """SciFort extension: native spectral condition number, including singular infinity."""
        a=_numeric(a,'a',2)
        return self._checked(self._svd[np.iscomplexobj(a)].cond2(a,max_sweeps=max_sweeps))['condition']

    def diagsvd(self,s,M,N):
        """Construct a real rectangular diagonal matrix, including permitted empty extents."""
        s=_numeric(s,'s',1)
        if np.iscomplexobj(s):raise TypeError('s must contain real values')
        return self._checked(self._svd[False].diagsvd(s,M,N))['d']

    def lstsq(self,a,b,cond=None,*,method='auto'):
        """Return LeastSquaresResult(x,rank) using native auto/qr/svd selection.

        This intentionally returns the native fields instead of SciPy's four-item
        tuple. method is a SciFort extension; residuals and singular values are not
        calculated in a second solve. Omitted cond preserves the native default.
        """
        a=_numeric(a,'a',2);b=np.asarray(b)
        if b.ndim not in (1,2):raise ValueError('b must be a vector or a matrix')
        b=_numeric(b,'b',b.ndim)
        complex_state=np.iscomplexobj(a) or np.iscomplexobj(b)
        group=(self._qr if b.ndim==1 else self._qr_matrix)[complex_state]
        if isinstance(method,str):method=method.strip()
        out=self._checked(group.lstsq(a,b,want_rank=1,rcond=cond,method=method))
        return LeastSquaresResult(out['x'],out['rank'])

    def svd_lstsq(self,a,b,rcond=None):
        """SciFort extension: solve with the native SVD backend and return x/rank."""
        a=_numeric(a,'a',2);b=np.asarray(b)
        if b.ndim not in (1,2):raise ValueError('b must be a vector or a matrix')
        b=_numeric(b,'b',b.ndim);vector=b.ndim==1
        out=self._checked(self._svd[np.iscomplexobj(a) or np.iscomplexobj(b)].svd_lstsq(
            a,b[:,None] if vector else b,want_rank=1,rcond=rcond))
        return LeastSquaresResult(out['x'][:,0] if vector else out['x'],out['rank'])

    @staticmethod
    def _qcols(shape,mode):
        if mode not in ('full','economic'):raise ValueError('mode must be full or economic')
        return shape[0] if mode=='full' else min(shape)

    def qr(self,a,mode='full',pivoting=False):
        """Return native Q,R and, with pivoting=True, a zero-based column permutation."""
        a=_numeric(a,'a',2)
        out=self._checked(self._qr[np.iscomplexobj(a)].qr(a,want_pivots=int(bool(pivoting)),
                          qcols=self._qcols(a.shape,mode)))
        return (out['q'],out['r'],out['pivots']-1) if pivoting else (out['q'],out['r'])

    def qr_factor(self,a,*,pivoting=False):
        """SciFort extension: return caller-owned compact QRFactor arrays."""
        a=_numeric(a,'a',2)
        out=self._checked(self._qr[np.iscomplexobj(a)].qr_factor(a,want_pivots=int(bool(pivoting)),k=min(a.shape)))
        return QRFactor(out['af'],out['tau'],out['pivots']-1 if pivoting else None)

    def qr_unpack(self,af,tau,*,mode='economic'):
        """SciFort extension: expand native compact QR arrays into Q and R."""
        af=_numeric(af,'af',2);tau=_numeric(tau,'tau',1)
        out=self._checked(self._qr[np.iscomplexobj(af) or np.iscomplexobj(tau)].qr_unpack(
            af,tau,qcols=self._qcols(af.shape,mode)))
        return out['q'],out['r']

    def qr_solve(self,af,tau,pivots,b,*,rcond=None,return_rank=False):
        """SciFort extension: solve tall/square compact QR systems; pivots are zero-based or None."""
        af=_numeric(af,'af',2);tau=_numeric(tau,'tau',1);b=np.asarray(b)
        if b.ndim not in (1,2):raise ValueError('b must be a vector or a matrix')
        b=_numeric(b,'b',b.ndim);n=af.shape[1]
        if pivots is None:indices=np.arange(1,n+1,dtype=np.int64)
        else:
            indices=np.asarray(pivots)
            if indices.ndim!=1 or indices.dtype.kind not in 'iu':raise TypeError('pivots must be an integer vector')
            if np.any(indices<0) or np.any(indices>=n):raise ValueError('pivots must be zero-based indices in [0,n)')
            indices=indices.astype(np.int64)+1
        group=(self._qr if b.ndim==1 else self._qr_matrix)[np.iscomplexobj(af) or np.iscomplexobj(tau) or np.iscomplexobj(b)]
        out=self._checked(group.qr_solve(af,tau,indices,b,want_rank=int(bool(return_rank)),rcond=rcond))
        return (out['x'],out['rank']) if return_rank else out['x']
