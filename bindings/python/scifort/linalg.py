# SPDX-License-Identifier: MIT
"""Python layouts and result conventions above generated native SVD/QR calls."""
from typing import NamedTuple
import numpy as np
from ._structured_matrices import StructuredMatrices
from ._matrix_products import MatrixProducts
from ._factor_edits import FactorEdits
from ._factor_maps import FactorMaps
from ._structure_solves import StructureSolves
from ._interpolative import Interpolative
from ._matrixfree import MatrixFree


class LeastSquaresResult(NamedTuple):
    """Native solution and numerical rank; residuals/singular values are not recomputed."""
    x: np.ndarray
    rank: int


class QRFactor(NamedTuple):
    """Caller-owned compact factors; pivots are zero-based, or None without pivoting."""
    af: np.ndarray
    tau: np.ndarray
    pivots: object


class BandedLUFactor(NamedTuple):
    """SciFort extension: caller-owned band LU, zero-based row swaps and bandwidths."""
    lu: np.ndarray
    pivots: np.ndarray
    lower: int
    upper: int


class ToeplitzSolveResult(NamedTuple):
    """SciFort extension: solution plus whether native pivoted dense LU was used."""
    x: np.ndarray
    used_dense: bool


class PolarResult(NamedTuple):
    """SciFort extension: polar factors and the native reconstruction diagnostics."""
    u: np.ndarray
    p: np.ndarray
    residual: float
    orthogonality: float


class ExpmResult(NamedTuple):
    """SciFort extension: exponential and native scaling count (None for a batch)."""
    x: np.ndarray
    scalings: object


class FrechetResult(NamedTuple):
    """SciFort extension: derivative diagnostics; expm is None when not requested."""
    expm: object
    frechet: np.ndarray
    terms: int
    scalings: int


class MatrixResidualResult(NamedTuple):
    """SciFort extension: matrix result and native reconstruction residual."""
    x: np.ndarray
    residual: float


class RiccatiResult(NamedTuple):
    """SciFort extension: stabilizing solution and native convergence diagnostics."""
    x: np.ndarray
    iterations: int
    residual: float


class GeneralizedSchurResult(NamedTuple):
    """SciFort extension: factors, homogeneous eigenvalues and optional selected count."""
    aa: np.ndarray
    bb: np.ndarray
    q: np.ndarray
    z: np.ndarray
    alpha: np.ndarray
    beta: np.ndarray
    sdim: object


class OrderedFactors(NamedTuple):
    """SciFort extension: independently owned reordered factors and selected count."""
    aa: np.ndarray
    bb: np.ndarray
    q: np.ndarray
    z: np.ndarray
    sdim: int


class SubspaceBasis(NamedTuple):
    """SciFort extension: an owning basis and its dimension (rank or nullity)."""
    basis: np.ndarray
    dimension: int


class FunmResult(NamedTuple):
    """SciFort extension: matrix value and commutation defect, not an error bound."""
    x: np.ndarray
    commutator_residual: float


class MatrixSignResult(NamedTuple):
    """SciFort extension: matrix sign and native Newton diagnostics."""
    x: np.ndarray
    iterations: int
    residual: float


class MatrixLogResult(NamedTuple):
    """SciFort extension: principal logarithm and native series diagnostics."""
    x: np.ndarray
    residual: float
    square_roots: int
    terms: int


class ExpmConditionResult(NamedTuple):
    """SciFort extension: relative Frobenius condition estimate and native iterations."""
    value: float
    iterations: int


def _numeric(value,name,rank):
    array=np.asarray(value)
    if array.dtype.kind not in 'biufc':raise TypeError(f'{name} must contain numeric values')
    if array.ndim!=rank:raise ValueError(f'{name} must have rank {rank}')
    return array


class LinearAlgebra(StructuredMatrices,MatrixProducts,FactorEdits,FactorMaps,StructureSolves,Interpolative,MatrixFree):
    """Native dense SVD/QR operations and unchanged access to earlier linalg helpers.

    New convenience methods return arrays/tuples and raise LinAlgError on native
    failure. The generated groups remain available for status and caller-buffer use.
    """
    _matrix_numeric=staticmethod(_numeric)
    def __init__(self,raw,svd_real,svd_complex,qr_real,qr_complex,qr_real_matrix,qr_complex_matrix,
                 *,decompositions=None):
        self._raw=raw
        self._svd={False:svd_real,True:svd_complex}
        self._qr={False:qr_real,True:qr_complex}
        self._qr_matrix={False:qr_real_matrix,True:qr_complex_matrix}
        self._decompositions=decompositions or {}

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
        """Construct a typed rectangular diagonal matrix, optionally with one batch axis.

        Real vectors retain the original finite-value requirement. Generated typed
        groups add integer/complex and batch routes without changing s/M/N keywords.
        """
        values=np.asarray(s)
        if 'svd_diagonal_r' in self._decompositions:
            if values.ndim==1 and values.dtype.kind=='f' and not np.all(np.isfinite(values)):
                raise np.linalg.LinAlgError('native linear algebra failed: nonfinite diagonal')
            return self._typed_diagsvd(s,M,N)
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

    def lu(self,a,permute_l=False,check_finite=True,*,p_indices=False):
        """Return native rectangular LU factors, optionally permuting L or indexing P.

        Permutation indices are zero-based and satisfy a = l[indices,:] @ u.
        Empty and singular inputs retain native support.
        """
        a=_numeric(a,'a',2)
        group=self._decompositions['lu_complex' if np.iscomplexobj(a) else 'lu_real']
        k=min(a.shape)
        if permute_l:
            out=self._checked(group.lu_permuted(a,check_finite=check_finite,k=k))
            return out['pl'],out['u']
        if p_indices:
            out=self._checked(group.lu_indices(a,check_finite=check_finite,k=k))
            return out['perm']-1,out['l'],out['u']
        out=self._checked(group.lu(a,check_finite=check_finite,k=k))
        return out['p'],out['l'],out['u']

    def _eigen(self,a,b,left,right,homogeneous,method,values_only):
        a=_numeric(a,'a',2)
        options={}
        if b is None:
            if method!='auto':raise ValueError('method selection requires a generalized eigenproblem')
            group=self._decompositions['eig_complex' if np.iscomplexobj(a) else 'eig_real']
            inputs=(a,)
        else:
            b=_numeric(b,'b',2)
            categories=('c' if np.iscomplexobj(a) else 'r')+('c' if np.iscomplexobj(b) else 'r')
            group=self._decompositions['generalized_eig_'+categories]
            inputs=(a,b)
            options.update(method=method,want_alpha=int(bool(homogeneous)),want_beta=int(bool(homogeneous)))
        if values_only:
            out=self._checked(group.eigvals(*inputs,**options))
        else:
            out=self._checked(group.eig(*inputs,want_vl=int(bool(left)),want_vr=int(bool(right)),**options))
        w=out['w']
        if homogeneous:
            w=np.stack((out['alpha'],out['beta'])) if b is not None else np.stack((w,np.ones_like(w)))
        if not left and not right:return w
        return (w,*([out['vl']] if left else []),*([out['vr']] if right else []))

    def eig(self,a,b=None,left=False,right=True,homogeneous_eigvals=False,*,method='auto'):
        """Return native ordinary/generalized eigenvalues and selected eigenvectors.

        Matrix order is limited by the native solver to 0..40. Generalized method
        selection (auto/iterative/inverse) is a SciFort extension. Eigenvalue order
        is unspecified; left/right vectors are normalized by the native solver.
        """
        return self._eigen(a,b,left,right,homogeneous_eigvals,method,False)

    def eigvals(self,a,b=None,homogeneous_eigvals=False,*,method='auto'):
        """Return native eigenvalues without requesting eigenvectors; order 0..40."""
        return self._eigen(a,b,False,False,homogeneous_eigvals,method,True)

    def _hermitian(self,a,b,lower,values_only,subset_by_index,subset_by_value,problem_type,max_iterations):
        a=_numeric(a,'a',2)
        if b is not None:b=_numeric(b,'b',2)
        if isinstance(problem_type,(bool,np.bool_)) or not isinstance(problem_type,(int,np.integer)):
            raise TypeError('type must be 1, 2 or 3')
        if problem_type not in (1,2,3):raise ValueError('type must be 1, 2 or 3')
        if subset_by_index is not None and subset_by_value is not None:
            raise ValueError('index and value selections are mutually exclusive')
        n=a.shape[0];capacity=n;indices=None;interval=None
        if subset_by_index is not None:
            indices=np.asarray(subset_by_index)
            if indices.shape!=(2,):raise ValueError('subset_by_index must contain two endpoints')
            if indices.dtype.kind not in 'iu':raise TypeError('index endpoints must be integers')
            first,last=map(int,indices)
            if not 0<=first<=last<n:raise ValueError('index selection requires 0 <= first <= last < n')
            capacity=last-first+1
            indices=np.array([first+1,last+1],dtype=np.int64)
        if subset_by_value is not None:
            interval=_numeric(subset_by_value,'subset_by_value',1)
            if interval.shape!=(2,) or np.iscomplexobj(interval):
                raise ValueError('subset_by_value must contain two real endpoints')
            if np.isnan(interval).any() or not interval[0]<interval[1]:
                raise ValueError('value selection requires low < high without NaNs')
        group=self._decompositions['hermitian_complex' if np.iscomplexobj(a) or np.iscomplexobj(b)
                                   else 'hermitian_real']
        options=dict(lower=lower,subset_by_index=indices,subset_by_value=interval,b=b,
                     problem_type=int(problem_type),max_iterations=max_iterations,k=capacity)
        if values_only:out=self._checked(group.eigvalsh(a,**options))
        else:out=self._checked(group.eigh(a,want_z=1,j=capacity,**options))
        count=out['num_selected']
        # Value selection uses a safe native capacity; expose exactly the selected spectrum.
        w=out['w'] if count==capacity else out['w'][:count].copy()
        if values_only:return w
        z=out['z'] if count==capacity else out['z'][:,:count].copy(order='F')
        return w,z

    def eigh(self,a,b=None,*,lower=True,eigvals_only=False,subset_by_index=None,
             subset_by_value=None,type=1,max_iterations=None):
        """Return selected native symmetric/Hermitian eigenpairs or values.

        Index endpoints are inclusive and zero-based; value selection is (low,high].
        Optional B must be positive definite. type selects generalized problem 1,
        2 or 3. max_iterations is a SciFort extension preserving the native default
        when omitted. Only the selected matrix triangle is read by native code.
        """
        return self._hermitian(a,b,lower,eigvals_only,subset_by_index,subset_by_value,type,max_iterations)

    def eigvalsh(self,a,b=None,*,lower=True,subset_by_index=None,subset_by_value=None,
                 type=1,max_iterations=None):
        """Return selected native symmetric/Hermitian eigenvalues without eigenvectors."""
        return self._hermitian(a,b,lower,True,subset_by_index,subset_by_value,type,max_iterations)

    @staticmethod
    def _transpose(trans):
        if isinstance(trans,str):
            if trans.upper() in ('N','T','C'):return trans.upper()
            raise ValueError('trans must be N, T, C or 0, 1, 2')
        if isinstance(trans,(bool,np.bool_)) or not isinstance(trans,(int,np.integer)):
            raise TypeError('trans must be N, T, C or 0, 1, 2')
        if not 0<=trans<=2:raise ValueError('trans must be N, T, C or 0, 1, 2')
        return 'NTC'[int(trans)]

    @staticmethod
    def _right_hand_side(b):
        b=np.asarray(b)
        if b.ndim not in (1,2):raise ValueError('b must be a vector or matrix')
        return _numeric(b,'b',b.ndim)

    def _dense_group(self,a,b=None):
        name='dense_complex' if np.iscomplexobj(a) or np.iscomplexobj(b) else 'dense_real'
        if b is not None and b.ndim==2:name+='_matrix'
        return self._decompositions[name]

    def solve_triangular(self,a,b,trans=0,lower=False,unit_diagonal=False):
        """Solve with a native triangular matrix; all entries are finite-checked."""
        a=_numeric(a,'a',2);b=self._right_hand_side(b)
        out=self._checked(self._dense_group(a,b).solve_triangular(a,b,trans=self._transpose(trans),
                           lower=lower,unit_diagonal=unit_diagonal))
        return out['x']

    def lu_factor(self,a):
        """Return packed LU and zero-based row swaps; input must be square and nonsingular."""
        a=_numeric(a,'a',2)
        out=self._checked(self._dense_group(a).lu_factor(a))
        return out['lu'],out['ipiv']-1

    def lu_solve(self,lu_and_piv,b,trans=0):
        """Solve from packed LU and zero-based row-swap indices, not a final permutation."""
        if not isinstance(lu_and_piv,(tuple,list)) or len(lu_and_piv)!=2:
            raise TypeError('lu_and_piv must contain packed LU and pivot indices')
        lu=_numeric(lu_and_piv[0],'lu',2);piv=np.asarray(lu_and_piv[1]);n=lu.shape[0]
        if piv.ndim!=1 or piv.shape!=(n,) or piv.dtype.kind not in 'iu':
            raise TypeError('pivot indices must be an integer vector matching the factor order')
        if np.any(piv<np.arange(n)) or np.any(piv>=n):
            raise ValueError('row swaps must satisfy i <= piv[i] < n')
        b=self._right_hand_side(b)
        out=self._checked(self._dense_group(lu,b).lu_solve(lu,piv.astype(np.int64)+1,b,
                                                        trans=self._transpose(trans)))
        return out['x']

    def cholesky(self,a,lower=False):
        """Return a native clean Cholesky factor; unused entries are zero."""
        a=_numeric(a,'a',2)
        return self._checked(self._dense_group(a).cholesky(a,lower=lower))['f']

    def cho_factor(self,a,lower=False):
        """Return a clean native Cholesky factor and its lower/upper selector."""
        a=_numeric(a,'a',2)
        out=self._checked(self._dense_group(a).cho_factor(a,lower=lower))
        return out['f'],bool(lower)

    def cho_solve(self,c_and_lower,b):
        """Solve from caller-owned native Cholesky factors and their triangle selector."""
        if not isinstance(c_and_lower,(tuple,list)) or len(c_and_lower)!=2:
            raise TypeError('c_and_lower must contain the factor and triangle selector')
        f=_numeric(c_and_lower[0],'factor',2);b=self._right_hand_side(b)
        return self._checked(self._dense_group(f,b).cho_solve(f,b,lower=c_and_lower[1]))['x']

    def det(self,a,*,check_finite=True):
        """Return the native determinant; singular gives zero and empty gives one."""
        a=_numeric(a,'a',2)
        group=self._decompositions['det_inv_complex' if np.iscomplexobj(a) else 'det_inv_real']
        return self._checked(group.det(a,check_finite=check_finite))['value']

    def inv(self,a,*,check_finite=True):
        """Return the native inverse, including an empty matrix; failures raise LinAlgError."""
        a=_numeric(a,'a',2)
        group=self._decompositions['det_inv_complex' if np.iscomplexobj(a) else 'det_inv_real']
        return self._checked(group.inv(a,check_finite=check_finite))['inverse']

    @staticmethod
    def _bandwidths(widths):
        if not isinstance(widths,(tuple,list)) or len(widths)!=2:
            raise TypeError('bandwidths must be a pair (lower, upper)')
        for value in widths:
            if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
                raise TypeError('bandwidths must be integers')
            if not 0<=value<=715827882:
                raise ValueError('bandwidths must be between 0 and 715827882')
        return tuple(int(v) for v in widths)

    def _banded_group(self,ab,b=None):
        name='banded_complex' if np.iscomplexobj(ab) or np.iscomplexobj(b) else 'banded_real'
        if b is not None and b.ndim==2:name+='_matrix'
        return self._decompositions[name]

    def solve_banded(self,l_and_u,ab,b):
        """Solve from compact diagonals ab[u+i-j,j]=A[i,j]; all padding is finite-checked."""
        lower,upper=self._bandwidths(l_and_u)
        ab=_numeric(ab,'ab',2);b=self._right_hand_side(b)
        return self._checked(self._banded_group(ab,b).solve_banded(ab,lower,upper,b))['x']

    def lu_factor_banded(self,l_and_u,ab):
        """SciFort extension: return reusable extended-band LU with zero-based row swaps."""
        lower,upper=self._bandwidths(l_and_u);ab=_numeric(ab,'ab',2)
        if not ab.shape[1] or max(lower,upper)>=ab.shape[1] or ab.shape[0]!=lower+upper+1:
            raise ValueError('compact band requires n>=1, lower/upper<n and lower+upper+1 rows')
        out=self._checked(self._banded_group(ab).lu_factor_banded(ab,lower,upper,t=upper+2*lower+1))
        return BandedLUFactor(out['lu'],out['ipiv']-1,lower,upper)

    def lu_solve_banded(self,factor,b,trans=0):
        """SciFort extension: solve from band LU, row swaps and recorded bandwidths."""
        if not isinstance(factor,(tuple,list)) or len(factor)!=4:
            raise TypeError('factor must contain LU, pivot indices, lower and upper bandwidths')
        lu=_numeric(factor[0],'lu',2);piv=np.asarray(factor[1]);n=lu.shape[1]
        lower,upper=self._bandwidths((factor[2],factor[3]));indices=np.arange(n)
        if piv.ndim!=1 or piv.shape!=(n,) or piv.dtype.kind not in 'iu':
            raise TypeError('pivot indices must be an integer vector matching the factor order')
        if np.any(piv<indices) or np.any(piv>=np.minimum(n,indices+lower+1)):
            raise ValueError('row swaps must satisfy i <= piv[i] <= min(n-1,i+lower)')
        b=self._right_hand_side(b)
        return self._checked(self._banded_group(lu,b).lu_solve_banded(
            lu,lower,upper,piv.astype(np.int64)+1,b,trans=self._transpose(trans)))['x']

    def solveh_banded(self,ab,b,lower=False):
        """Solve a positive-definite band system; the stored triangle determines the matrix."""
        ab=_numeric(ab,'ab',2);b=self._right_hand_side(b)
        return self._checked(self._banded_group(ab,b).solveh_banded(ab,b,lower=lower))['x']

    def cholesky_banded(self,ab,lower=False):
        """Return a reusable packed Cholesky factor with the same band/triangle layout."""
        ab=_numeric(ab,'ab',2)
        return self._checked(self._banded_group(ab).cholesky_banded(ab,lower=lower))['cb']

    def cho_solve_banded(self,cb_and_lower,b):
        """Solve from a packed Cholesky factor and its lower/upper selector."""
        if not isinstance(cb_and_lower,(tuple,list)) or len(cb_and_lower)!=2:
            raise TypeError('cb_and_lower must contain the factor and triangle selector')
        cb=_numeric(cb_and_lower[0],'cb',2);b=self._right_hand_side(b)
        return self._checked(self._banded_group(cb,b).cho_solve_banded(
            cb,b,lower=cb_and_lower[1]))['x']

    def toeplitz(self,c,r=None):
        """Construct a finite rectangular Toeplitz matrix; absent row uses conjugate c."""
        c=_numeric(c,'c',1)
        if r is not None:r=_numeric(r,'r',1)
        group=self._decompositions['toeplitz_cc' if np.iscomplexobj(c) or np.iscomplexobj(r) else 'toeplitz_rr']
        return self._checked(group.toeplitz(c,r,m=c.size if r is None else r.size))['t']

    def solve_toeplitz(self,c_or_cr,b,check_finite=True,*,return_info=False):
        """Solve from c or (c,r); return_info is a SciFort extension reporting dense fallback."""
        if isinstance(c_or_cr,tuple):
            if len(c_or_cr)!=2:raise ValueError('c_or_cr must be c or a tuple (c,r)')
            c,r=c_or_cr
        else:c,r=c_or_cr,None
        c=_numeric(c,'c',1)
        if r is not None:r=_numeric(r,'r',1)
        b=self._right_hand_side(b)
        category=('c' if np.iscomplexobj(c) or np.iscomplexobj(r) else 'r')+('c' if np.iscomplexobj(b) else 'r')
        group=self._decompositions['toeplitz_'+category+('_matrix' if b.ndim==2 else '')]
        out=self._checked(group.solve_toeplitz(c,b,r,check_finite=check_finite))
        return ToeplitzSolveResult(out['x'],out['used_dense']) if return_info else out['x']

    @staticmethod
    def _spectral_selection(n,select,select_range):
        if not isinstance(select,str) or select.lower() not in ('a','i','v'):
            raise ValueError('select must be a, i or v')
        select=select.lower()
        if select=='a':
            if select_range is not None:raise ValueError('select_range requires select=i or v')
            return None,None,n
        limits=np.asarray(select_range)
        if limits.shape!=(2,):raise ValueError('select_range must contain two endpoints')
        if select=='i':
            if limits.dtype.kind not in 'iu':raise TypeError('index endpoints must be integers')
            low,high=(int(v) for v in limits)
            if not 0<=low<=high<n:raise ValueError('index selection requires 0 <= low <= high < n')
            return np.array([low+1,high+1],dtype=np.intc),None,high-low+1
        if limits.dtype.kind not in 'biuf':raise TypeError('value endpoints must be real')
        low,high=(float(v) for v in limits)
        if np.isnan(limits).any() or not low<high:raise ValueError('value selection requires low < high without NaNs')
        return None,np.array([low,high]),n

    def _tridiagonal_spectrum(self,d,e,values_only,select,select_range,max_iterations,tol,eigenvector_method):
        d=_numeric(d,'d',1);e=_numeric(e,'e',1)
        if np.iscomplexobj(d) or np.iscomplexobj(e):raise TypeError('tridiagonal diagonals must be real')
        indices,interval,capacity=self._spectral_selection(d.size,select,select_range)
        options=dict(subset_by_index=indices,subset_by_value=interval,max_iterations=max_iterations,
                     tol=tol,k=capacity)
        group=self._decompositions['tridiagonal_eigen']
        if values_only:out=self._checked(group.eigvalsh_tridiagonal(d,e,**options))
        else:out=self._checked(group.eigh_tridiagonal(d,e,j=capacity,eigenvector_method=eigenvector_method,**options))
        count=out['num_selected'];w=out['w'][:count].copy()
        return w if values_only else (w,out['z'][:,:count].copy(order='F'))

    def eigh_tridiagonal(self,d,e,eigvals_only=False,select='a',select_range=None,*,
                         max_iterations=None,tol=None,eigenvector_method='auto'):
        """Return full/selected real tridiagonal eigenpairs; index endpoints are zero-based."""
        return self._tridiagonal_spectrum(d,e,eigvals_only,select,select_range,max_iterations,tol,eigenvector_method)

    def eigvalsh_tridiagonal(self,d,e,select='a',select_range=None,*,max_iterations=None,tol=None):
        """Return full/selected real tridiagonal eigenvalues with native QL/Sturm methods."""
        return self._tridiagonal_spectrum(d,e,True,select,select_range,max_iterations,tol,'auto')

    def _banded_spectrum(self,a_band,lower,values_only,select,select_range,max_iterations,tol,method,values_entry):
        ab=_numeric(a_band,'a_band',2)
        indices,interval,capacity=self._spectral_selection(ab.shape[1],select,select_range)
        group=self._decompositions['banded_eigen_complex' if np.iscomplexobj(ab) else 'banded_eigen_real']
        options=dict(lower=lower,subset_by_index=indices,subset_by_value=interval,
                     max_iterations=max_iterations,tol=tol,method=method,k=capacity)
        if values_entry:out=self._checked(group.eigvals_banded(ab,**options))
        else:out=self._checked(group.eig_banded(ab,want_z=int(not values_only),j=capacity,**options))
        count=out['num_selected'];w=out['w'][:count].copy()
        return w if values_only else (w,out['z'][:,:count].copy(order='F'))

    def eig_banded(self,a_band,lower=False,eigvals_only=False,*,select='a',select_range=None,
                   max_iterations=None,tol=None,method='auto'):
        """Return full/selected packed-band eigenpairs; native method is a SciFort extension."""
        return self._banded_spectrum(a_band,lower,eigvals_only,select,select_range,max_iterations,tol,method,False)

    def eigvals_banded(self,a_band,lower=False,*,select='a',select_range=None,
                       max_iterations=None,tol=None,method='auto'):
        """Return full/selected packed-band eigenvalues, including native Sturm/bulge methods."""
        return self._banded_spectrum(a_band,lower,True,select,select_range,max_iterations,tol,method,True)

    def _matrix_method_group(self,a):
        name='matrix_methods_complex' if np.iscomplexobj(a) else 'matrix_methods_real'
        if a.ndim==3:name+='_batch'
        return self._decompositions[name]

    @staticmethod
    def _matrix_or_batch(a):
        a=np.asarray(a)
        if a.ndim not in (2,3):raise ValueError('a must be a matrix or a batch with shape (batch,n,n)')
        return _numeric(a,'a',a.ndim)

    def hessenberg(self,a,calc_q=False):
        """Return native upper Hessenberg form and optionally its similarity matrix."""
        a=_numeric(a,'a',2)
        out=self._checked(self._matrix_method_group(a).hessenberg(a,want_q=int(bool(calc_q))))
        return (out['h'],out['q']) if calc_q else out['h']

    def polar(self,a,side='right',*,max_sweeps=None,return_info=False):
        """Return rectangular polar factors; native size limits and diagnostics are retained."""
        a=_numeric(a,'a',2)
        if side not in ('right','left'):raise ValueError('side must be right or left')
        order=a.shape[1] if side=='right' else a.shape[0]
        out=self._checked(self._matrix_method_group(a).polar(a,side=side,k=order,max_sweeps=max_sweeps))
        if return_info:return PolarResult(out['u'],out['p'],out['residual'],out['orthogonality'])
        return out['u'],out['p']

    def pinvh(self,a,atol=None,rtol=None,lower=True,return_rank=False,check_finite=True,*,max_iterations=None):
        """Return a native Hermitian pseudoinverse; batches have shape (batch,n,n)."""
        a=self._matrix_or_batch(a)
        out=self._checked(self._matrix_method_group(a).pinvh(a,atol=atol,rtol=rtol,lower=lower,
                          check_finite=check_finite,max_iterations=max_iterations))
        return (out['inverse'],out['rank']) if return_rank else out['inverse']

    def expm(self,a,*,return_info=False):
        """Return native matrix exponentials, including batch-first rank-three input."""
        a=self._matrix_or_batch(a)
        out=self._checked(self._matrix_method_group(a).expm(a))
        return ExpmResult(out['x'],out.get('scalings')) if return_info else out['x']

    def expm_frechet(self,a,e,compute_expm=True,*,tol=None,max_terms=None,return_info=False):
        """Return the native exponential Frechet derivative, with optional exponential/diagnostics."""
        a=_numeric(a,'a',2);e=_numeric(e,'e',2)
        if np.shares_memory(a,e):e=e.copy()
        group=self._decompositions['matrix_methods_complex' if np.iscomplexobj(a) or np.iscomplexobj(e)
                                   else 'matrix_methods_real']
        out=self._checked(group.expm_frechet(a,e,tol=tol,max_terms=max_terms))
        if return_info:
            return FrechetResult(out['exp_a'] if compute_expm else None,out['frechet'],out['terms'],out['scalings'])
        return (out['exp_a'],out['frechet']) if compute_expm else out['frechet']

    def _matrix_analysis_group(self,a):
        return self._decompositions['matrix_analysis_complex' if np.iscomplexobj(a) else 'matrix_analysis_real']

    def matrix_balance(self,a,permute=True,scale=True,separate=False):
        """Return native balanced B and T, or B and (scales, zero-based permutation)."""
        a=_numeric(a,'a',2)
        group=self._decompositions['balance_complex' if np.iscomplexobj(a) else 'balance_real']
        out=self._checked(group.matrix_balance(a,permute=permute,scale=scale))
        return (out['b'],(out['scale_factors'],out['permutation']-1)) if separate else (out['b'],out['t'])

    def orthogonal_procrustes(self,a,b,*,max_sweeps=None):
        """Return the native orthogonal/unitary alignment and nuclear-norm scale."""
        arrays=self._equation_inputs(a=a,b=b)
        pair=''.join('c' if np.iscomplexobj(arrays[k]) else 'r' for k in ('a','b'))
        out=self._checked(self._decompositions['procrustes_'+pair].orthogonal_procrustes(
            **arrays,max_sweeps=max_sweeps))
        return out['r'],out['scale_factor']

    def _subspace_basis(self,name,a,rcond,max_sweeps,return_info):
        a=_numeric(a,'a',2)
        group=self._decompositions['subspaces_complex' if np.iscomplexobj(a) else 'subspaces_real']
        capacity=min(a.shape) if name=='orth' else a.shape[1]
        out=self._checked(getattr(group,name+'_bounded')(a,rcond=rcond,max_sweeps=max_sweeps,k=capacity))
        basis=out['q' if name=='orth' else 'z'][:,:out['count']].copy(order='F')
        return SubspaceBasis(basis,out['count']) if return_info else basis

    def orth(self,a,rcond=None,*,max_sweeps=None,return_info=False):
        """Return an owning native orthonormal column-space basis."""
        return self._subspace_basis('orth',a,rcond,max_sweeps,return_info)

    def null_space(self,a,rcond=None,*,max_sweeps=None,return_info=False):
        """Return an owning native orthonormal null-space basis, including wide inputs."""
        return self._subspace_basis('null_space',a,rcond,max_sweeps,return_info)

    def subspace_angles(self,a,b,*,rcond=None,max_sweeps=None):
        """Return descending native principal angles in radians between column spaces."""
        arrays=self._equation_inputs(a=a,b=b)
        pair=''.join('c' if np.iscomplexobj(arrays[k]) else 'r' for k in ('a','b'))
        capacity=min(arrays['a'].shape[0],arrays['a'].shape[1],arrays['b'].shape[1])
        out=self._checked(self._decompositions['subspace_angles_'+pair].subspace_angles_bounded(
            **arrays,rcond=rcond,max_sweeps=max_sweeps,k=capacity))
        return out['angles'][:out['count']].copy()

    def _funm(self,a,func,derivative,separation_tol,taylor_max_order,return_info,real_only):
        a=self._real_matrix(a) if real_only else _numeric(a,'a',2)
        group='funm_real' if real_only else 'funm_complex' if np.iscomplexobj(a) else 'funm_real_complex'
        out=self._checked(getattr(self._decompositions[group],'funm_real' if real_only else 'funm')(
            a,func,derivative=derivative,separation_tol=separation_tol,taylor_max_order=taylor_max_order))
        return FunmResult(out['x'],out['commutator_residual']) if return_info else out['x']

    def funm(self,a,func,*,derivative=None,separation_tol=None,taylor_max_order=None,return_info=False):
        """Evaluate native analytic f(A); func/derivative receive complex scalar arguments."""
        return self._funm(a,func,derivative,separation_tol,taylor_max_order,return_info,False)

    def funm_real(self,a,func,*,derivative=None,separation_tol=None,taylor_max_order=None,return_info=False):
        """SciFort extension: require a numerically real analytic matrix-function result."""
        return self._funm(a,func,derivative,separation_tol,taylor_max_order,return_info,True)

    @staticmethod
    def _schur_selection(sort,default):
        if callable(sort):return 'none',sort
        return default if sort is None else sort,None

    def schur(self,a,output=None,sort=None):
        """Return real/complex Schur factors; custom selectors take one complex scalar."""
        a=_numeric(a,'a',2)
        if output is None:output='complex' if np.iscomplexobj(a) else 'real'
        if output not in ('real','complex'):raise ValueError('output must be real or complex')
        name='schur_complex' if np.iscomplexobj(a) else 'schur_real_complex' if output=='complex' else 'schur_real'
        region,selector=self._schur_selection(sort,'none')
        out=self._checked(self._decompositions[name].schur(a,sort=region,selector=selector))
        return (out['t'],out['z'],out['sdim']) if sort is not None else (out['t'],out['z'])

    def rsf2csf(self,t,z):
        """Convert real Schur factors without recomputing the decomposition."""
        arrays=self._equation_inputs(tr=self._real_matrix(t),zr=self._real_matrix(z))
        out=self._checked(self._decompositions['schur_real'].rsf2csf(**arrays))
        return out['tc'],out['zc']

    def _qz_inputs(self,a,b,output):
        arrays=self._equation_inputs(a=a,b=b)
        if output not in ('real','complex'):raise ValueError('output must be real or complex')
        pair=''.join('c' if np.iscomplexobj(arrays[k]) else 'r' for k in ('a','b'))
        return arrays,'real' if pair=='rr' and output=='real' else pair

    def qz(self,a,b,output='real',*,method='auto',return_info=False):
        """Return generalized Schur factors; native method/diagnostics are SciFort extensions."""
        arrays,category=self._qz_inputs(a,b,output)
        group=self._decompositions['qz_'+category]
        out=self._checked((group.real_qz if category=='real' else group.qz)(**arrays,method=method))
        if return_info:
            return GeneralizedSchurResult(out['aa'],out['bb'],out['q'],out['z'],out['alpha'],out['beta'],None)
        return out['aa'],out['bb'],out['q'],out['z']

    def ordqz(self,a,b,sort='lhp',output='real',*,method='auto',return_info=False):
        """Return ordered generalized Schur factors; selectors take complex (alpha,beta)."""
        arrays,category=self._qz_inputs(a,b,output)
        region,selector=self._schur_selection(sort,'lhp')
        out=self._checked(self._decompositions['ordqz_'+category].ordqz(
            **arrays,sort=region,selector=selector,method=method))
        if return_info:
            return GeneralizedSchurResult(out['aa'],out['bb'],out['q'],out['z'],out['alpha'],out['beta'],out['sdim'])
        return out['aa'],out['bb'],out['alpha'],out['beta'],out['q'],out['z']

    def ordqz_factors(self,aa,bb,q,z,sort='lhp',*,return_info=False):
        """SciFort extension: order copies of existing real/complex generalized Schur factors."""
        arrays=self._equation_inputs(a_in=aa,b_in=bb,q_in=q,z_in=z)
        category='complex' if any(np.iscomplexobj(a) for a in arrays.values()) else 'real'
        group=self._decompositions['schur_factors_'+category]
        region,selector=self._schur_selection(sort,'lhp')
        out=self._checked(getattr(group,'reorder_'+category)(**arrays,sort=region,selector=selector))
        if return_info:return OrderedFactors(out['aa'],out['bb'],out['q'],out['z'],out['sdim'])
        return out['aa'],out['bb'],out['q'],out['z']

    def real_qz_eigenvalues(self,aa,bb):
        """SciFort extension: extract homogeneous values from real Schur pencil factors."""
        arrays=self._equation_inputs(aa=self._real_matrix(aa),bb=self._real_matrix(bb))
        out=self._checked(self._decompositions['qz_real'].real_qz_eigenvalues(**arrays))
        return out['alpha'],out['beta']

    def real_qz_check(self,a,b,aa,bb,q,z):
        """SciFort extension: raise on invalid real generalized Schur reconstruction."""
        arrays=self._equation_inputs(**{k:self._real_matrix(v) for k,v in
                                      dict(a=a,b=b,aa=aa,bb=bb,q=q,z=z).items()})
        self._checked(self._decompositions['qz_real'].real_qz_check(**arrays))

    def _matrix_trig(self,name,a):
        a=_numeric(a,'a',2)
        group=self._decompositions['matrix_trig_complex' if np.iscomplexobj(a) else 'matrix_trig_real']
        return self._checked(getattr(group,name)(a))['x']

    def sinm(self,a):
        """Return the native matrix sine."""
        return self._matrix_trig('sinm',a)

    def cosm(self,a):
        """Return the native matrix cosine."""
        return self._matrix_trig('cosm',a)

    def tanm(self,a):
        """Return the native matrix tangent when its cosine is nonsingular."""
        return self._matrix_trig('tanm',a)

    def sinhm(self,a):
        """Return the native matrix hyperbolic sine."""
        return self._matrix_trig('sinhm',a)

    def coshm(self,a):
        """Return the native matrix hyperbolic cosine."""
        return self._matrix_trig('coshm',a)

    def tanhm(self,a):
        """Return the native matrix hyperbolic tangent when its cosh is nonsingular."""
        return self._matrix_trig('tanhm',a)

    @staticmethod
    def _equation_inputs(**values):
        """Separate overlapping read-only inputs for the raw nonaliasing contract."""
        arrays={}
        for name,value in values.items():
            if value is None:
                arrays[name]=None
                continue
            value=_numeric(value,name,2)
            if any(previous is not None and np.shares_memory(value,previous)
                   for previous in arrays.values()):
                value=value.copy()
            arrays[name]=value
        return arrays

    def _matrix_equation(self,name,method,**values):
        arrays=self._equation_inputs(**values)
        group=self._decompositions['matrix_solvers_complex' if any(np.iscomplexobj(a)
                                   for a in arrays.values()) else 'matrix_solvers_real']
        return self._checked(getattr(group,name)(**arrays,method=method))['x']

    def solve_sylvester(self,a,b,q,*,method='auto'):
        """Solve A X + X B = Q; native method selection is a SciFort extension."""
        return self._matrix_equation('solve_sylvester',method,a=a,b=b,q=q)

    def solve_continuous_lyapunov(self,a,q,*,method='auto'):
        """Solve A X + X A^H = Q using the native auto/direct/Schur backend."""
        return self._matrix_equation('solve_continuous_lyapunov',method,a=a,q=q)

    def solve_discrete_lyapunov(self,a,q,method=None):
        """Solve X - A X A^H = Q; None selects the native auto method."""
        return self._matrix_equation('solve_discrete_lyapunov','auto' if method is None else method,a=a,q=q)

    def _riccati(self,name,a,b,q,r,e,s,max_iter,tol,return_info):
        arrays=self._equation_inputs(a=a,b=b,q=q,r=r,e=e,s=s)
        group=self._decompositions['matrix_solvers_complex' if any(np.iscomplexobj(a)
                                   for a in arrays.values()) else 'matrix_solvers_real']
        out=self._checked(getattr(group,name)(**arrays,max_iter=max_iter,tol=tol))
        return RiccatiResult(out['x'],out['iterations'],out['residual']) if return_info else out['x']

    def solve_continuous_are(self,a,b,q,r,e=None,s=None,*,max_iter=None,tol=None,return_info=False):
        """Solve the generalized CARE; iteration controls/diagnostics are SciFort extensions."""
        return self._riccati('solve_continuous_are',a,b,q,r,e,s,max_iter,tol,return_info)

    def solve_discrete_are(self,a,b,q,r,e=None,s=None,*,max_iter=None,tol=None,return_info=False):
        """Solve the generalized DARE; iteration controls/diagnostics are SciFort extensions."""
        return self._riccati('solve_discrete_are',a,b,q,r,e,s,max_iter,tol,return_info)

    @staticmethod
    def _real_matrix(a):
        a=_numeric(a,'a',2)
        if np.iscomplexobj(a):raise TypeError('this native real-result method requires real input')
        return a

    def sqrtm(self,a,*,return_info=False):
        """Return the native principal square root as a complex matrix, including real input."""
        a=_numeric(a,'a',2)
        out=self._checked(self._matrix_analysis_group(a).sqrtm(a))
        return MatrixResidualResult(out['x'],out['residual']) if return_info else out['x']

    def sqrtm_real(self,a,*,return_info=False):
        """SciFort extension: require a numerically real principal square root."""
        a=self._real_matrix(a);out=self._checked(self._matrix_analysis_group(a).sqrtm_real(a))
        return MatrixResidualResult(out['x'],out['residual']) if return_info else out['x']

    def signm(self,a,*,tol=None,max_iter=None,return_info=False):
        """Return the native matrix sign; iteration controls/diagnostics are SciFort extensions."""
        a=_numeric(a,'a',2)
        out=self._checked(self._matrix_analysis_group(a).signm(a,tol=tol,max_iter=max_iter))
        return MatrixSignResult(out['x'],out['iterations'],out['residual']) if return_info else out['x']

    def logm(self,a,*,tol=None,max_sqrt=None,max_terms=None,return_info=False):
        """Return the native principal logarithm as a complex matrix, retaining native branch rules."""
        a=_numeric(a,'a',2)
        out=self._checked(self._matrix_analysis_group(a).logm(a,tol=tol,max_sqrt=max_sqrt,max_terms=max_terms))
        return MatrixLogResult(out['x'],out['residual'],out['square_roots'],out['terms']) if return_info else out['x']

    def logm_real(self,a,*,return_info=False):
        """SciFort extension: require a numerically real principal logarithm."""
        a=self._real_matrix(a);out=self._checked(self._matrix_analysis_group(a).logm_real(a))
        return MatrixResidualResult(out['x'],out['residual']) if return_info else out['x']

    def fractional_matrix_power(self,a,t):
        """Return the native principal real-exponent matrix power as a complex matrix."""
        a=_numeric(a,'a',2)
        return self._checked(self._matrix_analysis_group(a).fractional_matrix_power(a,t))['x']

    def fractional_matrix_power_real(self,a,t):
        """SciFort extension: require a numerically real principal matrix power."""
        a=self._real_matrix(a)
        return self._checked(self._matrix_analysis_group(a).fractional_matrix_power_real(a,t))['x']

    def expm_cond(self,a,*,tol=None,max_iterations=None,return_info=False):
        """Return the native relative Frobenius condition estimate for the exponential."""
        a=_numeric(a,'a',2)
        out=self._checked(self._matrix_analysis_group(a).expm_cond(a,tol=tol,max_iterations=max_iterations))
        return ExpmConditionResult(out['condition'],out['iterations']) if return_info else out['condition']

    def dense_complex_schur(self,a):
        """SciFort extension: expose the native dense complex Schur backend helper."""
        a=_numeric(a,'a',2)
        out=self._checked(self._decompositions['matrix_analysis_complex'].dense_complex_schur(a))
        return out['t'],out['z']

    def dense_inverse(self,a):
        """SciFort extension: expose the native complex elimination helper."""
        a=_numeric(a,'a',2)
        return self._checked(self._decompositions['matrix_analysis_complex'].dense_inverse(a))['inverse']
