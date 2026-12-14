# SPDX-License-Identifier: MIT
"""Sparse solver conventions above the generated C ABI; all arrays are copies."""
from dataclasses import dataclass
import numpy as np
from .sparse import SparseMatrix, _checked, _owner, _capacity

SOLVER_GROUPS = ('sparse_iterative', 'sparse_least_squares', 'sparse_spectral',
                 'sparse_direct', 'sparse_factors', 'sparse_matrix_functions', 'sparse_norms',
                 'sparse_recycled', 'sparse_recycle_state')


@dataclass(frozen=True)
class SparseSolveResult:
    """Usable last iterate and exact native completion code, including nonconvergence."""
    x: np.ndarray
    info: int
    diagnostics: dict


@dataclass(frozen=True)
class SparseEigenResult:
    """Copied eigenpairs or singular triplets, with native completion diagnostics."""
    values: np.ndarray
    vectors: np.ndarray
    info: int
    diagnostics: dict


@dataclass(frozen=True)
class SparseSVDResult:
    """Copied sparse singular triplets and exact native completion diagnostics."""
    u: np.ndarray
    s: np.ndarray
    vt: np.ndarray
    info: int
    diagnostics: dict


def _real_array(value, rank):
    if np.ma.isMaskedArray(value):
        raise TypeError('masked solver arrays are unsupported')
    array = np.asarray(value)
    if array.ndim != rank or np.iscomplexobj(array):
        raise TypeError('expected a real array of rank '+str(rank))
    return array


def _matrix(value, formats=('csr',)):
    if not isinstance(value, SparseMatrix) or value._label not in formats:
        raise TypeError('expected a real SciFort '+'/'.join(formats)+' owner')
    if value.closed:
        raise ValueError('sparse matrix is closed')
    return value._handle


def _solution(result):
    out = _checked(result)
    return SparseSolveResult(out['x'], int(out['native_info']),
                             {k:v for k,v in out.items()
                              if k not in ('x', 'native_info') and not k.startswith('used_')})


class SparseFactor:
    """Owned LU/ILU factors with explicit lifetime and independent result buffers."""
    def __init__(self, groups, label, handle, n):
        self._groups, self._label, self._handle, self._n = groups, label, handle, n
    @property
    def closed(self):
        return self._handle.closed
    @property
    def valid(self):
        if self.closed:
            return False
        name = 'valid_splu' if self._label == 'lu' else 'valid_ilu0'
        return bool(_checked(getattr(self._groups['sparse_factors'], name)(self._handle))['values_out'])
    def close(self):
        self._handle.close()
    def __enter__(self):
        if self.closed:
            raise ValueError('sparse factor is closed')
        return self
    def __exit__(self, *args):
        self.close()
    def __copy__(self):
        raise TypeError('sparse factors require explicit construction')
    def __deepcopy__(self, memo):
        return self.__copy__()
    def __reduce_ex__(self, protocol):
        raise TypeError('native sparse factors cannot be pickled')
    def solve(self, b):
        array = np.asarray(b)
        if array.ndim not in (1, 2):
            raise TypeError('right-hand side must be a vector or matrix')
        array = _real_array(b, array.ndim)
        if array.shape[0] != self._n:
            raise ValueError('right-hand side row count disagrees with factor')
        name = ('splu' if self._label == 'lu' else 'spilu')+'_solve_'+(
            'vector' if array.ndim == 1 else 'matrix')
        extents = {'n_x1':self._n}
        if array.ndim == 2:
            extents['n_x2'] = array.shape[1]
        return _solution(getattr(self._groups['sparse_factors'], name)(
            self._handle, array, **extents))


class SparseRecycle:
    """Caller-owned persistent solver directions; allocation state is preserved."""
    def __init__(self, groups, handle):
        self._groups, self._handle = groups, handle
    @property
    def closed(self):
        return self._handle.closed
    @property
    def allocated(self):
        return bool(_checked(self._groups['sparse_recycle_state'].recycle_allocated(self._handle))['values_out'])
    @property
    def valid(self):
        if self.closed:return False
        return bool(_checked(self._groups['sparse_recycle_state'].recycle_valid(self._handle))['values_out'])
    @property
    def vectors(self):
        with self._handle._lock:
            return _capacity(self._groups['sparse_recycle_state'], 'recycle_vectors', self._handle)['values']
    def update(self, vectors):
        vectors = _real_array(vectors, 2)
        _checked(self._groups['sparse_recycle_state'].recycle_from_vectors(vectors, destination=self._handle))
        return self
    def clear(self):
        _checked(self._groups['sparse_recycle_state'].recycle_clear(self._handle))
        return self
    def copy(self):
        with self._handle._lock:
            result = SparseRecycle(self._groups, _owner(self._groups, 'recycle'))
            try:
                if self.allocated:result.update(self.vectors)
            except BaseException:
                result.close();raise
            return result
    def close(self):
        self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('recycle state is closed')
        return self
    def __exit__(self, *args):
        self.close()
    def __copy__(self):
        raise TypeError('use the explicit recycle-state copy method')
    def __deepcopy__(self, memo):
        return self.__copy__()
    def __reduce_ex__(self, protocol):
        raise TypeError('native recycle states cannot be pickled')


class SparseSolvers:
    """Sparse systems, factorizations, least squares and selected real spectra.

    Approximate numerical results retain their native ``info``. Transport and
    negative native failures raise ValueError. Native tolerances/defaults remain
    in force when keyword arguments are omitted.
    """
    def __init__(self, groups):
        self._groups = groups

    def iterative(self, method, a, b, *, ilu=None, recycle=None, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            if recycle is not None:
                raise ValueError('complex iterative solvers have no persistent basis option')
            from .sparse_complex_solvers import ComplexSparseSolvers
            return ComplexSparseSolvers(self._groups).iterative(method, a, b, ilu=ilu, **options)
        if method not in ('cg', 'bicg', 'cgs', 'qmr', 'tfqmr', 'bicgstab', 'gmres', 'minres', 'lgmres', 'gcrotmk'):
            raise ValueError('unsupported iterative solver')
        recycling = method in ('lgmres', 'gcrotmk')
        state_argument = 'outer_v' if method == 'lgmres' else 'recycle_u'
        h = _matrix(a)
        b = _real_array(b, 1)
        if b.shape != (a.shape[0],):
            raise ValueError('right-hand side length disagrees with matrix')
        if options.get('x0') is not None:
            options['x0'] = _real_array(options['x0'], 1)
        if ilu is not None:
            if method not in ('cgs', 'tfqmr', 'bicgstab', 'gmres', 'lgmres', 'gcrotmk'):
                raise ValueError('this solver has no native ILU option')
            if not isinstance(ilu, SparseFactor) or ilu._label != 'ilu':
                raise TypeError('expected a SciFort ILU factor')
            method += '_ilu'
            options['ilu'] = ilu._handle
        if recycle is not None:
            if not recycling:raise ValueError('this solver has no persistent recycling option')
            if not isinstance(recycle, SparseRecycle):raise TypeError('expected a SciFort recycle-state owner')
            method += '_recycle'; options[state_argument] = recycle._handle
        group = 'sparse_recycled' if recycling else 'sparse_iterative'
        return _solution(getattr(self._groups[group], method)(
            h, b, n_x1=a.shape[1], **options))

    def cg(self, a, b, **options):
        return self.iterative('cg', a, b, **options)
    def bicg(self, a, b, **options):
        return self.iterative('bicg', a, b, **options)
    def cgs(self, a, b, **options):
        return self.iterative('cgs', a, b, **options)
    def qmr(self, a, b, **options):
        return self.iterative('qmr', a, b, **options)
    def tfqmr(self, a, b, **options):
        return self.iterative('tfqmr', a, b, **options)
    def bicgstab(self, a, b, **options):
        return self.iterative('bicgstab', a, b, **options)
    def gmres(self, a, b, **options):
        return self.iterative('gmres', a, b, **options)
    def minres(self, a, b, **options):
        return self.iterative('minres', a, b, **options)
    def lgmres(self, a, b, **options):
        return self.iterative('lgmres', a, b, **options)
    def gcrotmk(self, a, b, **options):
        return self.iterative('gcrotmk', a, b, **options)
    def recycle_state(self, vectors=None):
        result = SparseRecycle(self._groups, _owner(self._groups, 'recycle'))
        try:
            if vectors is not None:result.update(vectors)
        except BaseException:
            result.close();raise
        return result

    def least_squares(self, method, a, b, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_solvers import ComplexSparseSolvers
            return ComplexSparseSolvers(self._groups).least_squares(method, a, b, **options)
        if method not in ('lsmr', 'lsqr'):
            raise ValueError('expected lsmr or lsqr')
        h = _matrix(a)
        b = _real_array(b, 1)
        if b.shape != (a.shape[0],):
            raise ValueError('right-hand side length disagrees with matrix')
        if options.get('x0') is not None:
            options['x0'] = _real_array(options['x0'], 1)
        extents = dict(n_x1=a.shape[1])
        if method == 'lsqr':
            extents['n_var1'] = a.shape[1]
        return _solution(getattr(self._groups['sparse_least_squares'], method)(h, b, **extents, **options))
    def lsmr(self, a, b, **options):
        return self.least_squares('lsmr', a, b, **options)
    def lsqr(self, a, b, **options):
        return self.least_squares('lsqr', a, b, **options)

    def factorize(self, a, *, method='splu', **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_solvers import ComplexSparseSolvers
            return ComplexSparseSolvers(self._groups).factorize(a, method=method, **options)
        if method not in ('splu', 'spilu', 'ilu0'):
            raise ValueError('expected splu, spilu or ilu0')
        h = _matrix(a, ('csr',) if method == 'ilu0' else ('csr', 'csc'))
        n = a.shape[0]
        label = 'lu' if method == 'splu' else 'ilu'
        dest = _owner(self._groups, label)
        name = method if method == 'ilu0' else method+'_'+a._label
        try:
            _checked(getattr(self._groups['sparse_factors'], name)(h, factor=dest, **options))
        except BaseException:
            dest.close()
            raise
        return SparseFactor(self._groups, label, dest, n)

    def spsolve(self, a, b, *, triangular=False, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_solvers import ComplexSparseSolvers
            return ComplexSparseSolvers(self._groups).spsolve(a, b, triangular=triangular, **options)
        h = _matrix(a, ('csr', 'csc'))
        array = np.asarray(b)
        if array.ndim not in (1, 2):
            raise TypeError('right-hand side must be a vector or matrix')
        array = _real_array(b, array.ndim)
        if array.shape[0] != a.shape[0]:
            raise ValueError('right-hand side row count disagrees with matrix')
        name = ('spsolve_triangular' if triangular else 'spsolve')+'_'+a._label+('_vector' if array.ndim == 1 else '_matrix')
        extents = dict(n_x1=a.shape[1])
        if array.ndim == 2:
            extents['n_x2'] = array.shape[1]
        return _solution(getattr(self._groups['sparse_direct'], name)(h, array, **extents, **options))

    def eigsh(self, a, k, **options):
        return self.eigen('eigsh', a, k, **options)

    def eigs(self, a, k, **options):
        return self.eigen('eigs', a, k, **options)

    def eigen(self, method, a, k, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_actions import ComplexSparseActions
            return ComplexSparseActions(self._groups).eigen(method, a, k, **options)
        if method not in ('eigsh', 'eigsh_lanczos', 'eigs', 'eigs_arnoldi'):
            raise ValueError('unsupported eigenvalue solver')
        h = _matrix(a)
        if isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) or not 1 <= k < a.shape[0]:
            raise ValueError('eigenpair count must satisfy 1 <= k < matrix order')
        if options.get('v0') is not None and method in ('eigsh', 'eigsh_lanczos'):
            options['v0'] = _real_array(options['v0'], 1)
        out = _checked(getattr(self._groups['sparse_spectral'], method)(
            h, int(k), n_eigenvalues1=k, n_eigenvectors1=a.shape[0],
            n_eigenvectors2=k, n_residual_norms1=k, **options))
        return SparseEigenResult(out['eigenvalues'], out['eigenvectors'], int(out['native_info']),
                                 {n:v for n,v in out.items() if n not in
                                  ('eigenvalues', 'eigenvectors', 'native_info') and not n.startswith('used_')})

    def svds(self, a, k, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_actions import ComplexSparseActions
            return ComplexSparseActions(self._groups).svds(a, k, **options)
        h = _matrix(a)
        if isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) or not 1 <= k <= min(a.shape):
            raise ValueError('triplet count must satisfy 1 <= k <= min(matrix shape)')
        if options.get('v0') is not None:
            options['v0'] = _real_array(options['v0'], 1)
        out = _checked(self._groups['sparse_spectral'].svds(h, int(k),
            n_u1=a.shape[0], n_u2=k, n_s1=k, n_vt1=k, n_vt2=a.shape[1],
            n_residual_norms1=k, **options))
        return SparseSVDResult(out['u'], out['s'], out['vt'], int(out['native_info']),
                               {n:v for n,v in out.items() if n not in
                                ('u', 's', 'vt', 'native_info') and not n.startswith('used_')})

    def lobpcg(self, a, x0, *, b=None, m=None, **options):
        h = _matrix(a)
        x0 = _real_array(x0, 2)
        if x0.shape[0] != a.shape[0]:
            raise ValueError('initial vector row count disagrees with matrix')
        name = 'lobpcg'
        if b is not None:
            name += '_generalized'; options['b'] = _matrix(b)
        if m is not None:
            name += '_preconditioned'; options['m'] = _matrix(m)
        if 'y' in options:
            options['y'] = _real_array(options['y'], 2)
        k = x0.shape[1]
        out = _checked(getattr(self._groups['sparse_spectral'], name)(h, x0,
            n_eigenvalues1=k, n_eigenvectors1=a.shape[0], n_eigenvectors2=k,
            n_residual_norms1=k, **options))
        return SparseEigenResult(out['eigenvalues'], out['eigenvectors'], int(out['native_info']),
                                 {n:v for n,v in out.items() if n not in
                                  ('eigenvalues', 'eigenvectors', 'native_info') and not n.startswith('used_')})

    def norm(self, a, ord=None, axis=None):
        h = _matrix(a, ('csr', 'csc'))
        name = 'norm' if axis is None else 'norm_axis'
        name += '_'+a._label
        options = {} if ord is None else dict(ord=ord)
        if isinstance(ord, str):
            if axis is not None:
                raise ValueError('named norm orders require axis=None')
            name += '_named'
        if axis is None:
            return _checked(getattr(self._groups['sparse_norms'], name)(h, **options))['values_out']
        if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or axis not in (0, 1):
            raise ValueError('axis must be 0 or 1')
        return _checked(getattr(self._groups['sparse_norms'], name)(h, axis+1,
            n_values_out1=a.shape[1-axis], **options))['values_out']

    def matrix_power(self, a, power):
        _matrix(a, ('csr', 'csc'))
        from .sparse import Sparse
        return Sparse(self._groups)._owned('matrix_power_'+a._label, a._label,
            a._handle, power, group='sparse_matrix_functions')

    def shift_cache(self, a, sigma):
        from .sparse_complex_actions import ComplexSparseActions
        return ComplexSparseActions(self._groups).shift_cache(a, sigma)

    def eigs_operator(self, n, k, matvec, **options):
        from .sparse_complex_actions import ComplexSparseActions
        return ComplexSparseActions(self._groups).eigen_operator(n, k, matvec, **options)


    def expm_multiply_operator(self, n, b, matvec, norm_bound, **options):
        from .sparse_complex_actions import ComplexSparseActions
        return ComplexSparseActions(self._groups).expm_multiply_operator(n, b, matvec, norm_bound, **options)


    def funm_multiply_operator(self, n, b, matvec, f, **options):
        from .sparse_complex_actions import ComplexSparseActions
        return ComplexSparseActions(self._groups).funm_multiply_operator(n, b, matvec, f, **options)

    def inv(self, a, **options):
        _matrix(a, ('csr', 'csc'))
        from .sparse import Sparse
        return Sparse(self._groups)._owned('inv_'+a._label, a._label,
            a._handle, group='sparse_matrix_functions', **options)

    def expm_multiply(self, a, b, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_actions import ComplexSparseActions
            return ComplexSparseActions(self._groups).expm_multiply(a, b, **options)
        from .sparse_real_actions import RealSparseActions
        return RealSparseActions(self._groups).expm_multiply(a, b, **options)

    def funm_multiply(self, a, b, f, **options):
        if isinstance(a, SparseMatrix) and a._label in ('csr_complex', 'csc_complex'):
            from .sparse_complex_actions import ComplexSparseActions
            return ComplexSparseActions(self._groups).funm_multiply(a, b, f, **options)
        from .sparse_real_actions import RealSparseActions
        return RealSparseActions(self._groups).funm_multiply(a, b, f, **options)

    def funm_multiply_real_operator(self, n, b, matvec, f, **options):
        from .sparse_real_actions import RealSparseActions
        return RealSparseActions(self._groups).funm_multiply_operator(n, b, matvec, f, **options)

    def onenormest(self, a, **options):
        from .sparse_real_actions import RealSparseActions
        return RealSparseActions(self._groups).onenormest(a, **options)

    def expm(self, a, **options):
        from .sparse_real_actions import RealSparseActions
        return RealSparseActions(self._groups).expm(a, **options)
