# SPDX-License-Identifier: MIT
"""Complex sparse solver conventions above generated descriptor-free adapters."""
import numpy as np
from .sparse import SparseMatrix, _checked, _owner
from .sparse_solvers import _solution

COMPLEX_SOLVER_GROUPS = tuple('sparse_complex_'+s for s in
    ('iterative', 'lsmr', 'lsqr', 'direct', 'triangular', 'factors'))


def _array(value, rank=None):
    if np.ma.isMaskedArray(value):
        raise TypeError('masked solver arrays are unsupported')
    a = np.asarray(value)
    if a.ndim not in ((1, 2) if rank is None else (rank,)):
        raise TypeError('right-hand side must have the required vector/matrix rank')
    return a


def _matrix(a):
    if not isinstance(a, SparseMatrix) or a._label not in ('csr_complex', 'csc_complex'):
        raise TypeError('expected a complex SciFort CSR/CSC owner')
    if a.closed:
        raise ValueError('sparse matrix is closed')
    return a._handle, a._label.split('_')[0]


class ComplexSparseFactor:
    """Independent complex LU/ILU owner; close explicitly or use a context manager."""
    def __init__(self, groups, label, handle, n):
        self._groups, self._label, self._handle, self._n = groups, label, handle, n
    @property
    def closed(self):
        return self._handle.closed
    @property
    def valid(self):
        if self.closed:
            return False
        group, name = ('direct', 'valid_splu') if self._label == 'lu_complex' else ('factors', 'valid_ilu0')
        return bool(_checked(getattr(self._groups['sparse_complex_'+group], name)(self._handle))['values_out'])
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
    def solve(self, b, **options):
        b = _array(b)
        if b.shape[0] != self._n:
            raise ValueError('right-hand side row count disagrees with factor')
        if self._label == 'ilu_complex':
            if b.ndim != 1:
                raise TypeError('native complex ILU solve requires a vector')
            method = self._groups['sparse_complex_factors'].ilu0_solve
        else:
            method = getattr(self._groups['sparse_complex_direct'],
                             'splu_solve_'+('vector' if b.ndim == 1 else 'matrix'))
        extents = dict(n_x1=self._n)
        if b.ndim == 2:
            extents['n_x2'] = b.shape[1]
        return _solution(method(self._handle, b, **extents, **options))


class ComplexSparseSolvers:
    """Complex systems and rectangular least squares with exact native stop codes."""
    def __init__(self, groups):
        self._groups = groups
    def iterative(self, method, a, b, *, ilu=None, **options):
        if method not in ('cg', 'bicg', 'bicgstab', 'gmres', 'qmr'):
            raise ValueError('unsupported complex iterative solver')
        h, fmt = _matrix(a); b = _array(b, 1)
        if b.shape != (a.shape[0],):
            raise ValueError('right-hand side length disagrees with matrix')
        if options.get('x0') is not None:
            options['x0'] = _array(options['x0'], 1)
        name = method+'_'+fmt
        if ilu is not None:
            if method == 'cg':
                raise ValueError('complex CG has no native ILU option')
            if not isinstance(ilu, ComplexSparseFactor) or ilu._label != 'ilu_complex':
                raise TypeError('expected a complex SciFort ILU factor')
            name += '_ilu'; options['ilu'] = ilu._handle
        return _solution(getattr(self._groups['sparse_complex_iterative'], name)(
            h, b, n_x1=a.shape[1], **options))
    def least_squares(self, method, a, b, **options):
        if method not in ('lsmr', 'lsqr'):
            raise ValueError('expected lsmr or lsqr')
        h, fmt = _matrix(a); b = _array(b, 1)
        if b.shape != (a.shape[0],):
            raise ValueError('right-hand side length disagrees with matrix')
        if options.get('x0') is not None:
            options['x0'] = _array(options['x0'], 1)
        extents = dict(n_x1=a.shape[1])
        if method == 'lsqr':
            extents['n_var1'] = a.shape[1]
        return _solution(getattr(self._groups['sparse_complex_'+method], method+'_'+fmt)(
            h, b, **extents, **options))
    def factorize(self, a, *, method='splu', **options):
        if method not in ('splu', 'ilu0'):
            raise ValueError('expected splu or ilu0 for complex factors')
        h, fmt = _matrix(a); n = a.shape[0]
        if method == 'ilu0' and fmt != 'csr':
            raise TypeError('native complex ILU construction requires CSR')
        label = 'lu_complex' if method == 'splu' else 'ilu_complex'
        dest = _owner(self._groups, label)
        group, name = ('direct', 'splu_'+fmt) if method == 'splu' else ('factors', 'ilu0')
        try:
            _checked(getattr(self._groups['sparse_complex_'+group], name)(h, factor=dest, **options))
        except BaseException:
            dest.close()
            raise
        return ComplexSparseFactor(self._groups, label, dest, n)
    def spsolve(self, a, b, *, triangular=False, **options):
        h, fmt = _matrix(a); b = _array(b)
        if b.shape[0] != a.shape[0]:
            raise ValueError('right-hand side row count disagrees with matrix')
        name = ('triangular_' if triangular else 'spsolve_')+fmt+('_vector' if b.ndim == 1 else '_matrix')
        extents = dict(n_x1=a.shape[1])
        if b.ndim == 2:
            extents['n_x2'] = b.shape[1]
        return _solution(getattr(self._groups['sparse_complex_'+('triangular' if triangular else 'direct')], name)(
            h, b, **extents, **options))
