# SPDX-License-Identifier: MIT
"""Complex sparse spectra and matrix actions above generated C interfaces."""
from dataclasses import dataclass
import numpy as np
from .sparse import SparseMatrix, _checked, _owner
from .sparse_solvers import SparseEigenResult, SparseSVDResult

ACTION_GROUPS = tuple('sparse_complex_'+name for name in
    ('hermitian', 'eigen', 'svd', 'shift', 'expm', 'funm', 'eigen_operator'))


def _matrix(a):
    if not isinstance(a, SparseMatrix) or a._label not in ('csr_complex', 'csc_complex'):
        raise TypeError('expected a complex SciFort CSR/CSC owner')
    if a.closed:
        raise ValueError('sparse matrix is closed')
    return a._handle, a._label.split('_')[0]


def _array(value, rank=None):
    if np.ma.isMaskedArray(value):
        raise TypeError('masked arrays are unsupported')
    a = np.asarray(value)
    if a.ndim not in ((1, 2) if rank is None else (rank,)):
        raise TypeError('expected the required vector/matrix rank')
    return a


def _integer(value, minimum, maximum=np.iinfo(np.intc).max):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError('expected an integer dimension or count')
    if not minimum <= value <= maximum:
        raise ValueError('dimension or count is outside its valid range')
    return int(value)


def _diagnostics(out, *exclude):
    return {k:v for k,v in out.items() if k not in (*exclude, 'native_info') and not k.startswith('used_')}


def _eigen(result):
    out = _checked(result)
    return SparseEigenResult(out['eigenvalues'], out['eigenvectors'], int(out['native_info']),
                             _diagnostics(out, 'eigenvalues', 'eigenvectors'))


@dataclass(frozen=True)
class SparseActionResult:
    """Copied action values and exact native completion code; time is axis zero."""
    y: np.ndarray
    info: int
    diagnostics: dict


def _action(result, interval=False):
    out = _checked(result)
    y = np.moveaxis(out['y'], -1, 0) if interval else out['y']
    return SparseActionResult(y, int(out['native_info']), _diagnostics(out, 'y'))


class ComplexShiftCache:
    """Caller-owned shifted LU and source snapshot, independent of its source owner."""
    def __init__(self, groups, handle):
        self._groups, self._handle, self._sigma = groups, handle, None
    @property
    def closed(self):
        return self._handle.closed
    @property
    def valid(self):
        return False if self.closed else bool(_checked(
            self._groups['sparse_complex_shift'].valid(self._handle))['values_out'])
    @property
    def sigma(self):
        return self._sigma
    def prepare(self, a, sigma):
        h, fmt = _matrix(a)
        sigma = complex(sigma)
        _checked(getattr(self._groups['sparse_complex_shift'], 'prepare_'+fmt)(h, sigma, cache=self._handle))
        self._sigma = sigma
        return self
    def close(self):
        self._handle.close()
    def __enter__(self):
        if self.closed:
            raise ValueError('shift cache is closed')
        return self
    def __exit__(self, *args):
        self.close()
    def __copy__(self):
        raise TypeError('shift caches require explicit construction')
    def __deepcopy__(self, memo):
        return self.__copy__()
    def __reduce_ex__(self, protocol):
        raise TypeError('native shift caches cannot be pickled')


class ComplexSparseActions:
    """Selected complex spectra and analytic actions with explicit operator callbacks."""
    def __init__(self, groups):
        self._groups = groups
    def shift_cache(self, a, sigma):
        _matrix(a)
        owner = ComplexShiftCache(self._groups, _owner(self._groups, 'shift_complex'))
        try:
            return owner.prepare(a, sigma)
        except BaseException:
            owner.close()
            raise
    def eigen(self, method, a, k, *, cache=None, **options):
        if method not in ('eigsh', 'eigs'):
            raise ValueError('expected eigsh or eigs for a complex sparse matrix')
        h, fmt = _matrix(a); n = a.shape[0]; k = _integer(k, 1, n-1)
        if options.get('v0') is not None:
            options['v0'] = _array(options['v0'], 1)
        name = method+'_'+fmt
        if cache is not None:
            if method != 'eigs' or not isinstance(cache, ComplexShiftCache):
                raise TypeError('shift caches require complex eigs')
            name += '_cached'; options['shift_cache'] = cache._handle
            if options.get('sigma') is None:
                options['sigma'] = cache.sigma
        group = 'sparse_complex_hermitian' if method == 'eigsh' else 'sparse_complex_eigen'
        return _eigen(getattr(self._groups[group], name)(h, k,
            n_eigenvalues1=k, n_eigenvectors1=n, n_eigenvectors2=k, n_residual_norms1=k, **options))
    def eigen_operator(self, n, k, matvec, *, inverse_matvec=None, **options):
        n = _integer(n, 2); k = _integer(k, 1, n-1)
        if options.get('v0') is not None:
            options['v0'] = _array(options['v0'], 1)
        name = 'eigs'
        if inverse_matvec is not None:
            if options.get('sigma') is None:
                raise ValueError('an inverse callback requires sigma')
            name = 'eigs_shifted'; options['inverse_matvec'] = inverse_matvec
        elif options.get('sigma') is not None:
            raise ValueError('sigma requires an inverse callback for a matrix-free operator')
        else:
            options.pop('sigma', None)
        return _eigen(getattr(self._groups['sparse_complex_eigen_operator'], name)(n, k, matvec,
            n_eigenvalues1=k, n_eigenvectors1=n, n_eigenvectors2=k, n_residual_norms1=k, **options))
    def svds(self, a, k, **options):
        h, fmt = _matrix(a); m, n = a.shape; k = _integer(k, 1, min(m, n))
        if options.get('v0') is not None:
            options['v0'] = _array(options['v0'], 1)
        out = _checked(getattr(self._groups['sparse_complex_svd'], 'svds_'+fmt)(h, k,
            n_u1=m, n_u2=k, n_s1=k, n_vh1=k, n_vh2=n, n_residual_norms1=k, **options))
        return SparseSVDResult(out['u'], out['s'], out['vh'], int(out['native_info']),
                              _diagnostics(out, 'u', 's', 'vh'))
    def _expm(self, source, b, n, *, operator=False, matvec=None, norm_bound=None,
              start=None, stop=None, num=None, **options):
        b = _array(b)
        if b.shape[0] != n:
            raise ValueError('right-hand side row count disagrees with the operator')
        interval = any(v is not None for v in (start, stop, num))
        prefix = [source[0], b] if not operator else [n, b, matvec, norm_bound]
        if interval:
            if any(v is None for v in (start, stop, num)) or options.get('t') is not None:
                raise ValueError('an interval requires start, stop and num together, without t')
            options.pop('t', None)
            num = _integer(num, 1); prefix += [start, stop, num]
        name = ('interval_' if interval else '')+('operator' if operator else source[1])
        name += '_vector' if b.ndim == 1 else '_block'
        shape = [n]+([] if b.ndim == 1 else [b.shape[1]])+([num] if interval else [])
        extents = {'n_y'+str(i+1):v for i,v in enumerate(shape)}
        return _action(getattr(self._groups['sparse_complex_expm'], name)(*prefix, **extents, **options), interval)
    def expm_multiply(self, a, b, **options):
        h, fmt = _matrix(a)
        return self._expm((h, fmt), b, a.shape[0], **options)
    def expm_multiply_operator(self, n, b, matvec, norm_bound, **options):
        n = _integer(n, 0)
        return self._expm(None, b, n, operator=True, matvec=matvec, norm_bound=norm_bound, **options)
    def _funm(self, source, b, n, f, *, operator=False, matvec=None, **options):
        b = _array(b)
        if b.shape[0] != n:
            raise ValueError('right-hand side row count disagrees with the operator')
        prefix = [n, b, matvec, f] if operator else [source[0], b, f]
        name = ('operator' if operator else source[1])+('_vector' if b.ndim == 1 else '_block')
        shape = [n]+([] if b.ndim == 1 else [b.shape[1]])
        return _action(getattr(self._groups['sparse_complex_funm'], name)(*prefix,
            **{'n_y'+str(i+1):v for i,v in enumerate(shape)}, **options))
    def funm_multiply(self, a, b, f, **options):
        h, fmt = _matrix(a)
        return self._funm((h, fmt), b, a.shape[0], f, **options)
    def funm_multiply_operator(self, n, b, matvec, f, **options):
        n = _integer(n, 0)
        return self._funm(None, b, n, f, operator=True, matvec=matvec, **options)
