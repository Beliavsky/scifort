# SPDX-License-Identifier: MIT
"""Real sparse matrix actions and norm witnesses above generated interfaces."""
from dataclasses import dataclass
import numpy as np
from .sparse import Sparse, _checked
from .sparse_solvers import _matrix, _real_array

REAL_ACTION_GROUPS = ('sparse_real_expm_actions', 'sparse_real_funm',
                      'sparse_real_norm_estimator', 'sparse_real_exponential')


@dataclass(frozen=True)
class RealSparseActionResult:
    """Copied real action values, native completion code and diagnostics."""
    y: np.ndarray
    info: int
    diagnostics: dict


@dataclass(frozen=True)
class SparseNormEstimate:
    """Lower one-norm estimate and copied witnesses v and A*v."""
    estimate: float
    v: np.ndarray
    w: np.ndarray
    info: int


def _action(result, interval=False):
    out = _checked(result)
    y = np.moveaxis(out['y'], -1, 0) if interval else out['y']
    return RealSparseActionResult(y, int(out['native_info']),
        {k:v for k,v in out.items() if k not in ('y', 'native_info') and not k.startswith('used_')})


class RealSparseActions:
    """Real CSR exponentials, analytic Krylov actions and deterministic norm estimates."""
    def __init__(self, groups):
        self._groups = groups
    def expm_multiply(self, a, b, *, start=None, stop=None, num=None, **options):
        h = _matrix(a); rank = np.ndim(b)
        if rank not in (1, 2):
            raise TypeError('right-hand side must be a vector or matrix')
        b = _real_array(b, rank)
        n = a.shape[0]
        if b.shape[0] != n:
            raise ValueError('right-hand side row count disagrees with matrix')
        interval = any(v is not None for v in (start, stop, num))
        prefix = [h, b]
        if interval:
            if any(v is None for v in (start, stop, num)) or options.get('t') is not None:
                raise ValueError('an interval requires start, stop and num together, without t')
            if isinstance(num, (bool, np.bool_)) or not isinstance(num, (int, np.integer)):
                raise TypeError('sample count must be an integer')
            if not 1 <= num <= np.iinfo(np.intc).max:
                raise ValueError('sample count is outside its valid range')
            options.pop('t', None)
            prefix += [start, stop, int(num)]
        shape = [n]+([] if b.ndim == 1 else [b.shape[1]])+([num] if interval else [])
        name = ('interval_' if interval else 'expm_')+('vector' if b.ndim == 1 else 'matrix')
        return _action(getattr(self._groups['sparse_real_expm_actions'], name)(*prefix,
            **{'n_y'+str(i+1):v for i,v in enumerate(shape)}, **options), interval)
    def funm_multiply(self, a, b, f, **options):
        h = _matrix(a); b = _real_array(b, 1)
        if b.shape != (a.shape[0],):
            raise ValueError('right-hand side length disagrees with matrix')
        return _action(self._groups['sparse_real_funm'].funm_csr(h, b, f,
            n_y1=a.shape[0], **options))
    def funm_multiply_operator(self, n, b, matvec, f, **options):
        if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)):
            raise TypeError('operator order must be an integer')
        if not 0 <= n <= np.iinfo(np.intc).max:
            raise ValueError('operator order is outside its valid range')
        b = _real_array(b, 1)
        if b.shape != (n,):
            raise ValueError('right-hand side length disagrees with operator order')
        return _action(self._groups['sparse_real_funm'].funm_operator(int(n), b, matvec, f,
            n_y1=int(n), **options))
    def onenormest(self, a, **options):
        h = _matrix(a); n = a.shape[0]
        out = _checked(self._groups['sparse_real_norm_estimator'].onenormest(h,
            n_v1=n, n_w1=n, **options))
        return SparseNormEstimate(float(out['values_out']), out['v'], out['w'], int(out['native_info']))
    def expm(self, a, **options):
        h = _matrix(a)
        return Sparse(self._groups)._owned('expm', 'csr', h, group='sparse_real_exponential', **options)
