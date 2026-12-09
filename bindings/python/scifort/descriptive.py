# SPDX-License-Identifier: MIT
"""Native descriptive statistics over NumPy axes, using packed slice calls."""
import math
import operator

import numpy as np

from ._runtime import ArrayResult
from .reductions import _axes, _buffers


def _integer(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f'{name} must be an integer')
    value = operator.index(value)
    if not 0 <= value <= np.iinfo(np.intc).max:
        raise ValueError(f'{name} must be a nonnegative C int')
    return value


def _flag(value, name):
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f'{name} must be boolean')
    return int(value)


def _scale(value):
    if isinstance(value, str):
        if value.lower() != 'normal':
            raise ValueError("scale name must be 'normal'")
        return dict(scale=1., normal_scale=1)
    return dict(scale=_scalar(value, 'scale'), normal_scale=0)


def _scalar(value, name):
    array = np.asarray(value)
    if array.ndim or array.dtype.kind not in 'buif':
        raise TypeError(f'{name} must be a real numeric scalar')
    return float(array)


class Descriptive:
    """Real descriptive statistics for ranks 1..15, with status and named results.

    An integer, tuple or None selects axes. Results use the native numerical
    conventions; see docs/descriptive_c_api.md for compatibility limitations.
    Empty-axis tuples and MAD keepdims are SciFort extensions.
    """
    def __init__(self, slices):
        self._slices = slices

    def _reduce(self, method, x, axis, nan_policy, keepdims, out, **options):
        original = np.asarray(x)
        if original.dtype.kind not in 'buif':
            raise TypeError('observations must be real numeric arrays')
        if not 1 <= original.ndim <= 15:
            raise ValueError('observations must have rank one through fifteen')
        axes = _axes(axis, original.ndim)
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        retained = tuple(i for i in range(original.ndim) if i not in axes)
        reduced = tuple(i for i in range(original.ndim) if i in axes)
        result_shape = (tuple(1 if i in axes else n for i, n in enumerate(original.shape))
                        if keepdims else tuple(original.shape[i] for i in retained))
        buffers = _buffers(out, result_shape, {'value': np.float64}, (original,))
        n_obs = math.prod(original.shape[i] for i in reduced)
        n_slices = math.prod(original.shape[i] for i in retained)
        if max(n_obs, n_slices, original.size) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        # Reduced coordinates vary first, then retained coordinates, all in
        # Fortran order. Each packed column is one complete native vector call.
        packed = np.asfortranarray(np.transpose(original, reduced + retained).reshape(
            (n_obs, n_slices), order='F'), dtype=np.float64)
        raw_out = {'value': buffers['value'].reshape(n_slices, order='F')} if buffers else None
        result = getattr(self._slices, method)(packed, nan_policy=policies[nan_policy],
                                              out=raw_out, **options)
        if nan_policy == 'raise' and result.status == 2:
            raise ValueError('observations contain NaN')
        values = buffers if buffers else {'value': result.outputs['value'].reshape(result_shape, order='F')}
        return ArrayResult(result.status, values)

    def sem(self, x, axis=0, ddof=1, nan_policy='propagate', keepdims=False, out=None):
        """Standard error; ddof defaults to one."""
        return self._reduce('sem', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'))

    def variation(self, x, axis=0, nan_policy='propagate', ddof=0, keepdims=False, out=None):
        """Standard deviation divided by the sample mean."""
        return self._reduce('variation', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'))

    def iqr(self, x, axis=None, rng=(25., 75.), scale=1., nan_policy='propagate',
            keepdims=False, out=None):
        """Type-7 percentile range; scalar numeric or 'normal' scale."""
        endpoints = np.asarray(rng)
        if endpoints.shape != (2,) or endpoints.dtype.kind not in 'buif':
            raise ValueError('rng must contain two real percentile endpoints')
        lower, upper = map(float, endpoints)
        if not (0 <= lower <= 100 and 0 <= upper <= 100):
            raise ValueError('percentile endpoints must be in [0,100]')
        return self._reduce('iqr', x, axis, nan_policy, keepdims, out,
                            lower=lower, upper=upper, **_scale(scale))

    def median_abs_deviation(self, x, axis=0, scale=1., nan_policy='propagate',
                             keepdims=False, out=None):
        """Median absolute deviation about the median; numeric/'normal' scale."""
        return self._reduce('median_abs_deviation', x, axis, nan_policy, keepdims, out,
                            **_scale(scale))

    def moment(self, x, order=1, axis=0, nan_policy='propagate', center=None,
               keepdims=False, out=None):
        """Scalar nonnegative moment order, centered on mean or a fixed scalar."""
        return self._reduce('moment', x, axis, nan_policy, keepdims, out,
                            order=_integer(order, 'order'), has_center=int(center is not None),
                            center=0. if center is None else _scalar(center, 'center'))

    def skew(self, x, axis=0, bias=True, nan_policy='propagate', keepdims=False, out=None):
        """Skewness, optionally corrected for sample-size bias."""
        return self._reduce('skew', x, axis, nan_policy, keepdims, out,
                            bias=_flag(bias, 'bias'))

    def kurtosis(self, x, axis=0, fisher=True, bias=True, nan_policy='propagate',
                 keepdims=False, out=None):
        """Fisher excess or Pearson kurtosis, optionally bias corrected."""
        return self._reduce('kurtosis', x, axis, nan_policy, keepdims, out,
                            fisher=_flag(fisher, 'fisher'), bias=_flag(bias, 'bias'))
