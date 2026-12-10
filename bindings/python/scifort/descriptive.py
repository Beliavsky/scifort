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


def _limits(limits, inclusive):
    if limits is None:
        limits = (None, None)
    try:
        lower, upper = limits
        include_lower, include_upper = inclusive
    except (TypeError, ValueError):
        raise ValueError('limits and inclusive must each contain two entries') from None
    return dict(has_lower=int(lower is not None),
                lower_limit=0. if lower is None else _scalar(lower, 'lower limit'),
                has_upper=int(upper is not None),
                upper_limit=0. if upper is None else _scalar(upper, 'upper limit'),
                include_lower=_flag(include_lower, 'lower inclusive'),
                include_upper=_flag(include_upper, 'upper inclusive'))


class Descriptive:
    """Real descriptive statistics for ranks 1..15, with status and named results.

    An integer, tuple or None selects axes. Results use the native numerical
    conventions; see docs/descriptive_c_api.md for compatibility limitations.
    Empty-axis tuples and MAD keepdims are SciFort extensions.
    """
    def __init__(self, slices):
        self._slices = slices

    def mode(self, x, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Modal values and intc counts; NaNs form a category under propagation."""
        return self._multi_reduce('mode', x, axis, nan_policy, keepdims, out,
                                  {'mode': 'mode_value', 'count': 'count_value'})

    def describe(self, x, axis=0, ddof=1, bias=True, nan_policy='propagate',
                 keepdims=False, out=None):
        """Seven native descriptive outputs, including intc observation counts."""
        fields = dict(nobs='nobs', minimum='minimum', maximum='maximum', mean='mean_value',
                      variance='variance', skewness='skewness', kurtosis='kurtosis')
        return self._multi_reduce('describe', x, axis, nan_policy, keepdims, out, fields,
                                  ddof=_integer(ddof, 'ddof'), bias=_flag(bias, 'bias'))

    def _multi_reduce(self, method, x, axis, nan_policy, keepdims, out, fields, **options):
        original = np.asarray(x)
        if original.dtype.kind not in 'buif':
            raise TypeError('observations must be real numeric arrays')
        if not 1 <= original.ndim <= 15:
            raise ValueError('observations must have rank one through fifteen')
        if method == 'describe' and not original.size:
            raise ValueError('describe requires nonempty observations')
        axes = tuple(sorted(_axes(axis, original.ndim)))
        retained = tuple(i for i in range(original.ndim) if i not in axes)
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        shape = (tuple(1 if i in axes else n for i,n in enumerate(original.shape)) if keepdims else
                 tuple(original.shape[i] for i in retained))
        rows = math.prod(original.shape[i] for i in axes)
        columns = math.prod(original.shape[i] for i in retained)
        if max(rows, columns, original.size) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        if method == 'mode' and rows == np.iinfo(np.intc).max:
            raise ValueError('mode requires fewer than the maximum C-int observations per slice')
        dtypes = {name: np.intc if name in ('nobs','count') else np.float64 for name in fields}
        buffers = _buffers(out, shape, dtypes, (original,))
        packed = np.asfortranarray(np.transpose(original, axes+retained).reshape(
            (rows, columns), order='F'), dtype=np.float64)
        raw_out = {fields[k]: v.reshape(columns, order='F') for k,v in buffers.items()} if buffers else None
        result = getattr(self._slices, method)(packed, nan_policy=policies[nan_policy], out=raw_out, **options)
        if nan_policy == 'raise' and result.status == 2:
            raise ValueError('observations contain NaN')
        values = buffers if buffers else {k: result.outputs[v].reshape(shape, order='F') for k,v in fields.items()}
        return ArrayResult(result.status, values)

    def trimboth(self, x, proportiontocut, axis=0, out=None):
        """Return sorted observations after removing a fraction from each tail."""
        return self._trim_array('trimboth', x, proportiontocut, axis, out)

    def trim1(self, x, proportiontocut, tail='right', axis=0, out=None):
        """Return sorted observations after removing a fraction from one tail."""
        if not isinstance(tail, str) or tail not in ('left', 'right'):
            raise ValueError('tail must be left or right')
        return self._trim_array('trim1', x, proportiontocut, axis, out,
                                tail_code=1 if tail == 'left' else 2)

    def _trim_array(self, method, x, proportiontocut, axis, out, **options):
        original = np.asarray(x)
        if original.dtype.kind not in 'buif':
            raise TypeError('observations must be real numeric arrays')
        if not 1 <= original.ndim <= 15:
            raise ValueError('observations must have rank one through fifteen')
        fraction = _scalar(proportiontocut, 'proportiontocut')
        maximum = .5 if method == 'trimboth' else 1.
        if not 0. <= fraction <= maximum:
            raise ValueError(f'proportiontocut must be finite and in [0,{maximum}]')
        if axis is None:
            moved = original.reshape((original.size,), order='C')
        else:
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer or None')
            selected = _axes(operator.index(axis), original.ndim)[0]
            moved = np.moveaxis(original, selected, 0)
        rows, columns = moved.shape[0], math.prod(moved.shape[1:])
        if max(rows, columns, original.size) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        cut = int(fraction*rows)
        kept = rows if not original.size else rows-cut*(2 if method == 'trimboth' else 1)
        moved_shape = (kept,)+moved.shape[1:]
        shape = moved_shape
        if axis is not None:
            shape = list(original.shape)
            shape[selected] = kept
            shape = tuple(shape)
        buffers = _buffers(out, shape, {'value': np.float64}, (original,))
        packed = np.array(moved.reshape((rows,columns), order='C'), dtype=np.float64, order='F', copy=True)
        result = getattr(self._slices, method)(packed, fraction, n_keep=kept, **options)
        values = result.outputs['value'].reshape(moved_shape, order='C')
        if axis is not None:
            values = np.moveaxis(values, 0, selected)
        if buffers:
            if result.status == 0:
                buffers['value'][...] = values
            return ArrayResult(result.status, buffers)
        return ArrayResult(result.status, {'value': values})

    def rankdata(self, x, method='average', axis=None, nan_policy='propagate', out=None):
        """Stable ranks; axis=None returns a vector flattened in NumPy C order."""
        methods = {'average': 1, 'min': 2, 'max': 3, 'dense': 4, 'ordinal': 5}
        if not isinstance(method, str) or method not in methods:
            raise ValueError('method must be average, min, max, dense or ordinal')
        original = np.asarray(x)
        if original.dtype.kind not in 'buif':
            raise TypeError('observations must be real numeric arrays')
        if not 1 <= original.ndim <= 15:
            raise ValueError('observations must have rank one through fifteen')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        if axis is None:
            shape = (original.size,)
            moved = original.reshape(shape, order='C')
            rows, columns = original.size, 1
        else:
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer or None')
            selected = _axes(operator.index(axis), original.ndim)[0]
            shape = original.shape
            moved = np.moveaxis(original, selected, 0)
            rows, columns = moved.shape[0], math.prod(moved.shape[1:])
        if max(rows, columns, original.size) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        buffers = _buffers(out, shape, {'value': np.float64}, (original,))
        packed = np.array(moved.reshape((rows, columns), order='C'),
                          dtype=np.float64, order='F', copy=True)
        result = self._slices.rankdata(packed, method_code=methods[method],
                                      nan_policy=policies[nan_policy])
        if nan_policy == 'raise' and result.status == 2:
            raise ValueError('observations contain NaN')
        values = result.outputs['value'].reshape(moved.shape, order='C')
        if axis is not None:
            values = np.moveaxis(values, 0, selected)
        if buffers:
            if result.status == 0:
                buffers['value'][...] = values
            return ArrayResult(result.status, buffers)
        return ArrayResult(result.status, {'value': values})

    def tiecorrect(self, rankvals, axis=None, keepdims=False, out=None):
        """Native tie correction; array axes are a SciFort extension."""
        return self._reduce('tiecorrect', rankvals, axis, 'propagate', keepdims, out)

    def circmean(self, x, high=math.tau, low=0., axis=None, nan_policy='propagate',
                 keepdims=False, out=None):
        """Circular mean in [low, high), for a finite positive normal period."""
        return self._reduce('circmean', x, axis, nan_policy, keepdims, out,
                            **self._circular_bounds(high, low))

    def circvar(self, x, high=math.tau, low=0., axis=None, nan_policy='propagate',
                keepdims=False, out=None):
        """Circular variance, independent of angle units."""
        return self._reduce('circvar', x, axis, nan_policy, keepdims, out,
                            **self._circular_bounds(high, low))

    def circstd(self, x, high=math.tau, low=0., axis=None, nan_policy='propagate',
                normalize=False, keepdims=False, out=None):
        """Circular standard deviation in angle units, or normalized radians."""
        return self._reduce('circstd', x, axis, nan_policy, keepdims, out,
                            normalize=_flag(normalize, 'normalize'),
                            **self._circular_bounds(high, low))

    @staticmethod
    def _circular_bounds(high, low):
        high, low = _scalar(high, 'high'), _scalar(low, 'low')
        period = high-low
        if not (math.isfinite(high) and math.isfinite(low) and math.isfinite(period)
                and period >= np.finfo(np.float64).tiny):
            raise ValueError('high-low must be finite and at least the smallest positive normal float64')
        if not math.isfinite(math.tau/period):
            raise ValueError('the circular angle scaling factor must be finite')
        return dict(high=high, low=low)

    def kstat(self, x, n=2, axis=None, nan_policy='propagate', keepdims=False, out=None):
        """Unbiased cumulant estimator of order n in 1..4."""
        order = _integer(n, 'n')
        if not 1 <= order <= 4:
            raise ValueError('n must be in 1..4')
        return self._reduce('kstat', x, axis, nan_policy, keepdims, out, order=order)

    def kstatvar(self, x, n=2, axis=None, nan_policy='propagate', keepdims=False, out=None):
        """Variance estimate for a k-statistic of order n in 1..2."""
        order = _integer(n, 'n')
        if not 1 <= order <= 2:
            raise ValueError('n must be in 1..2')
        return self._reduce('kstatvar', x, axis, nan_policy, keepdims, out, order=order)

    def trim_mean(self, x, proportiontocut, axis=0, nan_policy='propagate',
                  keepdims=False, out=None):
        """Remove floor(proportiontocut*n) values per tail, then take the native mean."""
        proportiontocut = _scalar(proportiontocut, 'proportiontocut')
        if not 0. <= proportiontocut <= .5:
            raise ValueError('proportiontocut must be finite and in [0,0.5]')
        return self._reduce('trim_mean', x, axis, nan_policy, keepdims, out,
                            proportiontocut=proportiontocut)

    def tmean(self, x, limits=None, inclusive=(True, True), axis=None,
              nan_policy='propagate', keepdims=False, out=None):
        """Mean of values within optional lower and upper limits."""
        return self._reduce('tmean', x, axis, nan_policy, keepdims, out,
                            **_limits(limits, inclusive))

    def tvar(self, x, limits=None, inclusive=(True, True), axis=0, ddof=1,
             nan_policy='propagate', keepdims=False, out=None):
        """Variance of values within optional limits, with a divisor adjustment."""
        return self._reduce('tvar', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'), **_limits(limits, inclusive))

    def tstd(self, x, limits=None, inclusive=(True, True), axis=0, ddof=1,
             nan_policy='propagate', keepdims=False, out=None):
        """Standard deviation of values within optional limits."""
        return self._reduce('tstd', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'), **_limits(limits, inclusive))

    def tsem(self, x, limits=None, inclusive=(True, True), axis=0, ddof=1,
             nan_policy='propagate', keepdims=False, out=None):
        """Standard error of the mean of values within optional limits."""
        return self._reduce('tsem', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'), **_limits(limits, inclusive))

    def tmin(self, x, lowerlimit=None, axis=0, inclusive=True, nan_policy='propagate',
             keepdims=False, out=None):
        """Minimum after applying an optional lower value limit."""
        return self._reduce('tmin', x, axis, nan_policy, keepdims, out,
                            has_lower=int(lowerlimit is not None),
                            lower_limit=0. if lowerlimit is None else _scalar(lowerlimit, 'lowerlimit'),
                            include_lower=_flag(inclusive, 'inclusive'))

    def tmax(self, x, upperlimit=None, axis=0, inclusive=True, nan_policy='propagate',
             keepdims=False, out=None):
        """Maximum after applying an optional upper value limit."""
        return self._reduce('tmax', x, axis, nan_policy, keepdims, out,
                            has_upper=int(upperlimit is not None),
                            upper_limit=0. if upperlimit is None else _scalar(upperlimit, 'upperlimit'),
                            include_upper=_flag(inclusive, 'inclusive'))

    def gstd(self, x, axis=0, ddof=1, nan_policy='propagate', keepdims=False, out=None):
        """Geometric standard deviation, reducing the selected axes."""
        return self._reduce('gstd', x, axis, nan_policy, keepdims, out,
                            ddof=_integer(ddof, 'ddof'))

    def zscore(self, x, axis=0, ddof=0, nan_policy='propagate', out=None):
        """Standardize each selected-axis slice, preserving the input shape."""
        return self._standardize('zscore', x, None, axis, ddof, nan_policy, out)

    def gzscore(self, x, axis=0, ddof=0, nan_policy='propagate', out=None):
        """Standardize logarithms of observations, preserving the input shape."""
        return self._standardize('gzscore', x, None, axis, ddof, nan_policy, out)

    def zmap(self, scores, compare, axis=0, ddof=0, nan_policy='propagate', out=None):
        """Standardize scores against independent reference-sample slices."""
        return self._standardize('zmap', scores, compare, axis, ddof, nan_policy, out)

    def _standardize(self, method, x, compare, axis, ddof, nan_policy, out):
        originals = (np.asarray(x),) if compare is None else (np.asarray(x), np.asarray(compare))
        for array in originals:
            if array.dtype.kind not in 'buif':
                raise TypeError('observations must be real numeric arrays')
            if not 1 <= array.ndim <= 15:
                raise ValueError('observations must have rank one through fifteen')
        rank = max(a.ndim for a in originals)
        arrays = [a.reshape((1,)*(rank-a.ndim)+a.shape) for a in originals]
        axes = tuple(sorted(_axes(axis, rank)))
        retained = tuple(i for i in range(rank) if i not in axes)
        retained_shape = np.broadcast_shapes(*(tuple(a.shape[i] for i in retained) for a in arrays))
        target = list(arrays[0].shape)
        for i, n in zip(retained, retained_shape):
            target[i] = n
        shape = tuple(target)
        ddof = _integer(ddof, 'ddof')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        buffers = _buffers(out, shape, {'value': np.float64}, originals)
        columns = math.prod(retained_shape)
        counts = [math.prod(a.shape[i] for i in axes) for a in arrays]
        if max(columns, *counts, *(columns*n for n in counts)) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        packed = []
        for a, count in zip(arrays, counts):
            expanded = list(a.shape)
            for i, n in zip(retained, retained_shape):
                expanded[i] = n
            view = np.broadcast_to(a, expanded)
            # Separate copies also satisfy the raw ABI's input-alias restrictions.
            packed.append(np.array(np.transpose(view, axes+retained).reshape(
                (count, columns), order='F'), dtype=np.float64, order='F', copy=True))
        options = dict(ddof=ddof, nan_policy=policies[nan_policy])
        if compare is not None:
            options['compare'] = packed[1]
        result = getattr(self._slices, method)(packed[0], **options)
        if nan_policy == 'raise' and result.status == 2:
            raise ValueError('observations or comparison samples contain NaN')
        packed_shape = tuple(shape[i] for i in axes+retained)
        values = result.outputs['value'].reshape(packed_shape, order='F')
        values = np.transpose(values, np.argsort(axes+retained))
        if buffers:
            if result.status == 0:
                buffers['value'][...] = values
            return ArrayResult(result.status, buffers)
        return ArrayResult(result.status, {'value': values})

    def _reduce(self, method, x, axis, nan_policy, keepdims, out, *, weights=None, **options):
        original = np.asarray(x)
        if original.dtype.kind not in 'buif':
            raise TypeError('observations must be real numeric arrays')
        if not 1 <= original.ndim <= 15:
            raise ValueError('observations must have rank one through fifteen')
        inputs = (original,)
        data = original
        weight_array = None
        if weights is not None:
            weight_array = np.asarray(weights)
            if weight_array.dtype.kind not in 'buif':
                raise TypeError('weights must be real numeric arrays or scalars')
            inputs += (weight_array,)
            data, weight_array = np.broadcast_arrays(original, weight_array)
        if data.ndim > 15:
            raise ValueError('the joint broadcast rank must not exceed fifteen')
        axes = _axes(axis, data.ndim)
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        retained = tuple(i for i in range(data.ndim) if i not in axes)
        reduced = tuple(i for i in range(data.ndim) if i in axes)
        result_shape = (tuple(1 if i in axes else n for i, n in enumerate(data.shape))
                        if keepdims else tuple(data.shape[i] for i in retained))
        buffers = _buffers(out, result_shape, {'value': np.float64}, inputs)
        n_obs = math.prod(data.shape[i] for i in reduced)
        n_slices = math.prod(data.shape[i] for i in retained)
        if max(n_obs, n_slices, data.size) > np.iinfo(np.intc).max:
            raise ValueError('packed extents and element count must fit a C int')
        # Reduced coordinates vary first, then retained coordinates, all in
        # Fortran order. Each packed column is one complete native vector call.
        packed = np.asfortranarray(np.transpose(data, reduced + retained).reshape(
            (n_obs, n_slices), order='F'), dtype=np.float64)
        if method in ('gmean', 'hmean', 'pmean'):
            options['has_weights'] = int(weight_array is not None)
            options['weights'] = (np.empty_like(packed, order='F') if weight_array is None else np.array(
                np.transpose(weight_array, reduced + retained).reshape((n_obs, n_slices), order='F'),
                dtype=np.float64, order='F', copy=True))
        raw_out = {'value': buffers['value'].reshape(n_slices, order='F')} if buffers else None
        result = getattr(self._slices, method)(packed, nan_policy=policies[nan_policy],
                                              out=raw_out, **options)
        if nan_policy == 'raise' and result.status == 2:
            raise ValueError('observations or active weights contain NaN')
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

    def gmean(self, x, axis=0, weights=None, nan_policy='propagate', keepdims=False, out=None):
        """Geometric mean of nonnegative data, with trailing broadcast weights."""
        return self._reduce('gmean', x, axis, nan_policy, keepdims, out, weights=weights)

    def hmean(self, x, axis=0, weights=None, nan_policy='propagate', keepdims=False, out=None):
        """Harmonic mean of nonnegative data, with trailing broadcast weights."""
        return self._reduce('hmean', x, axis, nan_policy, keepdims, out, weights=weights)

    def pmean(self, x, p, axis=0, weights=None, nan_policy='propagate', keepdims=False, out=None):
        """Power mean; p=0 selects geometric and p=-1 selects harmonic mean."""
        return self._reduce('pmean', x, axis, nan_policy, keepdims, out,
                            weights=weights, p=_scalar(p, 'p'))
