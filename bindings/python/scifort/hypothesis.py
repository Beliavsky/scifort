# SPDX-License-Identifier: MIT
"""Batch native hypothesis tests using explicit column-slice C interfaces."""
import math

import numpy as np

from ._runtime import ArrayResult
from .descriptive import _flag
from .reductions import _axes, _buffers


def _real(value):
    array = np.asarray(value)
    if array.dtype.kind not in 'buif':
        raise TypeError('observations and real parameters must be real numeric arrays')
    return array


def _alternative(value):
    names = {'two-sided': 0, 'less': 1, 'greater': 2}
    if not isinstance(value, str) or value not in names:
        raise ValueError('alternative must be two-sided, less or greater')
    return names[value]


class Hypothesis:
    """Seven existing native tests with batched outputs and NumPy-style axes.

    Results carry status and named statistic/pvalue arrays, plus df for t-tests.
    See docs/hypothesis_c_api.md for native numerical compatibility limits.
    """
    def __init__(self, slices):
        self._slices = slices

    def ttest_1samp(self, x, popmean, axis=0, nan_policy='propagate',
                    alternative='two-sided', keepdims=False, out=None):
        """One-sample t-test; popmean broadcasts over retained coordinates."""
        return self._samples('ttest_1samp', x, None, axis, nan_policy, alternative,
                             keepdims, out, popmean=popmean)

    def ttest_ind(self, x, y, axis=0, equal_var=True, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Independent pooled-variance or Welch tests; sample lengths may differ."""
        return self._samples('ttest_ind', x, y, axis, nan_policy, alternative,
                             keepdims, out, equal_var=_flag(equal_var, 'equal_var'))

    def ttest_rel(self, x, y, axis=0, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Paired t-test with matched reduced extents and paired NaN omission."""
        return self._samples('ttest_rel', x, y, axis, nan_policy, alternative, keepdims, out)

    def pearsonr(self, x, y, axis=0, alternative='two-sided',
                 nan_policy='propagate', keepdims=False, out=None):
        """Paired Pearson correlation tests, independently for each retained slice."""
        return self._samples('pearsonr', x, y, axis, nan_policy, alternative, keepdims, out)

    def spearmanr(self, x, y, axis=0, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Paired Spearman tests; returns slice-wise coefficients, not a matrix."""
        return self._samples('spearmanr', x, y, axis, nan_policy, alternative, keepdims, out)

    def mannwhitneyu(self, x, y, use_continuity=True, alternative='two-sided',
                     axis=0, method='asymptotic', nan_policy='propagate',
                     keepdims=False, out=None):
        """Tie-corrected asymptotic U tests; exact/automatic methods are unavailable."""
        if not isinstance(method, str) or method != 'asymptotic':
            raise ValueError('only method=asymptotic is supported by the native implementation')
        return self._samples('mannwhitneyu', x, y, axis, nan_policy, alternative,
                             keepdims, out, use_continuity=_flag(use_continuity, 'use_continuity'))

    def _samples(self, method, x, y, axis, nan_policy, alternative, keepdims, out, **options):
        originals = [_real(x)] + ([] if y is None else [_real(y)])
        if any(not 1 <= a.ndim <= 15 for a in originals):
            raise ValueError('samples must have rank one through fifteen')
        rank = max(a.ndim for a in originals)
        arrays = [a.reshape((1,)*(rank-a.ndim)+a.shape) for a in originals]
        axes = tuple(sorted(_axes(axis, rank)))
        retained = tuple(i for i in range(rank) if i not in axes)
        shape = np.broadcast_shapes(*(tuple(a.shape[i] for i in retained) for a in arrays))
        if method in ('ttest_rel', 'pearsonr', 'spearmanr'):
            if any(arrays[0].shape[i] != arrays[1].shape[i] for i in axes):
                raise ValueError('paired samples require identical extents along reduced axes')
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        alternative_code = _alternative(alternative)
        columns = math.prod(shape)
        rows = [math.prod(a.shape[i] for i in axes) for a in arrays]
        maximum = np.iinfo(np.intc).max
        if max(columns, *rows, *(columns*n for n in rows)) > maximum:
            raise ValueError('packed dimensions and element counts must fit a C int')
        if method in ('ttest_ind', 'mannwhitneyu') and sum(rows) >= maximum:
            raise ValueError('combined sample length must be smaller than the maximum C int')
        if ((method == 'spearmanr' and rows[0] > maximum//2) or
                (method == 'mannwhitneyu' and sum(rows) > maximum//2)):
            raise ValueError('twice the ranked observation count must fit a C int')
        if method == 'ttest_1samp':
            popmean = _real(options.pop('popmean'))
            originals.append(popmean)
            if popmean.ndim == rank and all(popmean.shape[i] == 1 for i in axes):
                popmean = np.squeeze(popmean, axis=axes)
            options['popmean'] = np.array(np.broadcast_to(popmean, shape).reshape(columns, order='F'),
                                           dtype=np.float64, order='F', copy=True)
        target = shape
        if keepdims:
            sizes = iter(shape)
            target = tuple(1 if i in axes else next(sizes) for i in range(rank))
        fields = ('statistic', 'pvalue', 'df') if method.startswith('ttest') else ('statistic', 'pvalue')
        buffers = _buffers(out, target, dict.fromkeys(fields, np.float64), originals)
        packed = []
        for a, n in zip(arrays, rows):
            expanded = list(a.shape)
            for i, extent in zip(retained, shape):
                expanded[i] = extent
            packed.append(np.array(np.transpose(np.broadcast_to(a, expanded), axes+retained).reshape(
                (n, columns), order='F'), dtype=np.float64, order='F', copy=True))
        if y is not None:
            options['y'] = packed[1]
        raw_out = {k: v.reshape(columns, order='F') for k, v in buffers.items()} if buffers else None
        result = getattr(self._slices, method)(packed[0], alternative_code=alternative_code,
                    nan_policy=policies[nan_policy], out=raw_out, **options)
        if result.status == 2:
            raise ValueError('observations contain NaN')
        values = buffers if buffers else {k: v.reshape(target, order='F') for k, v in result.outputs.items()}
        return ArrayResult(result.status, values)

    def ttest_ind_from_stats(self, mean1, std1, nobs1, mean2, std2, nobs2,
                             equal_var=True, alternative='two-sided', out=None):
        """Broadcast summary inputs; observation counts require integer values."""
        values = [mean1, std1, nobs1, mean2, std2, nobs2]
        originals = []
        limits = np.iinfo(np.intc)
        for i, value in enumerate(values):
            a = np.asarray(value)
            if i in (2, 5):
                if a.dtype.kind not in 'iu':
                    raise TypeError('observation counts must be integer arrays or scalars')
                if np.any(a < limits.min) or np.any(a > limits.max):
                    raise ValueError('observation counts must fit a C int')
            else:
                a = _real(value)
            if a.ndim > 15:
                raise ValueError('summary inputs must have rank at most fifteen')
            originals.append(a)
        arrays = np.broadcast_arrays(*originals)
        shape = arrays[0].shape
        n = arrays[0].size
        if n > limits.max:
            raise ValueError('summary element count must fit a C int')
        positive = (arrays[2] > 0) & (arrays[5] > 0)
        if np.any(arrays[2][positive].astype(np.int64)+arrays[5][positive].astype(np.int64) > limits.max):
            raise ValueError('combined observation counts must fit a C int')
        buffers = _buffers(out, shape, dict.fromkeys(('statistic', 'pvalue', 'df'), np.float64), originals)
        names = ('mean1', 'std1', 'nobs1', 'mean2', 'std2', 'nobs2')
        packed = {name: np.array(a.reshape(n, order='F'), dtype=np.intc if i in (2, 5) else np.float64,
                                 order='F', copy=True) for i, (name, a) in enumerate(zip(names, arrays))}
        raw_out = {k: v.reshape(n, order='F') for k, v in buffers.items()} if buffers else None
        result = self._slices.ttest_ind_from_stats(**packed, equal_var=_flag(equal_var, 'equal_var'),
                    alternative_code=_alternative(alternative), out=raw_out)
        outputs = buffers if buffers else {k: v.reshape(shape, order='F') for k, v in result.outputs.items()}
        return ArrayResult(result.status, outputs)
