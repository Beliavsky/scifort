# SPDX-License-Identifier: MIT
"""Project-owned array policies for native association and line-fitting routines."""
import math
import operator

import numpy as np

from ._runtime import StateBuffer
from .descriptive import _flag, _scalar
from .hypothesis_edf import _choice, _pack, _publish, _real, _result_buffers, _target
from .reductions import _axes


_INT_MAX = np.iinfo(np.intc).max
_FIELDS = {
    'linregress': ('slope', 'intercept', 'rvalue', 'pvalue', 'stderr', 'intercept_stderr'),
    'theilslopes': ('slope', 'intercept', 'low_slope', 'high_slope'),
    'siegelslopes': ('slope', 'intercept'),
    'somersd': ('statistic', 'pvalue', 'correlation'),
    'somersd_table': ('statistic', 'pvalue', 'correlation'),
}


def _alternative(value):
    return _choice(value, {'two-sided': 0, 'less': 1, 'greater': 2}, 'alternative')


def _policy(value, weighted=False):
    choices = {'propagate': 0, 'omit': 1, 'raise': 2}
    if weighted:
        choices['native'] = 3
    return _choice(value, choices, 'nan_policy')


def _draws(value):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError('n_resamples must be an integer')
    value = operator.index(value)
    if not 1 <= value < _INT_MAX:
        raise ValueError('n_resamples must be in 1 through INT_MAX-1')
    return value


class Association:
    """Ordinal association, ordinary/robust line fits and ordered trend tests.

    Results are ArrayResult instances with named arrays and call-level status.
    native_status records availability of the primary estimate, not finiteness
    of every field. See docs/association_c_api.md for numerical limits.
    """
    def __init__(self, slices):
        self._slices = slices

    def _state(self, state):
        if not isinstance(state, StateBuffer) or state._library is not self._slices._library:
            raise TypeError('state must be bound to this library')

    def kendalltau(self, x, y, *, method='auto', variant='b', alternative='two-sided',
                   axis=0, nan_policy='propagate', keepdims=False, out=None):
        return self._pair('kendalltau', x, y, axis, nan_policy, keepdims, out,
            method_code=_choice(method, {'auto': 0, 'exact': 1, 'asymptotic': 2}, 'method'),
            variant_code=_choice(variant, {'b': 0, 'c': 1}, 'variant'), alternative_code=_alternative(alternative))

    def weightedtau(self, x, y, rank=True, *, weigher='hyperbolic', additive=True,
                    axis=0, nan_policy='native', keepdims=False, out=None):
        """Weighted tau with built-in weighers; explicit scores are densely ranked natively."""
        if rank is None:
            code = 1
        elif isinstance(rank, (bool, np.bool_)):
            code = 0 if rank else 2
        elif isinstance(rank, str):
            code = _choice(rank, {'average': 0, 'lexicographic': 1, 'index': 2}, 'rank')
        else:
            code = 3
        return self._pair('weightedtau', x, y, axis, nan_policy, keepdims, out,
            importance=rank if code == 3 else None, rank_code=code,
            weigher_code=_choice(weigher, {'hyperbolic': 0, 'uniform': 1, 'inverse_square': 2}, 'weigher'),
            additive=int(_flag(additive, 'additive')))

    def pointbiserialr(self, x, y, *, axis=0, nan_policy='propagate', keepdims=False, out=None):
        return self._pair('pointbiserialr', x, y, axis, nan_policy, keepdims, out)

    def linregress(self, x, y, *, alternative='two-sided', axis=0,
                   nan_policy='propagate', keepdims=False, out=None):
        return self._pair('linregress', x, y, axis, nan_policy, keepdims, out,
                          alternative_code=_alternative(alternative))

    def theilslopes(self, y, x=None, alpha=.95, method='separate', *, axis=0,
                    nan_policy='propagate', keepdims=False, out=None):
        value = _scalar(alpha, 'alpha')
        if not math.isfinite(value) or not 0 < value < 1:
            raise ValueError('alpha must be strictly between zero and one')
        return self._pair('theilslopes', x, y, axis, nan_policy, keepdims, out,
            alpha=value, method_code=_choice(method, {'separate': 0, 'joint': 1}, 'method'),
            extra_inputs=(np.asarray(alpha),))

    def siegelslopes(self, y, x=None, method='hierarchical', *, axis=0,
                     nan_policy='propagate', keepdims=False, out=None):
        return self._pair('siegelslopes', x, y, axis, nan_policy, keepdims, out,
            method_code=_choice(method, {'hierarchical': 0, 'separate': 1}, 'method'))

    def brunnermunzel(self, x, y, *, alternative='two-sided', distribution='t',
                      axis=0, nan_policy='propagate', keepdims=False, out=None):
        return self._pair('brunnermunzel', x, y, axis, nan_policy, keepdims, out,
            alternative_code=_alternative(alternative),
            distribution_code=_choice(distribution, {'t': 0, 'normal': 1}, 'distribution'))

    def somersd(self, x, y=None, *, alternative='two-sided', axis=0, table_axes=(0, 1),
                nan_policy='propagate', keepdims=False, out=None):
        """Return Somers D summaries from paired samples or supplied contingency tables.

        The native result's dynamically sized table is not returned by this summary interface.
        """
        options = dict(alternative_code=_alternative(alternative))
        if y is None:
            return self._matrix('somersd_table', x, table_axes, nan_policy, keepdims, out, **options)
        return self._pair('somersd', x, y, axis, nan_policy, keepdims, out, **options)

    def spearmanrho(self, x, y, *, method='asymptotic', alternative='two-sided', state=None,
                     n_resamples=9999, axis=0, nan_policy='propagate', keepdims=False, out=None):
        code = _choice(method, {'asymptotic': 0, 'permutation': 1, 'monte_carlo': 2}, 'method')
        options = dict(alternative_code=_alternative(alternative))
        if state is not None:
            self._state(state)
        if code:
            self._state(state)
            options.update(state=state, method_code=code, n_resamples=_draws(n_resamples))
        return self._pair('spearmanrho_random' if code else 'spearmanrho', x, y,
                          axis, nan_policy, keepdims, out, **options)

    def chatterjeexi(self, x, y, *, y_continuous=False, method='asymptotic', state=None,
                     n_resamples=9999, axis=0, nan_policy='propagate', keepdims=False, out=None):
        code = _choice(method, {'asymptotic': 0, 'permutation': 1}, 'method')
        options = dict(y_continuous=int(_flag(y_continuous, 'y_continuous')))
        if state is not None:
            self._state(state)
        if code:
            self._state(state)
            options.update(state=state, n_resamples=_draws(n_resamples))
        return self._pair('chatterjeexi_random' if code else 'chatterjeexi', x, y,
                          axis, nan_policy, keepdims, out, **options)

    def page_trend_test(self, data, ranked=False, predicted_ranks=None, method='auto', *,
                        axes=(0, 1), nan_policy='propagate', keepdims=False, out=None):
        """Treat axes as (subjects,treatments); omission removes complete subject rows."""
        return self._matrix('page_trend_test', data, axes, nan_policy, keepdims, out,
            predicted_ranks=predicted_ranks, ranked=int(_flag(ranked, 'ranked')),
            method_code=_choice(method, {'auto': 0, 'exact': 1, 'asymptotic': 2}, 'method'))

    def _pair(self, operation, x, y, axis, nan_policy, keepdims, out, **options):
        originals_extra = list(options.pop('extra_inputs', ()))
        importance = options.pop('importance', None)
        default_x = x is None and operation in ('theilslopes', 'siegelslopes')
        samples = (y,) if default_x else (x, y)
        if importance is not None:
            importance = _real(importance)
            originals_extra.append(importance)
            if importance.dtype.kind in 'iu' and np.any(np.abs(importance.astype(object)) > 2**53):
                raise ValueError('integer importance scores must lie in [-2**53,2**53]')
            rank = max(np.ndim(x), np.ndim(y))
            axes = _axes(axis, rank)
            if importance.ndim == 1 and len(axes) == 1:
                shape = [1]*rank
                shape[axes[0]] = importance.size
                importance = importance.reshape(shape)
            elif importance.ndim == 0:
                importance = np.broadcast_to(importance, np.shape(x))
            samples = (*samples, importance)
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples, axis)
        if default_x:
            packed.insert(0, np.array(np.broadcast_to(np.arange(rows[0])[:, None], packed[0].shape),
                                      dtype=np.float64, order='F'))
            rows.insert(0, rows[0])
        if operation != 'brunnermunzel' and len(set(rows)) != 1:
            raise ValueError('paired samples and importance scores require equal reduced lengths')
        limit = {'kendalltau': 46341, 'theilslopes': 1023, 'somersd': 46340}.get(operation, _INT_MAX//2)
        if max(rows) > limit or (operation == 'brunnermunzel' and rows[0]*rows[1] > _INT_MAX):
            raise ValueError('sample capacity exceeds the native integer-arithmetic limit')
        if operation == 'weightedtau':
            options['importance'] = packed[2] if importance is not None else np.zeros_like(packed[0], order='F')
        fields = {k: np.float64 for k in _FIELDS.get(operation, ('statistic', 'pvalue'))}
        fields['native_status'] = np.intc
        target = _target(shape, axes, rank, keepdims)
        inputs = (*originals, *originals_extra)
        if 'state' in options:
            inputs = (*inputs, options['state']._state)
        buffers = _result_buffers(out, target, fields, {}, inputs)
        result = getattr(self._slices, operation)(x=packed[0], y=packed[1],
            nan_policy=_policy(nan_policy, operation == 'weightedtau'), **options)
        return _publish(result, shape, target, {}, buffers)

    def _matrix(self, operation, value, axes, nan_policy, keepdims, out, **options):
        data = _real(value)
        if not 2 <= data.ndim <= 15:
            raise ValueError('matrix batches must have rank two through fifteen')
        axes = _axes(axes, data.ndim)
        if len(axes) != 2:
            raise ValueError('exactly two distinct matrix axes required')
        retained = tuple(i for i in range(data.ndim) if i not in axes)
        shape = tuple(data.shape[i] for i in retained)
        rows, cols = (data.shape[i] for i in axes)
        if max(rows, cols, math.prod(shape), data.size) > _INT_MAX or rows*cols > _INT_MAX:
            raise ValueError('matrix capacities must fit a C int')
        inputs = [data]
        if operation == 'page_trend_test':
            if cols > 46340 or (rows >= 2 and cols >= 3 and rows*cols**2*(cols+1)*(cols**2-1) > _INT_MAX):
                raise ValueError('matrix capacity exceeds native Page integer-arithmetic limits')
            predicted = options['predicted_ranks']
            if predicted is None:
                predicted = np.arange(1, cols+1, dtype=np.intc)
            else:
                predicted = np.asarray(predicted)
                inputs.append(predicted)
                if predicted.dtype.kind not in 'iu' or predicted.shape != (cols,):
                    raise TypeError('predicted_ranks must be an integer vector with one entry per treatment')
                if not np.array_equal(np.sort(predicted), np.arange(1, cols+1)):
                    raise ValueError('predicted_ranks must permute 1 through the treatment count')
                predicted = np.asarray(predicted, dtype=np.intc)
            options['predicted_ranks'] = predicted
            fields = dict(statistic=np.float64, pvalue=np.float64, used_method=np.intc, native_status=np.intc)
            input_name = 'data'
        else:
            if np.any(np.isfinite(data) & (data > _INT_MAX)):
                raise ValueError('table entries must not exceed INT_MAX')
            fields = {k: np.float64 for k in _FIELDS['somersd_table']}
            fields['native_status'] = np.intc
            input_name = 'table'
        packed = np.array(np.transpose(data, axes+retained).reshape((rows, cols, math.prod(shape)), order='F'),
                          dtype=np.float64, order='F')
        target = _target(shape, axes, data.ndim, keepdims)
        buffers = _result_buffers(out, target, fields, {}, inputs)
        result = getattr(self._slices, operation)(**{input_name: packed},
            nan_policy=_policy(nan_policy), **options)
        return _publish(result, shape, target, {}, buffers)
