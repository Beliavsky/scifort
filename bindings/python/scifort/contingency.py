# SPDX-License-Identifier: MIT
"""SciFort-owned array policies for contingency tests, effect estimates and meta-analysis."""
import math

import numpy as np

from ._runtime import ArrayResult
from .descriptive import _flag, _scalar
from .hypothesis import _lambda
from .hypothesis_edf import _choice, _pack, _publish, _real, _result_buffers, _target
from .reductions import _axes, _buffers


_INT = np.iinfo(np.intc)
_FIELDS = {
    'binomtest': ('statistic', 'pvalue'),
    'binomtest_proportion_ci': ('low', 'high'),
    'relative_risk': ('relative_risk',),
    'relative_risk_confidence_interval': ('low', 'high'),
    'odds_ratio': ('statistic',),
    'odds_ratio_confidence_interval': ('low', 'high'),
    'barnard_exact': ('statistic', 'pvalue'),
    'boschloo_exact': ('statistic', 'pvalue'),
    'association': ('statistic',),
    'combine_pvalues': ('statistic', 'pvalue'),
}


def _counts(value, name):
    a = _real(value)
    if not np.all(np.isfinite(a)) or np.any(a < _INT.min) or np.any(a > _INT.max):
        raise ValueError(f'{name} must contain finite C-int counts')
    if a.dtype.kind == 'f' and np.any(a != np.floor(a)):
        raise ValueError(f'{name} must contain integer-valued counts')
    return a


def _alternative(value):
    return _choice(value, {'two-sided': 0, 'less': 1, 'greater': 2}, 'alternative')


def _level(value):
    level = _scalar(value, 'confidence_level')
    if not math.isfinite(level) or not 0 <= level <= 1:
        raise ValueError('confidence_level must be finite and in [0,1]')
    return level


def _sampling(value):
    import operator
    if isinstance(value, (bool, np.bool_)):
        raise TypeError('n must be an integer sampling control')
    value = operator.index(value)
    if not 1 <= value <= 2**24:
        raise ValueError('n must be in 1 through 2**24')
    return value


def _policy(value):
    return _choice(value, {'propagate': 0, 'omit': 1, 'raise': 2}, 'nan_policy')


def _fields(operation):
    return {**dict.fromkeys(_FIELDS[operation], np.float64), 'native_status': np.intc}


def _matrix(value, axes, counts=False):
    original = _counts(value, 'table') if counts else _real(value)
    if not 2 <= original.ndim <= 15:
        raise ValueError('matrix batches must have rank two through fifteen')
    axes = _axes(axes, original.ndim)
    if len(axes) != 2:
        raise ValueError('exactly two distinct matrix axes required')
    retained = tuple(i for i in range(original.ndim) if i not in axes)
    shape = tuple(original.shape[i] for i in retained)
    rows, cols = (original.shape[i] for i in axes)
    if max(rows, cols) > _INT.max//2 or max(math.prod(shape), original.size, rows*cols) >= _INT.max:
        raise ValueError('matrix dimensions and element counts exceed native integer limits')
    packed = np.array(np.transpose(original, axes+retained).reshape((rows, cols, math.prod(shape)), order='F'),
                      dtype=np.intc if counts else np.float64, order='F')
    return original, packed, rows, cols, shape, axes, retained


class Contingency:
    """Exact tests, effect estimates/CIs, margins, combined p-values and FDR.

    Type-bound native interval methods are exposed as separate calls, avoiding
    repeated exact tests and any compiler-dependent object ABI. All numerical
    calculations use native Fortran; Python owns packing and validation policy.
    """
    def __init__(self, slices):
        self._slices = slices

    def binomtest(self, k, n, p=.5, alternative='two-sided', *, out=None):
        return self._grid('binomtest', {'k': k, 'n': n, 'p': p}, out,
                          alternative_code=_alternative(alternative))

    def binomtest_proportion_ci(self, k, n, confidence_level=.95, method='exact',
                                alternative='two-sided', *, out=None):
        return self._grid('binomtest_proportion_ci', {'k': k, 'n': n}, out,
            alternative_code=_alternative(alternative), confidence_level=_level(confidence_level),
            method_code=_choice(method, {'exact': 0, 'wilson': 1, 'wilsoncc': 2}, 'method'),
            extra_inputs=(np.asarray(confidence_level),))

    def barnard_exact(self, table, alternative='two-sided', pooled=True, n=32, *,
                       axes=(0, 1), keepdims=False, out=None):
        return self._table('barnard_exact', table, axes, keepdims, out,
            alternative_code=_alternative(alternative), pooled=int(_flag(pooled, 'pooled')), sampling_points=_sampling(n))

    def boschloo_exact(self, table, alternative='two-sided', n=32, *,
                        axes=(0, 1), keepdims=False, out=None):
        return self._table('boschloo_exact', table, axes, keepdims, out,
                          alternative_code=_alternative(alternative), sampling_points=_sampling(n))

    def odds_ratio(self, table, *, kind='conditional', axes=(0, 1), keepdims=False, out=None):
        return self._table('odds_ratio', table, axes, keepdims, out,
                          kind_code=_choice(kind, {'conditional': 0, 'sample': 1}, 'kind'))

    def odds_ratio_confidence_interval(self, table, confidence_level=.95, alternative='two-sided', *,
                                       kind='conditional', axes=(0, 1), keepdims=False, out=None):
        return self._table('odds_ratio_confidence_interval', table, axes, keepdims, out,
            kind_code=_choice(kind, {'conditional': 0, 'sample': 1}, 'kind'),
            confidence_level=_level(confidence_level), alternative_code=_alternative(alternative),
            extra_inputs=(np.asarray(confidence_level),))

    def relative_risk(self, exposed_cases, exposed_total, control_cases, control_total, *, out=None):
        return self._grid('relative_risk', dict(exposed_cases=exposed_cases, exposed_total=exposed_total,
                                              control_cases=control_cases, control_total=control_total), out)

    def relative_risk_confidence_interval(self, exposed_cases, exposed_total, control_cases,
                                          control_total, confidence_level=.95, *, out=None):
        return self._grid('relative_risk_confidence_interval',
            dict(exposed_cases=exposed_cases, exposed_total=exposed_total,
                 control_cases=control_cases, control_total=control_total), out,
            confidence_level=_level(confidence_level), extra_inputs=(np.asarray(confidence_level),))

    def association(self, observed, method='cramer', correction=False, lambda_=None, *,
                     axes=(0, 1), keepdims=False, out=None):
        return self._table('association', observed, axes, keepdims, out,
            method_code=_choice(method, {'cramer': 0, 'tschuprow': 1, 'pearson': 2}, 'method'),
            correction=int(_flag(correction, 'correction')), lambda_=_lambda(lambda_),
            extra_inputs=(() if lambda_ is None or isinstance(lambda_, str) else (np.asarray(lambda_),)))

    def _grid(self, operation, parameters, out, **options):
        originals = [(_real(a) if name == 'p' else _counts(a, name)) for name, a in parameters.items()]
        arrays = np.broadcast_arrays(*originals)
        shape = arrays[0].shape
        if len(shape) > 15 or math.prod(shape) >= _INT.max:
            raise ValueError('parameter grid rank/capacity exceeds native limits')
        kwargs = dict(options)
        extra = kwargs.pop('extra_inputs', ())
        for name, array in zip(parameters, arrays):
            if name == 'n' and np.any(array == _INT.max):
                raise ValueError('binomial trial counts must not equal INT_MAX')
            kwargs[name] = np.array(array.ravel(order='F'), dtype=np.float64 if name == 'p' else np.intc)
        buffers = _result_buffers(out, shape, _fields(operation), {}, (*originals, *extra))
        result = getattr(self._slices, operation)(**kwargs)
        return _publish(result, shape, shape, {}, buffers)

    def _table(self, operation, table, axes, keepdims, out, **options):
        original, packed, rows, cols, shape, axes, retained = _matrix(table, axes, counts=True)
        if operation != 'association' and (rows, cols) != (2, 2):
            raise ValueError('this method requires a 2-by-2 table')
        valid = np.all(packed >= 0, axis=(0, 1))
        totals = np.sum(packed, axis=(0, 1), dtype=np.int64)
        if np.any(valid & (totals > _INT.max//2)):
            raise ValueError('table total exceeds native integer-arithmetic limits')
        if operation in ('barnard_exact', 'boschloo_exact'):
            columns = np.sum(packed[:, :, valid], axis=0, dtype=np.int64)
            if np.any((columns[0]+1)*(columns[1]+1) > _INT.max):
                raise ValueError('unconditional-test table grid exceeds native integer capacity')
        target = _target(shape, axes, original.ndim, keepdims)
        extra = options.pop('extra_inputs', ())
        buffers = _result_buffers(out, target, _fields(operation), {}, (original, *extra))
        result = getattr(self._slices, operation)(table=packed, **options)
        return _publish(result, shape, target, {}, buffers)

    def margins(self, a, *, axes=(0, 1), integer=None, out=None):
        """Return native row_sums/column_sums with original singleton matrix axes.

        Integer input selects checked default-integer sums; real input selects
        native real sums. Set integer=False explicitly to use binary64 sums.
        """
        original = _real(a)
        integer = original.dtype.kind in 'bui' if integer is None else _flag(integer, 'integer')
        original, packed, rows, cols, shape, axes, retained = _matrix(original, axes, counts=integer)
        sizes = dict(row_sums=list(original.shape), column_sums=list(original.shape))
        sizes['row_sums'][axes[1]] = 1
        sizes['column_sums'][axes[0]] = 1
        buffers = {}
        dtype = np.intc if integer else np.float64
        if out is not None:
            if not isinstance(out, dict) or set(out) != set(sizes):
                raise ValueError('out must contain row_sums and column_sums')
            for key, size in sizes.items():
                buffers.update(_buffers({key: out[key]}, tuple(size), {key: dtype}, (original, *buffers.values())))
        raw = self._slices.margins_integer if integer else self._slices.margins_real
        result = raw(**{'table' if integer else 'values': packed})
        if result.status == 1:
            raise ValueError('integer margins overflow the native integer range')
        values = {}
        for key, core in (('row_sums', (rows, 1)), ('column_sums', (1, cols))):
            value = result.outputs[key].reshape(core+shape, order='F')
            values[key] = np.transpose(value, np.argsort(axes+retained))
        if buffers:
            if result.status == 0:
                for key in buffers:
                    buffers[key][...] = values[key]
            values = buffers
        return ArrayResult(result.status, values)

    def combine_pvalues(self, pvalues, method='fisher', weights=None, *, axis=0,
                         nan_policy='propagate', keepdims=False, out=None):
        code = _choice(method, {'fisher': 0, 'pearson': 1, 'mudholkar_george': 2,
                                'tippett': 3, 'stouffer': 4}, 'method')
        active = weights is not None and code == 4
        extra = [] if weights is None else [np.asarray(weights)]
        samples = (pvalues,)
        if active:
            weights = _real(weights)
            rank = np.ndim(pvalues)
            axes = _axes(axis, rank)
            if weights.ndim == 1 and len(axes) == 1:
                size = [1]*rank
                size[axes[0]] = weights.size
                weights = weights.reshape(size)
            elif weights.ndim == 0:
                weights = np.broadcast_to(weights, np.shape(pvalues))
            samples = (pvalues, weights)
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples, axis)
        if max(rows) > _INT.max//2 or len(set(rows)) != 1:
            raise ValueError('p-values and active weights require equal lengths within native limits')
        target = _target(shape, axes, rank, keepdims)
        buffers = _result_buffers(out, target, _fields('combine_pvalues'), {}, (*originals, *extra))
        result = self._slices.combine_pvalues(packed[0], packed[1] if active else np.zeros_like(packed[0]),
            int(active), code, _policy(nan_policy))
        return _publish(result, shape, target, {}, buffers)

    def false_discovery_control(self, ps, *, axis=0, method='bh', nan_policy='propagate', out=None):
        """Adjust p-values, retaining positions; axis=None returns a C-order flat vector."""
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack((ps,), axis)
        if rows[0] > _INT.max//2:
            raise ValueError('observation capacity exceeds native index limits')
        adjusted_shape = (originals[0].size,) if axis is None else originals[0].shape
        targets = dict(adjusted=adjusted_shape, native_status=shape)
        buffers = {}
        if out is not None:
            if not isinstance(out, dict) or set(out) != set(targets):
                raise ValueError('out must contain adjusted and native_status')
            for key, target in targets.items():
                buffers.update(_buffers({key: out[key]}, target,
                    {key: np.intc if key == 'native_status' else np.float64}, (*originals, *buffers.values())))
        result = self._slices.false_discovery_control(packed[0],
            _choice(method, {'bh': 0, 'by': 1}, 'method'), _policy(nan_policy))
        if result.status == 2:
            raise ValueError('p-values contain NaN')
        core = tuple(originals[0].shape[i] for i in axes)
        adjusted = np.transpose(result.outputs['adjusted'].reshape(core+shape, order='F'), np.argsort(axes+retained))
        if axis is None:
            adjusted = adjusted.ravel(order='C')
        values = dict(adjusted=adjusted, native_status=result.outputs['native_status'].reshape(shape, order='F'))
        if buffers:
            if result.status == 0:
                for key in buffers:
                    buffers[key][...] = values[key]
            values = buffers
        return ArrayResult(result.status, values)
