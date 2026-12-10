# SPDX-License-Identifier: MIT
"""SciFort-owned multiple-comparison layouts and native summary intervals."""
from dataclasses import dataclass, field
import math
import operator

import numpy as np

from ._runtime import ArrayResult
from .contingency import _alternative, _counts, _policy
from .descriptive import _flag, _scalar
from .hypothesis_edf import _pack, _target
from .reductions import _buffers


_INT = np.iinfo(np.intc)


def _level(value):
    value = _scalar(value, 'confidence_level')
    if not math.isfinite(value) or not 0 < value < 1:
        raise ValueError('confidence_level must be finite and strictly between zero and one')
    return value


def _points(value, groups, interval=False):
    if value is None:
        return max(10000, 5000*groups) if interval else max(8000, 4000*groups)
    if isinstance(value, (bool, np.bool_)):
        raise TypeError('maxpts must be an integer')
    value = operator.index(value)
    if not 1 <= value <= _INT.max:
        raise ValueError('maxpts must be a positive C int')
    return value


def _prepare(out, shapes, inputs):
    if out is None:
        return {}
    if not isinstance(out, dict) or set(out) != set(shapes):
        raise ValueError('out must contain exactly the requested result fields')
    buffers = {}
    for name, (shape, dtype) in shapes.items():
        buffers.update(_buffers({name: out[name]}, shape, {name: dtype},
                                (*inputs, *buffers.values())))
    return buffers


def _publish(result, shapes, buffers):
    if result.status == 2:
        raise ValueError('observations contain NaN')
    values = {name: value.reshape(shapes[name][0], order='F')
              for name, value in result.outputs.items()}
    if buffers:
        if result.status == 0:
            for name in buffers:
                buffers[name][...] = values[name]
        values = buffers
    return ArrayResult(result.status, values)


@dataclass(frozen=True)
class MultipleComparisonResult:
    """Numerical arrays with an interval method using the saved native summaries.

    Leading axes identify comparisons; later axes identify the sample batch.
    Arrays are caller-owned and must retain their shapes/dtypes for interval use.
    """
    status: int
    outputs: dict
    _facade: object = field(repr=False, compare=False)
    _kind: str = field(repr=False)
    _alternative: str = field(default='two-sided', repr=False)

    def confidence_interval(self, confidence_level=.95, *, maxpts=None, out=None):
        """Compute simultaneous intervals without repeating the original tests."""
        if self._kind == 'tukey_hsd':
            if maxpts is not None:
                raise ValueError('maxpts applies only to Dunnett intervals')
            return self._facade.tukey_hsd_confidence_interval(self, confidence_level, out=out)
        return self._facade.dunnett_confidence_interval(self, confidence_level,
                                                       maxpts=maxpts, out=out)


class MultipleComparisons:
    """Heterogeneous means, all-pairs, treatment-control and Poisson means tests."""
    def __init__(self, slices):
        self._slices = slices

    def alexandergovern(self, *samples, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Alexander-Govern test for independent samples of possibly unequal length."""
        return self._groups('alexandergovern', samples, axis, nan_policy, keepdims, out)

    def tukey_hsd(self, *samples, equal_var=True, axis=0, nan_policy='propagate',
                  keepdims=False, out=None):
        """Tukey/Tukey-Kramer or Games-Howell; comparison axes precede batch axes."""
        result = self._groups('tukey_hsd', samples, axis, nan_policy, keepdims, out,
                              equal_var=_flag(equal_var, 'equal_var'))
        return MultipleComparisonResult(result.status, result.outputs, self, 'tukey_hsd')

    def dunnett(self, *samples, control, alternative='two-sided', maxpts=None, axis=0,
                nan_policy='propagate', keepdims=False, out=None):
        """Simultaneous treatment-control tests using native deterministic integration."""
        result = self._groups('dunnett', samples, axis, nan_policy, keepdims, out,
                              control=control, alternative_code=_alternative(alternative),
                              maxpts=_points(maxpts, len(samples)))
        return MultipleComparisonResult(result.status, result.outputs, self, 'dunnett', alternative)

    def _groups(self, method, samples, axis, nan_policy, keepdims, out, **options):
        ng = len(samples)
        if ng < (1 if method == 'dunnett' else 2):
            raise ValueError('insufficient independent groups')
        if method == 'dunnett' and ng > _INT.max//5000:
            raise ValueError('group count exceeds native integration arithmetic limits')
        all_samples = (*samples, options.pop('control')) if method == 'dunnett' else samples
        originals, packed, rows, ns, shape, axes, retained, rank, expanded = _pack(all_samples, axis)
        if method != 'alexandergovern' and (ng*ng*ns > _INT.max or ng*ng > _INT.max):
            raise ValueError('comparison matrices exceed native integer limits')
        target = _target(shape, axes, rank, keepdims)
        options['nan_policy'] = _policy(nan_policy)
        if method == 'dunnett':
            options['control'] = packed.pop()
            rows.pop()
        if sum(rows)*ns > _INT.max:
            raise ValueError('packed observations exceed native integer limits')
        options['values'] = np.asfortranarray(np.concatenate(packed, axis=0))
        options['lengths'] = np.asarray(rows, dtype=np.intc)
        scalar = dict(native_status=(target, np.intc))
        pair = (ng, ng)+target
        vector = (ng,)+target
        if method == 'alexandergovern':
            shapes = dict(statistic=(target, np.float64), pvalue=(target, np.float64), **scalar)
        elif method == 'tukey_hsd':
            shapes = {**dict.fromkeys(('statistic', 'pvalue', 'df', 'stand_err'), (pair, np.float64)),
                      **scalar}
        else:
            shapes = {**dict.fromkeys(('statistic', 'pvalue', 'mean_samples'), (vector, np.float64)),
                      'rho': (pair, np.float64), 'n_samples': (vector, np.intc),
                      **dict.fromkeys(('residual_df', 'n_control_used'), (target, np.intc)),
                      **dict.fromkeys(('pooled_std', 'mean_control'), (target, np.float64)), **scalar}
        buffers = _prepare(out, shapes, originals)
        result = getattr(self._slices, method)(**options)
        return _publish(result, shapes, buffers)

    def tukey_hsd_confidence_interval(self, result, confidence_level=.95, *, out=None):
        """Invert saved Tukey/Games-Howell summaries; finite level in (0,1)."""
        return self._interval(result, 'tukey_hsd', confidence_level, out)

    def dunnett_confidence_interval(self, result, confidence_level=.95, *, maxpts=None, out=None):
        """Invert saved Dunnett summaries with the test's original alternative."""
        return self._interval(result, 'dunnett', confidence_level, out, maxpts)

    def _interval(self, result, kind, confidence_level, out, maxpts=None):
        if not isinstance(result, MultipleComparisonResult) or result._kind != kind:
            raise TypeError('a matching multiple-comparison result is required')
        if result.status != 0:
            raise ValueError('cannot invert an unsuccessful transport result')
        fields = ('statistic', 'df', 'stand_err') if kind == 'tukey_hsd' else (
            'statistic', 'rho', 'mean_samples', 'n_samples', 'residual_df',
            'n_control_used', 'pooled_std', 'mean_control')
        data = {name: np.asarray(result.outputs[name]) for name in fields}
        statistic = data['statistic']
        leading = 2 if kind == 'tukey_hsd' else 1
        if statistic.ndim < leading or (leading == 2 and statistic.shape[0] != statistic.shape[1]):
            raise ValueError('invalid saved comparison dimensions')
        ng = statistic.shape[0]
        target = statistic.shape[leading:]
        ns = math.prod(target)
        if ng > _INT.max//5000 or ng*ng*max(1, ns) > _INT.max or ns >= _INT.max:
            raise ValueError('saved summary exceeds native integer limits')
        kwargs = {}
        for name, value in data.items():
            prefix = (ng, ng) if name in ('rho', 'df', 'stand_err') or leading == 2 else (
                (ng,) if name in ('statistic', 'mean_samples', 'n_samples') else ())
            dtype = np.intc if name in ('n_samples', 'residual_df', 'n_control_used') else np.float64
            if value.shape != prefix+target or value.dtype != np.dtype(dtype):
                raise ValueError('saved summary shape or dtype was changed')
            kwargs[name] = np.array(value.reshape(prefix+(ns,), order='F'), order='F', copy=True)
        kwargs['confidence_level'] = _level(confidence_level)
        if kind == 'dunnett':
            kwargs.update(alternative_code=_alternative(result._alternative),
                          maxpts=_points(maxpts, ng, interval=True))
        shapes = dict(low=(statistic.shape, np.float64), high=(statistic.shape, np.float64),
                      native_status=(target, np.intc))
        buffers = _prepare(out, shapes, tuple(data.values()))
        call = getattr(self._slices, kind+'_confidence_interval')(**kwargs)
        return _publish(call, shapes, buffers)

    def poisson_means_test(self, k1, n1, k2, n2, diff=0., alternative='two-sided', *, out=None):
        """Independent Poisson means E-test with broadcast count/exposure grids."""
        originals = (_counts(k1, 'k1'), np.asarray(n1), _counts(k2, 'k2'),
                     np.asarray(n2), np.asarray(diff))
        if any(a.dtype.kind not in 'buif' or a.ndim > 15 for a in originals):
            raise TypeError('parameters must be real numeric arrays of rank at most fifteen')
        shape = np.broadcast_shapes(*(a.shape for a in originals))
        ns = math.prod(shape)
        if ns >= _INT.max:
            raise ValueError('batch count exceeds native integer limits')
        kwargs = {name: np.array(np.broadcast_to(a, shape).reshape(ns, order='F'),
                                dtype=np.intc if name in ('k1', 'k2') else np.float64,
                                order='F', copy=True)
                  for name, a in zip(('k1', 'n1', 'k2', 'n2', 'diff'), originals)}
        valid = (kwargs['k1'] >= 0) & (kwargs['k2'] >= 0)
        if np.any(valid & (kwargs['k1'].astype(np.int64)+kwargs['k2'].astype(np.int64) >= _INT.max)):
            raise ValueError('combined counts exceed native integer limits')
        shapes = dict(statistic=(shape, np.float64), pvalue=(shape, np.float64),
                      native_status=(shape, np.intc))
        buffers = _prepare(out, shapes, originals)
        result = self._slices.poisson_means_test(**kwargs, alternative_code=_alternative(alternative))
        return _publish(result, shapes, buffers)
