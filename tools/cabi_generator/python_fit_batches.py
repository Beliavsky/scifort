# SPDX-License-Identifier: MIT
"""NumPy batch conventions for existing bounded vector fit adapters."""
from dataclasses import dataclass
import math
import operator

import numpy as np


@dataclass(frozen=True)
class BatchFitResult:
    """Shaped native outcomes; adapter and optimizer failures remain per-slice data."""
    params: np.ndarray
    nllf: np.ndarray
    iterations: np.ndarray
    evaluations: np.ndarray
    status: np.ndarray
    success: np.ndarray
    adapter_status: np.ndarray


class _FitBatches:
    _fit_batch_specs = {}

    def _fit_batch(self, name, data, lower, upper, guess, max_iter, tolerance,
                   axis, left=None, right=None, interval=None):
        rule = self._fit_batch_specs[name]
        if rule.get('integer_method'):
            limits = np.iinfo(np.intc)

            def check_integer(value):
                if isinstance(value, (list, tuple)):
                    for item in value:
                        check_integer(item)
                elif isinstance(value, np.ndarray) and value.dtype.kind in 'iu':
                    if value.size and (int(value.min()) < limits.min or int(value.max()) > limits.max):
                        raise ValueError('integer observations must fit C int')
                elif isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
                    if not limits.min <= int(value) <= limits.max:
                        raise ValueError('integer observations must fit C int')

            check_integer(data)
        originals = {}
        supplied = [('uncensored', data), ('left', left), ('right', right), ('interval', interval)] if rule['censored'] else [('data', data)]
        for key, value in supplied:
            if value is None:
                if not rule['censored']:
                    raise TypeError('data must be an observation array')
                continue
            array = np.asarray(value)
            if array.dtype.kind not in 'iuf':
                raise TypeError(f'{key} must contain real numeric observations')
            if key == 'interval':
                if array.shape == (0,):
                    array = array.reshape(0, 2)
                if array.ndim < 2 or array.shape[-1] != 2:
                    raise ValueError('interval must have shape (...,2), with paired endpoints last')
            originals[key] = array
        shapes = {key: a.shape[:-1] if key=='interval' else a.shape for key, a in originals.items()}
        reference = next(iter(shapes.values()), (0,))
        rank = len(reference)
        if not 1 <= rank <= 15 or any(len(s) != rank for s in shapes.values()):
            raise ValueError('all sample groups must have the same rank in [1,15]')
        if axis is None:
            index = None
            batch_shape = ()
        else:
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer or None')
            index = operator.index(axis)
            if index < -rank or index >= rank:
                raise ValueError('axis is outside the sample rank')
            index %= rank
            batch_shape = reference[:index]+reference[index+1:]
            if any(s[:index]+s[index+1:] != batch_shape for s in shapes.values()):
                raise ValueError('sample groups must share retained batch extents')
        maximum = np.iinfo(np.intc).max
        nbatch = math.prod(batch_shape)
        if nbatch > maximum or any(math.prod(s) > maximum or any(n > maximum for n in s) for s in shapes.values()):
            raise ValueError('sample extents and matrix counts must fit C int')
        if nbatch and sum(math.prod(s) if index is None else s[index] for s in shapes.values()) > maximum:
            raise ValueError('per-slice combined sample count must fit C int')
        lo, hi = np.asarray(lower), np.asarray(upper)
        if lo.dtype.kind not in 'iuf' or hi.dtype.kind not in 'iuf':
            raise TypeError('bounds must be real numeric vectors')
        if lo.ndim != 1 or hi.shape != lo.shape or lo.size < 1:
            raise ValueError('lower and upper must be equally sized nonempty vectors')
        q = lo.size
        if rule['parameter_count'] is not None and q != rule['parameter_count']:
            raise ValueError(f"this family requires {rule['parameter_count']} parameters")
        if q > maximum or q*nbatch > maximum:
            raise ValueError('parameter count and parameter matrix size must fit C int')
        if guess is None:
            start = np.zeros((q, nbatch), dtype=np.float64, order='F')
        else:
            value = np.asarray(guess)
            if value.dtype.kind not in 'iuf':
                raise TypeError('guess must contain real numeric values')
            if value.shape == (q,):
                start = np.array(np.broadcast_to(value[:, None], (q, nbatch)), dtype=np.float64, order='F', copy=True)
            elif value.shape == batch_shape+(q,):
                start = np.array(np.moveaxis(value, -1, 0).reshape((q, nbatch), order='F'), dtype=np.float64, order='F', copy=True)
            else:
                raise ValueError('guess must be a shared parameter vector or have batch_shape+(nparams,)')
        integer = False
        if rule.get('integer_method') and originals['data'].dtype.kind in 'iu':
            integer = True
            value = originals['data']
            if value.size and (int(value.min()) < limits.min or int(value.max()) > limits.max):
                raise ValueError('integer observations must fit C int')
        matrices = {}
        for key, _ in supplied:
            value = originals.get(key)
            if value is None:
                packed = np.empty((0, nbatch), dtype=np.float64, order='F')
                if key=='interval':
                    matrices['interval_lower'] = packed
                    matrices['interval_upper'] = packed.copy(order='F')
                else:
                    matrices[key] = packed
                continue
            count = math.prod(shapes[key]) if index is None else shapes[key][index]
            def pack(a):
                moved = a if index is None else np.moveaxis(a, index, 0)
                return np.array(moved.reshape((count, nbatch), order='F'),
                                dtype=np.intc if integer else np.float64, order='F', copy=True)
            if key=='interval':
                matrices['interval_lower'] = pack(value[..., 0])
                matrices['interval_upper'] = pack(value[..., 1])
            else:
                matrices[key] = pack(value)
        # Every C input is caller-owned and disjoint, even when Python inputs alias.
        result = getattr(self._batch_bridge, rule['integer_method'] if integer else rule['method'])(
            **matrices, lower=np.array(lo, dtype=np.float64, copy=True),
            upper=np.array(hi, dtype=np.float64, copy=True), guess=start,
            has_guess=int(guess is not None), max_iter=max_iter, tolerance=tolerance)
        if result.status:
            raise ValueError(f'Batch fit shape/options adapter failed: status {result.status}')
        outputs = result.outputs
        params = np.moveaxis(outputs['params'].reshape((q,)+batch_shape, order='F'), 0, -1)
        shaped = lambda key: outputs[key].reshape(batch_shape, order='F')
        return BatchFitResult(params, shaped('nllf'), shaped('iterations'), shaped('evaluations'),
                              shaped('fit_status'), shaped('success').astype(bool) & (shaped('adapter_status')==0),
                              shaped('adapter_status'))
