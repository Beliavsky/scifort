# SPDX-License-Identifier: MIT
"""Axis reductions for independently sized exact/left/right/interval samples."""
import math
import operator

import numpy as np

from ._runtime import ArrayResult


class _CensoredReductions:
    _censored_nd_specs = {}

    def _reduce_censored(self, name, uncensored, left, right, interval,
                         parameters, axis, keepdims, out):
        originals = {}
        for key, data in (('uncensored', uncensored), ('left', left), ('right', right),
                          ('interval', interval)):
            if data is None:
                continue
            array = np.asarray(data)
            if array.dtype.kind not in 'iuf':
                raise TypeError(f'{key} must contain real numeric values')
            if key == 'interval':
                if array.shape == (0,):
                    array = array.reshape(0, 2)
                if array.ndim < 2 or array.shape[-1] != 2:
                    raise ValueError('interval must have shape (..., 2) with paired endpoints last')
            originals[key] = array
        shapes = {key: value.shape[:-1] if key == 'interval' else value.shape
                  for key, value in originals.items()}
        reference = next(iter(shapes.values()), (0,))
        rank = len(reference)
        if not 1 <= rank <= 15 or any(len(shape) != rank for shape in shapes.values()):
            raise ValueError('all sample groups must have matching ranks in [1,15]')
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        if axis is None:
            index = None
            native_axis = 0
            result_shape = (1,)*rank if keepdims else ()
        else:
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer or None')
            index = operator.index(axis)
            if index < -rank or index >= rank:
                raise ValueError('axis is outside the sample rank')
            index %= rank
            native_axis = index+1
            retained = reference[:index]+reference[index+1:]
            if any(shape[:index]+shape[index+1:] != retained for shape in shapes.values()):
                raise ValueError('sample groups must share all retained extents')
            result_shape = tuple(1 if d == index else extent for d, extent in enumerate(reference)) if keepdims else retained
        maximum = np.iinfo(np.intc).max
        count = math.prod(result_shape)
        if (count > maximum or any(math.prod(shape) > maximum or any(n > maximum for n in shape)
                                   for shape in shapes.values())):
            raise ValueError('sample extents and input/output counts must fit C int')
        # The vector constructor counts intervals once, rather than counting both endpoints.
        slice_counts = [math.prod(shape) if index is None else shape[index] for shape in shapes.values()]
        if count and sum(slice_counts) > maximum:
            raise ValueError('combined per-slice sample count must fit C int')
        if out is not None:
            if not isinstance(out, np.ndarray) or out.dtype != np.dtype(np.float64):
                raise TypeError('out must be a native-endian float64 ndarray')
            if (out.shape != result_shape or not out.flags.f_contiguous
                    or not out.flags.aligned or not out.flags.writeable):
                raise ValueError('out must match the result shape and be aligned, writable and Fortran-contiguous')
            if any(np.may_share_memory(array, out) for array in originals.values()):
                raise ValueError('out must not overlap any original sample or interval buffer')
        missing_shape = (0,)*rank if index is None else tuple(
            0 if d == index else extent for d, extent in enumerate(reference))
        arrays = {}
        for key in ('uncensored', 'left', 'right', 'interval'):
            shape = shapes.get(key, missing_shape)
            value = originals.get(key)
            if value is None:
                value = np.empty(shape+(2,)) if key == 'interval' else np.empty(shape)
            arrays[key] = value
            shapes[key] = shape
        packed = {key: np.array(value, dtype=np.float64, copy=True, order='F').ravel(order='F')
                  for key, value in arrays.items() if key != 'interval'}
        packed['lower'] = np.array(arrays['interval'][..., 0], dtype=np.float64, copy=True, order='F').ravel(order='F')
        packed['upper'] = np.array(arrays['interval'][..., 1], dtype=np.float64, copy=True, order='F').ravel(order='F')
        for arg, key in zip(('dims_u', 'dims_l', 'dims_r', 'dims_i'),
                            ('uncensored', 'left', 'right', 'interval')):
            packed[arg] = np.array(shapes[key], dtype=np.intc)
        parameters = {key: value.copy() if isinstance(value, np.ndarray) and value.ndim == 0 else value
                      for key, value in parameters.items()}
        outputs = {'values': out.reshape(-1, order='F')} if out is not None else None
        result = getattr(self._censored_nd, self._censored_nd_specs[name])(
            **packed, **parameters, axis=native_axis, keepdims=int(keepdims), nout=count, out=outputs)
        if result.status:
            raise ValueError(f'Censored reduction failed: status {result.status}')
        shaped = dict(result.outputs)
        shaped['values'] = out if out is not None else shaped['values'].reshape(result_shape, order='F')
        return ArrayResult(result.status, shaped)
