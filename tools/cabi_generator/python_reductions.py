# SPDX-License-Identifier: MIT
"""Opt-in NumPy reduction conventions over reviewed descriptor-free C adapters."""
import math
import operator

import numpy as np

from ._runtime import ArrayGroup, ArrayResult


class ReductionGroup(ArrayGroup):
    """Apply reviewed flat-buffer roles; numerical reductions remain native."""
    _reduction_specs = {}

    def _invoke_reduction(self, name, data, inputs, axis, keepdims, out):
        rule = self._reduction_specs[name]
        original = np.asarray(data)
        if original.dtype.kind not in 'iuf':
            raise TypeError('data must contain real numeric observations')
        if not 1 <= original.ndim <= rule['max_rank']:
            raise ValueError(f"data rank must be between 1 and {rule['max_rank']}")
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        if axis is None:
            native_axis = 0
            result_shape = (1,) * original.ndim if keepdims else ()
        else:
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer or None')
            index = operator.index(axis)
            if index < -original.ndim or index >= original.ndim:
                raise ValueError('axis is outside the input rank')
            index %= original.ndim
            native_axis = index + 1
            result_shape = tuple(1 if d == index else extent
                                 for d, extent in enumerate(original.shape)) if keepdims else (
                                     original.shape[:index] + original.shape[index+1:])
        maximum = np.iinfo(np.intc).max
        count = math.prod(result_shape)
        if (original.size > maximum or count > maximum
                or any(extent > maximum for extent in original.shape)):
            raise ValueError('input extents and element counts must fit C int')
        if out is not None:
            if not isinstance(out, np.ndarray) or out.dtype != np.dtype(np.float64):
                raise TypeError('out must be a native-endian float64 ndarray')
            if (out.shape != result_shape or not out.flags.f_contiguous
                    or not out.flags.aligned or not out.flags.writeable):
                raise ValueError('out must match the result shape and be aligned, writable and Fortran-contiguous')
            # Check the original input before packing; a C-order copy must not hide aliases.
            if np.may_share_memory(original, out):
                raise ValueError('out must not overlap the original input')
        flat = np.asarray(original, dtype=np.float64, order='F').ravel(order='F')
        dims = np.array(original.shape, dtype=np.intc)
        outputs = {rule['output']: out.reshape(-1, order='F')} if out is not None else None
        actuals = dict(inputs)
        actuals.update({rule['input']: flat, rule['shape']: dims,
                        rule['axis']: native_axis, rule['keepdims']: int(keepdims),
                        rule['count']: count})
        result = self._invoke(rule['method'], actuals, outputs)
        shaped = dict(result.outputs)
        shaped[rule['output']] = out if out is not None else shaped[rule['output']].reshape(result_shape, order='F')
        return ArrayResult(result.status, shaped)
