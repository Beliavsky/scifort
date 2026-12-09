# SPDX-License-Identifier: MIT
"""SciFort rank-one through rank-fifteen reductions with NumPy axes and weights."""
import operator

import numpy as np

from ._runtime import ArrayResult


def _axes(axis, rank):
    if axis is None:
        return tuple(range(rank))
    axes = axis if isinstance(axis, tuple) else (axis,)
    result = []
    for value in axes:
        if isinstance(value, (bool, np.bool_)):
            raise TypeError('axis entries must be integers')
        index = operator.index(value)
        if not -rank <= index < rank:
            raise ValueError('axis is outside the broadcast input rank')
        index %= rank
        if index in result:
            raise ValueError('duplicate axis')
        result.append(index)
    return tuple(result)


def _array(value):
    array = np.asarray(value)
    if array.dtype.kind not in 'buifc':
        raise TypeError('inputs must be numeric arrays')
    return array


def _buffers(out, shape, dtypes, inputs):
    if out is None:
        return {}
    if not isinstance(out, dict) or set(out) != set(dtypes):
        raise ValueError('out must contain exactly the requested result keys')
    checked = {}
    for key, dtype in dtypes.items():
        value = out[key]
        if not isinstance(value, np.ndarray) or value.dtype != np.dtype(dtype):
            raise TypeError('output buffers require native float64 or complex128 dtype')
        if value.shape != shape or not value.flags.writeable or not value.flags.f_contiguous:
            raise ValueError('output buffers must have the result shape and writable Fortran layout')
        if any(np.shares_memory(value, original) for original in (*inputs, *checked.values())):
            raise ValueError('output buffers must not overlap inputs or each other')
        checked[key] = value
    return checked


class Reductions:
    """Rank-one through rank-fifteen reductions with status and named array results.

    Axes refer to the joint broadcast shape, following NumPy: None means all,
    an integer selects one axis, and a tuple selects unique axes (including ()).
    Scalar weights and singleton expansion are supported; the joint rank must
    be between one and fifteen. Numerical NaNs retain native behavior and have status zero.
    """

    def __init__(self, real, complex_values):
        self._real = real
        self._complex = complex_values

    def logsumexp(self, x, axis=None, b=None, keepdims=False, return_sign=False, *, out=None):
        """Reduce exp(x), optionally weighted; outputs value or logabs/sign_value.

        Without keepdims, a whole reduction returns a zero-dimensional array.
        out is a dictionary of exact-shape, native-endian binary64 arrays.
        Every output must be writable, Fortran contiguous and disjoint from
        original inputs and other outputs. Result buffers retain their identity.
        """
        for flag in (keepdims, return_sign):
            if not isinstance(flag, (bool, np.bool_)):
                raise TypeError('keepdims and return_sign must be booleans')
        return self._call('logsumexp', x, axis, b, keepdims, return_sign, out)

    def softmax(self, x, axis=None, *, out=None):
        """Normalize exp(x) jointly over selected axes; preserve input shape."""
        return self._call('softmax', x, axis, None, False, False, out)

    def log_softmax(self, x, axis=None, *, out=None):
        """Return native log-softmax over selected axes; preserve input shape."""
        return self._call('log_softmax', x, axis, None, False, False, out)

    def _call(self, method, x, axis, b, keepdims, signed, out):
        original = [_array(x)]
        if not 1 <= original[0].ndim <= 15:
            raise ValueError('x must have rank one through fifteen')
        if b is not None:
            original.append(_array(b))
        arrays = np.broadcast_arrays(*original)
        shape = arrays[0].shape
        if not 1 <= len(shape) <= 15:
            raise ValueError('the joint broadcast rank must be one through fifteen')
        axes = _axes(axis, len(shape))
        dtype = np.complex128 if any(np.iscomplexobj(a) for a in original) else np.float64
        group = self._complex if dtype == np.complex128 else self._real
        reduction = method == 'logsumexp'
        kept = tuple(1 if i in axes else extent for i, extent in enumerate(shape))
        result_shape = shape
        if reduction:
            result_shape = kept if keepdims else tuple(
                extent for i, extent in enumerate(shape) if i not in axes)
        dtypes = {'logabs': np.float64, 'sign_value': dtype} if signed else {'value': dtype}
        buffers = _buffers(out, result_shape, dtypes, original)
        native_shape = shape if len(shape) >= 2 else (1, shape[0])
        rank = len(native_shape)
        # Prepending a singleton dimension maps a vector axis to Fortran dim 2.
        dims = np.array([a + (1 if len(shape) >= 2 else 2) for a in axes], dtype=np.int32)
        data = np.asfortranarray(arrays[0], dtype=dtype).reshape(native_shape, order='F')
        native_result = native_shape
        if reduction:
            native_result = kept if len(shape) >= 2 else (1, kept[0])
        raw_out = {key: value.reshape(native_result, order='F') for key, value in buffers.items()}
        if reduction:
            weights = (np.asfortranarray(arrays[1], dtype=dtype).reshape(native_shape, order='F')
                       if b is not None else np.ones(native_shape, dtype=dtype, order='F'))
            name = ('logsumexp_signed_keepdims' if signed else 'logsumexp_keepdims') + f'_{rank}d'
            extents = (dict(out_rows=native_result[0], out_cols=native_result[1]) if rank == 2 else
                       {f'o{i}': extent for i, extent in enumerate(native_result, 1)})
            result = getattr(group, name)(data, weights, int(b is not None), dims,
                                         **extents, out=raw_out or None)
        else:
            result = getattr(group, method + f'_axes_{rank}d')(data, dims, out=raw_out or None)
        outputs = {key: buffers[key] if key in buffers else value.reshape(result_shape, order='F')
                   for key, value in result.outputs.items()}
        return ArrayResult(result.status, outputs)
