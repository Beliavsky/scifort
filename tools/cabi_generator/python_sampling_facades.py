# SPDX-License-Identifier: MIT
"""Shape and broadcasting conventions for reviewed native sampling adapters."""
import math
import operator

import numpy as np

from ._runtime import StateBuffer


class _SamplingND:
    _sampling_nd_specs = {}

    def _sample_nd(self, name, state, size, parameters, out):
        bridge = self._nd_bridge
        if not isinstance(state, StateBuffer) or state._library is not bridge._library:
            raise TypeError('state must belong to this library instance')
        rule = self._sampling_nd_specs[name]
        originals = {}
        shapes = []
        for arg, value in parameters.items():
            array = np.asarray(value)
            if array.dtype.kind not in 'iuf':
                raise TypeError(f'{arg} must contain real numeric parameters')
            if arg == rule['probabilities']:
                if array.ndim < 1:
                    raise ValueError('probabilities require a final trial dimension')
                shape = array.shape[:-1]
            else:
                shape = array.shape
            if len(shape) > 15:
                raise ValueError('parameter batch rank must be at most 15')
            originals[arg] = array
            shapes.append(shape)
        broadcast = np.broadcast_shapes(*shapes)
        if size is None:
            shape = broadcast
        else:
            dimensions = size if isinstance(size, tuple) else (size,)
            if len(dimensions) > 15:
                raise ValueError('output rank must be at most 15')
            if any(isinstance(n, (bool, np.bool_)) for n in dimensions):
                raise TypeError('size dimensions must be integers')
            shape = tuple(operator.index(n) for n in dimensions)
            if any(n < 0 for n in shape):
                raise ValueError('size dimensions must be nonnegative')
            if np.broadcast_shapes(shape, broadcast) != shape:
                raise ValueError('parameters do not broadcast to the requested size')
        maximum = np.iinfo(np.intc).max
        count = math.prod(shape)
        if count > maximum or any(n > maximum for n in shape):
            raise ValueError('output extents and element count must fit C int')
        probability = rule['probabilities']
        trials = originals[probability].shape[-1] if probability else 0
        if trials > maximum or trials*count > maximum:
            raise ValueError('probability matrix extents and count must fit C int')
        # Validate original storage before conversion can hide an alias.
        if out is not None:
            if not isinstance(out, np.ndarray) or out.dtype != np.dtype(np.float64):
                raise TypeError('out must be a native float64 NumPy array')
            if (out.shape != shape or not out.flags.aligned or not out.flags.writeable
                    or not (out.flags.c_contiguous or out.flags.f_contiguous)):
                raise ValueError('out must have the requested shape and writable aligned contiguous storage')
            if np.may_share_memory(out, state._state) or any(
                    np.may_share_memory(out, a) for a in originals.values()):
                raise ValueError('out must be disjoint from state and original parameter storage')
        packed = {}
        for arg, array in originals.items():
            if arg == probability:
                expanded = np.broadcast_to(array, shape+(trials,))
                packed[arg] = np.array(np.moveaxis(expanded, -1, 0).reshape((trials, count), order='F'),
                                       dtype=np.float64, order='F', copy=True)
            else:
                packed[arg] = np.array(np.broadcast_to(array, shape).ravel(order='F'),
                                       dtype=np.float64, copy=True)
        result = getattr(bridge, rule['method'])(state, **packed)
        if result.status:
            raise ValueError(f'Sampling adapter failed: status {result.status}')
        values = result.outputs['samples'].reshape(shape, order='F')
        if out is None:
            return values
        out[...] = values
        return out
