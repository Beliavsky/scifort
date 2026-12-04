# SPDX-License-Identifier: MIT
"""Pack reviewed parameter batches with explicit event axes and caller-owned outputs."""
import math

import numpy as np

from ._runtime import ArrayResult, StateBuffer


def apply_batch(bridge, name, parameters, out, *, state=None, dimension_order=()):
    spec = bridge._specs[name]
    state_arrays = []
    if spec.get('state_codecs'):
        if not isinstance(state, StateBuffer) or state._library is not bridge._library:
            raise TypeError('state must belong to this library instance')
        state_arrays = [state._state]
    elif state is not None:
        raise TypeError('this operation does not accept RNG state')
    originals, dimensions, batches = {}, {}, []
    maximum = np.iinfo(np.intc).max
    for arg, value in parameters.items():
        if value is None:
            if arg not in spec.get('optional_arrays', {}):
                raise TypeError(f'{arg} is required')
            continue
        original = np.asarray(value)
        integer = spec['metadata'][arg]['category'] == 'integer'
        if original.dtype.kind not in ('iu' if integer else 'iuf'):
            raise TypeError(f'{arg} must contain '+('integers' if integer else 'real numbers'))
        if integer and original.size and (int(original.min()) < np.iinfo(np.intc).min
                                          or int(original.max()) > maximum):
            raise ValueError(f'{arg} must fit C int')
        event = spec['shapes'][arg][:-1]
        if not len(event) <= original.ndim <= 15:
            raise ValueError(f'{arg} has invalid event or batch rank')
        leading = original.shape[:-len(event)] if event else original.shape
        batches.append(leading)
        for dim, extent in zip(event, original.shape[len(leading):]):
            if dimensions.get(dim, extent) != extent:
                raise ValueError('shared event dimensions must agree')
            if not spec['minimums'][dim] <= extent <= maximum:
                raise ValueError(f'{dim} has an invalid event extent')
            dimensions[dim] = extent
        originals[arg] = original
    if any(np.may_share_memory(value, state_array)
           for value in originals.values() for state_array in state_arrays):
        raise ValueError('parameter inputs must be disjoint from mutable RNG state')
    for small, large in dimension_order:
        if small in dimensions and dimensions[small] > dimensions[large]:
            raise ValueError(f'{small} must not exceed {large}')
    batch = np.broadcast_shapes(*batches)
    count = math.prod(batch)
    if count > maximum or any(n > maximum for n in batch):
        raise ValueError('batch extents and count must fit C int')
    output_shapes = {}
    for arg, shape in spec['shapes'].items():
        event = tuple(dimensions[d] for d in shape[:-1])
        if math.prod(event) > maximum or math.prod(event)*count > maximum:
            raise ValueError('event and full array counts must fit C int')
        if len(event)+len(batch) > 15:
            raise ValueError('combined batch and event rank must be at most 15')
        if arg in spec['outputs']:
            output_shapes[arg] = batch+event
    for arg, dim in spec.get('zero_based_indices', {}).items():
        if np.any(originals[arg] < 0) or np.any(originals[arg] >= dimensions[dim]):
            raise ValueError(f'{arg} must contain zero-based indices in [0,{dimensions[dim]})')
    provided = {} if out is None else out
    if not isinstance(provided, dict) or set(provided)-set(output_shapes):
        raise ValueError('out must map reviewed output names to arrays')
    buffers = []
    for arg, value in provided.items():
        dtype = bridge._array_dtype(spec['metadata'][arg])
        if not isinstance(value, np.ndarray) or value.dtype != dtype:
            raise TypeError(f'out[{arg!r}] must have native dtype {dtype}')
        if (value.shape != output_shapes[arg] or not value.flags.writeable or not value.flags.aligned
                or not (value.flags.c_contiguous or value.flags.f_contiguous)):
            raise ValueError('out needs exact shapes and writable aligned contiguous storage')
        if any(np.may_share_memory(value, other) for other in [*state_arrays, *originals.values(), *buffers]):
            raise ValueError('outputs must be disjoint from original inputs and each other')
        buffers.append(value)
    packed = {arg: None for arg, value in parameters.items() if value is None}
    for arg, original in originals.items():
        event = tuple(dimensions[d] for d in spec['shapes'][arg][:-1])
        expanded = np.broadcast_to(original, batch+event)
        if event:
            expanded = np.moveaxis(expanded, tuple(range(len(batch), len(batch)+len(event))),
                                   tuple(range(len(event))))
        packed[arg] = np.array(expanded.reshape(event+(count,), order='F'),
            dtype=bridge._array_dtype(spec['metadata'][arg]), order='F', copy=True)
    result = (getattr(bridge, name)(state, **packed) if spec.get('state_codecs')
              else getattr(bridge, name)(**packed))
    if result.status:
        raise ValueError(f'Batch rejected before evaluation: status {result.status}')
    outputs = {}
    for arg, shape in output_shapes.items():
        event = shape[len(batch):]
        value = result.outputs[arg].reshape(event+batch, order='F')
        if event:
            value = np.moveaxis(value, tuple(range(len(event))),
                                tuple(range(len(batch), len(batch)+len(event))))
        if arg in provided:
            provided[arg][...] = value
            value = provided[arg]
        outputs[arg] = value
    return ArrayResult(0, outputs)
