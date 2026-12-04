# SPDX-License-Identifier: MIT
"""Broadcast batch axes while keeping reviewed parameter event axes last."""
import math

import numpy as np

from ._runtime import ArrayResult


class _EventFacade:
    _event_specs = {}

    def _event(self, name, parameters, out):
        rule = self._event_specs[name]
        originals, dimensions, shapes = {}, {}, []
        maximum = np.iinfo(np.intc).max
        for arg, event in rule['parameters'].items():
            value = np.asarray(parameters[arg])
            integer = arg in rule['integers']
            boolean = arg in rule.get('booleans', [])
            if boolean and value.dtype.kind != 'b':
                raise TypeError(f'{arg} must contain booleans')
            if not boolean and value.dtype.kind not in ('iu' if integer else 'iuf'):
                raise TypeError(f'{arg} must contain '+('integers' if integer else 'real numeric parameters'))
            if integer and value.size and (int(value.min()) < np.iinfo(np.intc).min or int(value.max()) > maximum):
                raise ValueError(f'{arg} must fit C int')
            if not len(event) <= value.ndim <= 15:
                raise ValueError(f'{arg} has invalid event or batch rank')
            leading = value.shape[:-len(event)] if event else value.shape
            shapes.append(leading)
            for dim, extent in zip(event, value.shape[len(leading):]):
                if dim in dimensions and dimensions[dim] != extent:
                    raise ValueError('shared event dimensions must agree')
                if not rule['minimums'][dim] <= extent <= maximum:
                    raise ValueError(f'{dim} has an invalid event extent')
                dimensions[dim] = extent
            originals[arg] = value
        batch = np.broadcast_shapes(*shapes)
        count = math.prod(batch)
        if count > maximum or any(n > maximum for n in batch):
            raise ValueError('batch extents and count must fit C int')
        output_shapes = {}
        for arg, event in {**rule['parameters'], **rule['outputs']}.items():
            event_shape = tuple(dimensions[d] for d in event)
            size = math.prod(event_shape)
            if size > maximum or size*count > maximum:
                raise ValueError('event and full array element counts must fit C int')
            if len(batch)+len(event) > 15:
                raise ValueError('combined batch and event rank must be at most 15')
            if arg in rule['outputs']:
                output_shapes[arg] = batch+event_shape
        provided = {} if out is None else out
        if not isinstance(provided, dict) or set(provided)-set(output_shapes):
            raise ValueError('out must map reviewed output names to arrays')
        buffers = []
        for arg, value in provided.items():
            if not isinstance(value, np.ndarray) or value.dtype != np.dtype(np.float64):
                raise TypeError('out values must be native float64 NumPy arrays')
            if (value.shape != output_shapes[arg] or not value.flags.writeable or not value.flags.aligned
                    or not (value.flags.c_contiguous or value.flags.f_contiguous)):
                raise ValueError('out values need exact shapes and writable aligned contiguous storage')
            if any(np.may_share_memory(value, other) for other in [*originals.values(), *buffers]):
                raise ValueError('outputs must be disjoint from original inputs and each other')
            buffers.append(value)
        packed = {}
        for arg, event in rule['parameters'].items():
            event_shape = tuple(dimensions[d] for d in event)
            expanded = np.broadcast_to(originals[arg], batch+event_shape)
            moved = np.moveaxis(expanded,
                tuple(range(len(batch), len(batch)+len(event))), tuple(range(len(event)))) if event else expanded
            packed[arg] = np.array(moved.reshape(event_shape+(count,), order='F'),
                dtype=np.intc if arg in rule['integers'] else np.float64, order='F', copy=True)
        result = getattr(self._bridge, rule['method'])(**packed)
        if result.status:
            raise ValueError(f'Event batch adapter failed: status {result.status}')
        outputs = {}
        for arg, event in rule['outputs'].items():
            event_shape = tuple(dimensions[d] for d in event)
            values = result.outputs[arg].reshape(event_shape+batch, order='F')
            if event:
                values = np.moveaxis(values, tuple(range(len(event))),
                    tuple(range(len(batch), len(batch)+len(event))))
            if arg in provided:
                provided[arg][...] = values
                values = provided[arg]
            outputs[arg] = values
        return ArrayResult(result.status, outputs)
