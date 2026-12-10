# SPDX-License-Identifier: MIT
"""SciFort-owned binned-statistic layouts over generated C/callback transport."""
from dataclasses import dataclass, field
import math
import operator

import numpy as np


_MAX = int(np.iinfo(np.intc).max)
_CODES = dict(mean=1, std=2, median=3, count=4, sum=5, min=6, max=7)


def _real(value, name):
    array = np.asarray(value)
    if array.dtype.kind not in 'biuf':
        raise TypeError(f'{name} must contain real numeric values')
    return array


def _count(value):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError('bin counts must be integers')
    value = operator.index(value)
    if not 1 <= value <= _MAX-2:
        raise ValueError('bin counts must be positive and leave room for outlier cells')
    return value


def _geometry(bins, dimensions, family):
    if family == '1d':
        parts = [bins]
    elif np.isscalar(bins) or isinstance(bins, np.ndarray) and bins.ndim == 0:
        parts = [bins]*dimensions
    else:
        parts = list(bins)
        if len(parts) == 1 and np.ndim(parts[0]) == 0:
            parts *= dimensions
        if len(parts) != dimensions:
            raise ValueError('bins must contain one shared count or one specification per dimension')
    counts = np.full(dimensions, 10, dtype=np.intc)
    flags = np.zeros(dimensions, dtype=np.intc)
    edge_counts = np.zeros(dimensions, dtype=np.intc)
    vectors = []
    for index, part in enumerate(parts):
        if np.ndim(part) == 0:
            counts[index] = _count(part)
            edge_counts[index] = counts[index]+1
            vectors.append(None)
        else:
            edges = _real(part, 'bin edges')
            if edges.ndim != 1 or not 2 <= edges.size <= _MAX-1:
                raise ValueError('explicit bin edges must be a vector with at least two entries')
            # Numerical validation stays in the native edge builder.
            edge_counts[index] = edges.size
            flags[index] = 1
            vectors.append(edges)
    if family == 'dd' and np.any(flags) and not np.all(flags):
        raise ValueError('native multidimensional binning requires all explicit or all automatic axes')
    core = math.prod(int(c)-1 for c in edge_counts)
    grid = math.prod(int(c)+1 for c in edge_counts)
    if grid > _MAX or core > _MAX:
        raise ValueError('interior/outlier bin grids exceed the native C integer range')
    capacity = max((a.size for a in vectors if a is not None), default=0)
    padded = np.full((capacity, dimensions), np.nan, order='F')
    for i, vector in enumerate(vectors):
        if vector is not None:
            padded[:vector.size, i] = vector
    return counts, flags, edge_counts, padded, core, int(max(edge_counts)), vectors


def _outputs(out, shapes, inputs):
    if out is None:
        return {}
    if not isinstance(out, dict) or set(out) != set(shapes):
        raise ValueError('out must contain exactly all result fields')
    buffers = {}
    for name, (shape, dtype) in shapes.items():
        array = out[name]
        if not isinstance(array, np.ndarray) or array.dtype != np.dtype(dtype):
            raise TypeError(f'out[{name!r}] must have native {np.dtype(dtype).name} dtype')
        if (array.shape != shape or not array.flags.f_contiguous or not array.flags.aligned
                or not array.flags.writeable):
            raise ValueError(f'out[{name!r}] must match shape and be aligned, writable and Fortran-contiguous')
        if any(np.may_share_memory(array, other) for other in (*inputs, *buffers.values())):
            raise ValueError('output buffers must not overlap inputs or each other')
        buffers[name] = array
    return buffers


@dataclass(frozen=True)
class BinnedStatisticResult:
    """Caller-owned statistics and bin metadata; no native object lifetime.

    outputs['bin_edges'] is a padded matrix with edge_counts valid entries per
    column. The bin_edges property exposes the trimmed vector/tuple convention.
    outputs['binnumber'] is always flat; the binnumber property honors expansion.
    """
    status: int
    outputs: dict
    _expand: bool = field(default=False, repr=False)
    _family: str = field(default='1d', repr=False)

    @property
    def statistic(self):
        return self.outputs['statistic']

    @property
    def bin_edges(self):
        edges = tuple(self.outputs['bin_edges'][:n, i]
                      for i, n in enumerate(self.outputs['edge_counts']))
        return edges[0] if self._family == '1d' else edges

    @property
    def x_edge(self):
        return self.outputs['bin_edges'][:self.outputs['edge_counts'][0], 0]

    @property
    def y_edge(self):
        if self.outputs['edge_counts'].size < 2:
            raise AttributeError('y_edge requires at least two dimensions')
        return self.outputs['bin_edges'][:self.outputs['edge_counts'][1], 1]

    @property
    def binnumber(self):
        return self.outputs['binnumber_expanded' if self._expand else 'binnumber']


class BinnedStatistics:
    """Native 1D/2D/DD binning with built-ins, callables and value-series batches.

    Values use axis=-1 by default; other axes are retained as a batch before
    bin axes. Count ignores values and axis. Coordinates are shared across the
    value batch. Empty bins keep native NaN/zero/callback behavior.
    """
    def __init__(self, slices):
        self._slices = slices

    def binned_statistic(self, x, values=None, statistic='mean', bins=10, range=None, *,
                         axis=-1, out=None):
        """Bin one coordinate vector; a callable receives each bin's value vector."""
        x = _real(x, 'x')
        if x.ndim != 1:
            raise ValueError('x must be a coordinate vector')
        return self._call('1d', x[:, None], values, statistic, bins, range, axis, False, out, (x,))

    def binned_statistic_2d(self, x, y, values=None, statistic='mean', bins=10, range=None,
                            expand_binnumbers=False, *, axis=-1, out=None):
        """Bin paired coordinate vectors; mixed explicit/automatic axes are supported."""
        x, y = _real(x, 'x'), _real(y, 'y')
        if x.ndim != 1 or y.ndim != 1 or x.size != y.size:
            raise ValueError('x and y must be coordinate vectors of the same length')
        return self._call('2d', np.column_stack((x, y)), values, statistic, bins, range, axis,
                          expand_binnumbers, out, (x, y))

    def binned_statistic_dd(self, sample, values=None, statistic='mean', bins=10, range=None,
                            expand_binnumbers=False, *, axis=-1, out=None):
        """Bin sample rows of shape (observations, dimensions)."""
        sample = _real(sample, 'sample')
        if sample.ndim != 2 or sample.shape[1] < 1:
            raise ValueError('sample must have shape (observations, dimensions), with dimensions >= 1')
        return self._call('dd', sample, values, statistic, bins, range, axis,
                          expand_binnumbers, out, (sample,))

    def _call(self, family, sample, values, statistic, bins, ranges, axis, expand, out, originals):
        if not isinstance(expand, (bool, np.bool_)):
            raise TypeError('expand_binnumbers must be boolean')
        callback = statistic if callable(statistic) else None
        if callback is None:
            if not isinstance(statistic, str) or statistic.lower().strip() not in _CODES:
                raise ValueError('statistic must be mean/std/median/count/sum/min/max or a callable')
            code = _CODES[statistic.lower().strip()]
        else:
            code = 0
        n, d = sample.shape
        if n >= _MAX or d >= _MAX:
            raise ValueError('sample dimensions exceed native loop bounds')
        counts, flags, ec, edges, core, capacity, edge_vectors = _geometry(bins, d, family)
        inputs = list(originals)+[a for a in edge_vectors if a is not None]
        if isinstance(bins, np.ndarray):
            inputs.append(bins)
        if ranges is None or np.all(flags) and family != 'dd':
            limits, has_range = np.zeros((2, d), order='F'), 0
        else:
            original_range = _real(ranges, 'range')
            inputs.append(original_range)
            if family == '1d' and original_range.shape == (2,):
                limits = original_range[:, None]
            elif original_range.shape == (d, 2):
                limits = original_range.T
            else:
                raise ValueError('range must contain one (lower, upper) pair per dimension')
            has_range = 1
        if code == 4:
            packed, batch = np.empty((0, 1), order='F'), ()
        else:
            if values is None:
                raise ValueError('values are required except for count')
            original_values = _real(values, 'values')
            inputs.append(original_values)
            if not 1 <= original_values.ndim <= 15:
                raise ValueError('values must have rank one through fifteen')
            if isinstance(axis, (bool, np.bool_)):
                raise TypeError('axis must be an integer')
            axis = operator.index(axis)
            if not -original_values.ndim <= axis < original_values.ndim:
                raise ValueError('axis is outside the values rank')
            moved = np.moveaxis(original_values, axis, -1)
            if moved.shape[-1] != n:
                raise ValueError('the values observation axis must match the coordinate rows')
            batch = moved.shape[:-1]
            series = math.prod(batch)
            if series >= _MAX:
                raise ValueError('value batch exceeds native loop bounds')
            packed = np.array(moved.reshape((series, n), order='C').T, dtype=np.float64, copy=True, order='F')
        shape = batch+tuple(int(c)-1 for c in ec)
        specs = dict(statistic=(shape, np.float64), bin_edges=((capacity, d), np.float64),
                     edge_counts=((d,), np.intc), statistic_shape=((d,), np.intc),
                     binnumber=((n,), np.intc), binnumber_expanded=((d, n), np.intc),
                     native_status=(batch, np.intc))
        buffers = _outputs(out, specs, inputs)
        options = dict(sample=np.array(sample, dtype=np.float64, copy=True, order='F'), values=packed, bins=counts,
                       ranges=np.array(limits, dtype=np.float64, copy=True, order='F'), has_range=has_range,
                       input_edges=edges, input_counts=ec, edge_flags=flags,
                       requested_core=core, requested_edges=capacity)
        if callback is None:
            options['statistic_code'] = code
        else:
            options['stat_func'] = callback
        raw = getattr(self._slices, 'binned_'+family+('_callback' if callback is not None else ''))(**options)
        if raw.status:
            raise ValueError(f'native binned-statistic call failed with status {raw.status}')
        result = dict(raw.outputs)
        result['statistic'] = result['statistic'].T.reshape(shape, order='C')
        result['binnumber_expanded'] = result.pop('expanded')
        result['native_status'] = result['native_status'].reshape(batch, order='C')
        if buffers:
            for name, buffer in buffers.items():
                np.copyto(buffer, result[name])
            result = buffers
        return BinnedStatisticResult(0, result, bool(expand), family)
