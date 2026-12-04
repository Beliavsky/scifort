# SPDX-License-Identifier: MIT
"""Batched native multivariate probabilities with an explicit integration stream."""
import math

import numpy as np

from ._runtime import ArrayResult, StateBuffer


class Probabilities:
    """SciFort extension: trailing event axes and broadcast leading batch axes.

    Results contain value and point_status; box calls also contain estimated_error
    and n_samples. A zero call status means every slice was processed, not that
    every numerical result succeeded. Streams advance in Fortran batch order.
    """

    def __init__(self, api):
        self._bridge = api.multivariate_probability_batch

    def _evaluate(self, name, state, parameters, options, out):
        spec = self._bridge._specs[name]
        if not isinstance(state, StateBuffer) or state._library is not self._bridge._library:
            raise TypeError('state must belong to this library instance')
        originals, dimensions, batches = {}, {}, []
        maximum = np.iinfo(np.intc).max
        for arg, value in parameters.items():
            original = np.asarray(value)
            if original.dtype.kind not in 'iuf':
                raise TypeError(f'{arg} must contain real numbers')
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
        batch = np.broadcast_shapes(*batches)
        count = math.prod(batch)
        if count > maximum or any(n > maximum for n in batch):
            raise ValueError('batch extents and count must fit C int')
        # Square event capacity is checked even when the batch is empty.
        if dimensions['n']**2 > maximum or dimensions['n']**2*count > maximum:
            raise ValueError('event and full array counts must fit C int')
        if len(batch)+2 > 15:
            raise ValueError('combined batch and matrix event rank must be at most 15')
        provided = {} if out is None else out
        if not isinstance(provided, dict) or set(provided)-set(spec['outputs']):
            raise ValueError('out must map reviewed output names to arrays')
        buffers = []
        option_arrays = [np.asarray(value) for value in options.values()]
        for arg, value in provided.items():
            dtype = self._bridge._array_dtype(spec['metadata'][arg])
            if not isinstance(value, np.ndarray) or value.dtype != dtype:
                raise TypeError(f'out[{arg!r}] must have native dtype {dtype}')
            if (value.shape != batch or not value.flags.writeable or not value.flags.aligned
                    or not (value.flags.c_contiguous or value.flags.f_contiguous)):
                raise ValueError('out needs exact shapes and writable aligned contiguous storage')
            if any(np.may_share_memory(value, other)
                   for other in [state._state, *originals.values(), *option_arrays, *buffers]):
                raise ValueError('outputs must be disjoint from state, original inputs and each other')
            buffers.append(value)
        packed = {}
        for arg, original in originals.items():
            event = tuple(dimensions[d] for d in spec['shapes'][arg][:-1])
            expanded = np.broadcast_to(original, batch+event)
            if event:
                expanded = np.moveaxis(expanded, tuple(range(len(batch), len(batch)+len(event))),
                                       tuple(range(len(event))))
            packed[arg] = np.array(expanded.reshape(event+(count,), order='F'),
                                   dtype=np.float64, order='F', copy=True)
        result = getattr(self._bridge, name)(state, **packed, **options)
        if result.status:
            raise ValueError(f'Probability batch rejected before evaluation: status {result.status}')
        outputs = {}
        for arg, array in result.outputs.items():
            value = array.reshape(batch, order='F')
            if arg in provided:
                provided[arg][...] = value
                value = provided[arg]
            outputs[arg] = value
        return ArrayResult(0, outputs)

    @staticmethod
    def _inputs(x, mean, cov, lower_limit):
        shape = np.shape(x)
        if not shape or shape[-1] < 1:
            raise ValueError('x must have a nonempty trailing event axis')
        n = shape[-1]
        if n*n > np.iinfo(np.intc).max:
            raise ValueError('square event capacity must fit C int')
        return dict(x=x, mean=np.zeros(n) if mean is None else mean,
                    cov=np.eye(n) if cov is None else cov,
                    low=np.full(n, -np.inf) if lower_limit is None else lower_limit)

    def normal_cdf(self, state, x, mean=None, cov=None, *, lower_limit=None,
                   allow_singular=False, maxpts=0, abseps=1e-5, releps=1e-5, out=None):
        """Normal box probabilities; reversed limits retain the native signed convention."""
        return self._evaluate('normal_cdf', state, self._inputs(x, mean, cov, lower_limit),
                              dict(allow_singular=allow_singular, maxpts=maxpts,
                                   abseps=abseps, releps=releps), out)

    def normal_logcdf(self, state, x, mean=None, cov=None, *, lower_limit=None,
                      allow_singular=False, maxpts=0, abseps=1e-5, releps=1e-5, out=None):
        """Native normal log-box probabilities, including its existing tail limitations."""
        return self._evaluate('normal_logcdf', state, self._inputs(x, mean, cov, lower_limit),
                              dict(allow_singular=allow_singular, maxpts=maxpts,
                                   abseps=abseps, releps=releps), out)

    def t_cdf(self, state, x, loc=None, shape=None, df=1., *, lower_limit=None,
              allow_singular=False, maxpts=0, out=None):
        """Student t box probabilities; positive infinite df selects the native normal limit."""
        parameters = self._inputs(x, loc, shape, lower_limit)
        parameters['df'] = df
        return self._evaluate('t_cdf', state, parameters,
                              dict(allow_singular=allow_singular, maxpts=maxpts), out)

    def normal_box(self, state, cov, low, high, *, maxpts=0, abseps=1e-5, out=None):
        """Centered normal boxes with native error estimates, sample counts and qmv statuses."""
        return self._evaluate('normal_box', state, dict(cov=cov, low=low, high=high),
                              dict(maxpts=maxpts, abseps=abseps), out)

    def t_box(self, state, shape, low, high, df=1., *, maxpts=0, abseps=1e-5, out=None):
        """Centered t boxes with native diagnostics and the existing box-limit convention."""
        return self._evaluate('t_box', state, dict(cov=shape, low=low, high=high, df=df),
                              dict(maxpts=maxpts, abseps=abseps), out)
