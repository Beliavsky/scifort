# SPDX-License-Identifier: MIT
"""One native vector/matrix draw per broadcast parameter set, using explicit state."""
import math

import numpy as np

from ._runtime import ArrayResult, StateBuffer


class MultivariateSampling:
    """SciFort extension: trailing event axes, broadcast batch axes, per-draw statuses.

    Calls return ``ArrayResult(0, {'samples': ..., 'draw_status': ...})`` after
    processing every slice, including native numerical failures. Inspect every
    draw status before using samples. One stream is advanced in Fortran batch
    order (the leftmost batch index varies fastest). Never share a live stream
    between concurrent calls. All parameters are explicit; native defaults can
    be supplied as arrays/scalars and broadcast in Python.
    """

    def __init__(self, api):
        self._bridge = api.multivariate_sampling_batch

    def _draw(self, name, state, parameters, out):
        spec = self._bridge._specs[name]
        if not isinstance(state, StateBuffer) or state._library is not self._bridge._library:
            raise TypeError('state must belong to this library instance')
        originals, dimensions, batches = {}, {}, []
        maximum = np.iinfo(np.intc).max
        for arg, value in parameters.items():
            original = np.asarray(value)
            info = spec['metadata'][arg]
            integer = info['category'] == 'integer'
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
        provided = {} if out is None else out
        if not isinstance(provided, dict) or set(provided)-set(output_shapes):
            raise ValueError('out must map samples/draw_status to arrays')
        buffers = []
        for arg, value in provided.items():
            dtype = self._bridge._array_dtype(spec['metadata'][arg])
            if not isinstance(value, np.ndarray) or value.dtype != dtype:
                raise TypeError(f'out[{arg!r}] must have native dtype {dtype}')
            if (value.shape != output_shapes[arg] or not value.flags.writeable
                    or not value.flags.aligned
                    or not (value.flags.c_contiguous or value.flags.f_contiguous)):
                raise ValueError('out needs exact shapes and writable aligned contiguous storage')
            if any(np.may_share_memory(value, other)
                   for other in [state._state, *originals.values(), *buffers]):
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
                dtype=self._bridge._array_dtype(spec['metadata'][arg]), order='F', copy=True)
        result = getattr(self._bridge, name)(state, **packed)
        if result.status:
            raise ValueError(f'Sampling batch rejected before drawing: status {result.status}')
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

    def dirichlet(self, state, alpha, *, out=None):
        """Draw simplex vectors; alpha has trailing category axis."""
        return self._draw('dirichlet', state, dict(alpha=alpha), out)

    def multinomial(self, state, n, p, *, out=None):
        """Draw intc category counts; n is integer, p has trailing category axis."""
        return self._draw('multinomial', state, dict(n=n, p=p), out)

    def multivariate_hypergeom(self, state, m, n, *, out=None):
        """Draw intc counts without replacement; m and n must contain integers."""
        return self._draw('multivariate_hypergeom', state, dict(m=m, n=n), out)

    def random_table(self, state, row, col, *, out=None):
        """Draw intc tables with trailing row/column event axes and integer margins."""
        return self._draw('random_table', state, dict(row=row, col=col), out)

    def vonmises_fisher(self, state, mu, kappa, *, out=None):
        """Draw directions; mu is unit length, kappa is finite and strictly positive."""
        return self._draw('vonmises_fisher', state, dict(mu=mu, kappa=kappa), out)

    def multivariate_normal(self, state, mean, cov, *, out=None):
        """Draw normal vectors; singular positive-semidefinite covariances are accepted."""
        return self._draw('multivariate_normal', state, dict(mean=mean, cov=cov), out)

    def multivariate_t(self, state, loc, shape, df, *, out=None):
        """Draw t vectors; singular shapes and positive infinite df follow native rules."""
        return self._draw('multivariate_t', state, dict(loc=loc, shape=shape, df=df), out)

    def wishart(self, state, df, scale, *, out=None):
        """Draw Wishart matrices; scale has trailing square event axes."""
        return self._draw('wishart', state, dict(df=df, scale=scale), out)

    def invwishart(self, state, df, scale, *, out=None):
        """Draw inverse-Wishart matrices; scale has trailing square event axes."""
        return self._draw('invwishart', state, dict(df=df, scale=scale), out)

    def matrix_normal(self, state, mean, rowcov, colcov, *, out=None):
        """Draw rectangular normal matrices with explicit mean and covariance factors."""
        return self._draw('matrix_normal', state, dict(mean=mean, rowcov=rowcov, colcov=colcov), out)

    def matrix_t(self, state, mean, row_spread, col_spread, df, *, out=None):
        """Draw rectangular t matrices with explicit mean, spreads and degrees of freedom."""
        return self._draw('matrix_t', state,
            dict(mean=mean, row_spread=row_spread, col_spread=col_spread, df=df), out)
