# SPDX-License-Identifier: MIT
"""Persistent QMC engines and distribution samplers with explicit random streams."""
import operator
import numpy as np
from ._runtime import Distribution


class QMCEngine:
    """Own a Sobol, Halton or Latin-hypercube engine; close or use a with block.

    Reset preserves scrambling and does not rewind the supplied RNG. Latin
    hypercube draws are separate designs, so reset only resets its native count.
    """
    def __init__(self, api, method, d, state, *, scramble=True, bits=30, strength=1):
        self._group = api.qmc_engine
        self._state = state
        self._d = operator.index(d)
        methods = {'sobol': 1, 'halton': 2, 'latin_hypercube': 3}
        if method not in methods:
            raise ValueError('method must be sobol, halton or latin_hypercube')
        result = self._group.create(state, methods[method], self._d, scramble, bits, strength)
        self._handle = result.outputs['handle']
        if result.status:
            if self._handle is not None:
                self._handle.close()
            raise ValueError(f'QMC initialization failed: status {result.status}')

    @property
    def closed(self):
        return self._handle.closed

    @property
    def num_generated(self):
        """Return the exact consumed sequence count, including skipped positions."""
        result = self._group.count(self._handle)
        if result.status:
            raise ValueError(f'QMC count query failed: status {result.status}')
        return result.outputs['count']

    def close(self):
        self._handle.close()

    def __enter__(self):
        if self.closed:
            raise ValueError('QMC engine is closed')
        return self

    def __exit__(self, *exc):
        self.close()

    def __copy__(self):
        raise TypeError('QMC engine ownership cannot be copied')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('QMC engines cannot be pickled')

    def _random(self, n, m, out):
        result = self._group.random(self._state, self._handle, m, n=n, d=self._d,
                                    out=None if out is None else {'sample': out})
        if result.status:
            raise ValueError(f'QMC sampling failed: status {result.status}')
        return result.outputs['sample']

    def random(self, n, *, out=None):
        """Return an (n,d) float64 array, optionally in a supplied Fortran buffer."""
        return self._random(operator.index(n), -1, out)

    def random_base2(self, m, *, out=None):
        """Sobol only: draw 2**m points; cumulative count must be a power of two."""
        m = operator.index(m)
        if not 0 <= m <= 30:
            raise ValueError('m must be in 0..30')
        return self._random(1 << m, m, out)

    def reset(self):
        """Reset the sequence counter without rewinding the external stream."""
        result = self._group.reset(self._handle)
        if result.status:
            raise ValueError(f'QMC reset failed: status {result.status}')
        return self

    def fast_forward(self, n):
        """Skip Sobol/Halton points; unsupported for Latin hypercubes."""
        result = self._group.fast_forward(self._handle, operator.index(n))
        if result.status:
            raise ValueError(f'QMC skip failed: status {result.status}')
        return self


class QMCSampler:
    """Owned QMC distribution or Poisson-disk sampler with explicit RNG state."""
    def _initialize(self, api, state, result, d, counts=False):
        self._group, self._state, self._d = api.qmc_sampler, state, d
        self._counts = counts
        self._handle = result.outputs['handle']
        if result.status:
            if self._handle is not None:
                self._handle.close()
            raise ValueError(f'QMC sampler initialization failed: status {result.status}')

    @property
    def closed(self):
        return self._handle.closed

    def close(self):
        self._handle.close()

    def __enter__(self):
        if self.closed:
            raise ValueError('QMC sampler is closed')
        return self

    def __exit__(self, *exc):
        self.close()

    def __copy__(self):
        raise TypeError('QMC sampler ownership cannot be copied')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('QMC samplers cannot be pickled')

    def reset(self):
        """Reset sequence or disk history; do not rewind external RNG state."""
        result = self._group.reset(self._handle)
        if result.status:
            raise ValueError(f'QMC sampler reset failed: status {result.status}')
        return self

    def random(self, n, *, out=None):
        """Return (n,d) draws; Poisson disk returns only accepted leading rows."""
        dimensions = dict(n=operator.index(n), d=self._d)
        name = 'counts' if self._counts else 'sample'
        dimensions['out'] = None if out is None else {name: out}
        if self._counts:
            result = self._group.counts(self._handle, **dimensions)
        else:
            result = self._group.points(self._state, self._handle, **dimensions)
        if result.status:
            raise ValueError(f'QMC sampler draw failed: status {result.status}')
        values = result.outputs[name]
        if self._counts or result.outputs['n_drawn'] == dimensions['n']:
            return values
        return values[:result.outputs['n_drawn']]


class QMCMultinomial(QMCSampler):
    """Persistent Sobol multinomial counts, with C-int trial counts and outputs."""
    def __init__(self, api, pvals, n_trials, state, *, scramble=True, bits=30):
        pvals = Distribution._real_array(pvals, 'pvals')
        if pvals.ndim != 1:
            raise ValueError('pvals must be a vector')
        result = api.qmc_sampler.multinomial_create(state, pvals, n_trials, scramble, bits)
        self._initialize(api, state, result, pvals.size, counts=True)


class QMCNormal(QMCSampler):
    """Persistent Sobol multivariate normal; cov_root R satisfies R.T @ R = cov."""
    def __init__(self, api, mean, state, *, cov=None, cov_root=None,
                 inv_transform=True, scramble=True, bits=30):
        mean = Distribution._real_array(mean, 'mean')
        if mean.ndim != 1:
            raise ValueError('mean must be a vector')
        if cov is not None and cov_root is not None:
            raise ValueError('cov and cov_root are mutually exclusive')
        mode, matrix = 0, np.eye(mean.size)
        if cov is not None:
            mode, matrix = 1, cov
        elif cov_root is not None:
            mode, matrix = 2, cov_root
        result = api.qmc_sampler.normal_create(state, mean, matrix, mode,
                                               inv_transform, scramble, bits)
        self._initialize(api, state, result, mean.size)


class PoissonDisk(QMCSampler):
    """Persistent Bridson disk history; random may return fewer points than requested."""
    def __init__(self, api, d, state, *, radius=.05, hypersphere='volume',
                 ncandidates=30, lower=None, upper=None):
        d = operator.index(d)
        if d < 1:
            raise ValueError('d must be positive')
        if hypersphere not in ('volume', 'surface'):
            raise ValueError('hypersphere must be volume or surface')
        lower = np.zeros(d) if lower is None else lower
        upper = np.ones(d) if upper is None else upper
        if np.shape(lower) != (d,) or np.shape(upper) != (d,):
            raise ValueError('bounds must have shape (d,)')
        result = api.qmc_sampler.disk_create(lower, upper, radius,
                                             hypersphere == 'surface', ncandidates)
        self._initialize(api, state, result, d)
        # Disk initialization has no native RNG argument; validate Python ownership now.
        try:
            self.random(0)
        except Exception:
            self.close()
            raise

    def fill_space(self, *, batch_size=256):
        """Return newly accepted points until exhaustion, in caller-selected batches."""
        batch_size = operator.index(batch_size)
        if batch_size < 1:
            raise ValueError('batch_size must be positive')
        parts = []
        with self._handle._lock:
            while True:
                points = self.random(batch_size)
                if points.shape[0] == 0:
                    break
                parts.append(points)
        return np.vstack(parts) if parts else np.empty((0,self._d))
