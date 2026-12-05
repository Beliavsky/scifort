# SPDX-License-Identifier: MIT
"""Persistent QMC engines with explicit external random streams."""
import operator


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
