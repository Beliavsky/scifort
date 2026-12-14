# SPDX-License-Identifier: MIT
"""SciFort extension: aggregate native distribution log-likelihood gradients."""
from functools import partial
import numpy as np
from ._runtime import Distribution


class AggregateScores:
    """Scores summed over a vector of observations, in native component order."""

    _component_exceptions = (
        ('irwinhall', ('loc', 'scale')), ('ksone', ('loc', 'scale')),
        ('kstwo', ('loc', 'scale')), ('bernoulli', ('p',)), ('poisson', ('mu',)),
        ('geometric', ('p',)), ('binomial', ('p',)), ('negative_binomial', ('n', 'p')),
        ('randint', ()), ('planck', ('lambda_',)), ('dlaplace', ('a',)), ('logser', ('p',)),
        ('betabinom', ('a', 'b')), ('hypergeom', ()), ('nhypergeom', ()),
        ('boltzmann', ('lambda_',)), ('betanbinom', ('a', 'b')), ('yulesimon', ('alpha',)),
        ('zipf', ('a',)), ('zipfian', ('a',)), ('skellam', ('mu1', 'mu2')),
        ('nchypergeom_fisher', ('odds',)), ('nchypergeom_wallenius', ('odds',)))

    def __init__(self, bridge):
        self._bridge = bridge
        self._variants = {}
        for method in bridge._specs:
            family, separator, suffix = method.partition('_score')
            if not separator or suffix not in ('', '_real', '_int'):
                raise ValueError('Unexpected aggregate-score method: '+method)
            variant = 'integer' if suffix == '_int' else 'real'
            self._variants.setdefault(family, {})[variant] = method

    @property
    def families(self):
        """Available native family names, in alphabetical order."""
        return tuple(sorted(self._variants))

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self._variants))

    def component_names(self, family, *, p=None):
        """Names in gradient order; Poisson-binomial labels use zero-based indices."""
        if family not in self._variants:
            raise ValueError('Unknown aggregate-score family: '+str(family))
        if family == 'poisson_binom':
            if p is None or np.ma.isMaskedArray(p):
                raise TypeError('p must be an unmasked probability vector')
            probabilities = Distribution._real_array(p, 'p')
            if probabilities.ndim != 1:
                raise ValueError('p must be a vector')
            return tuple('p['+str(index)+']' for index in range(probabilities.size))
        spec = self._bridge._specs[self._variants[family]['real']]
        aliases = spec.get('input_names', {})
        names = dict(self._component_exceptions).get(family)
        if names is None:
            names = tuple(aliases.get(name, name) for name in spec['inputs'] if name != 'data')
        if len(names) != spec['output_dimensions']['nscore']:
            raise ValueError('Aggregate-score component contract mismatch: '+family)
        return names

    def __getattr__(self, family):
        variants = self.__dict__.get('_variants', {})
        if family not in variants:
            raise AttributeError(family)
        method = partial(self.evaluate, family)
        method.__doc__ = 'Return the aggregate '+family+' score in native component order.'
        return method

    def evaluate(self, family, data, *, out=None, **parameters):
        """Return a binary64 gradient; preserve native NaNs and optional defaults."""
        if not isinstance(family, str) or family not in self._variants:
            raise ValueError('Unknown aggregate-score family: '+str(family))
        variants = self._variants[family]
        if np.ma.isMaskedArray(data):
            raise TypeError('data cannot be a masked array')
        # Validate integer lists before NumPy can round mixed signed/large values.
        if 'integer' in variants and isinstance(data, (list, tuple)) and all(
                isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
                for v in data):
            limits = np.iinfo(np.intc)
            if any(int(v) < limits.min or int(v) > limits.max for v in data):
                raise ValueError('data is outside the supported C integer range')
            data = np.asarray(data, dtype=np.intc)
        data = Distribution._real_array(data, 'data')
        if data.ndim != 1:
            raise ValueError('data must be a vector')
        use_integer = 'integer' in variants and data.dtype.kind in 'iu'
        if use_integer:
            limits = np.iinfo(np.intc)
            if data.size and (int(data.min()) < limits.min or int(data.max()) > limits.max):
                raise ValueError('data is outside the supported C integer range')
            spec = self._bridge._specs[variants['integer']]
            aliases = spec.get('input_names', {})
            for name in spec['inputs']:
                if name != 'data' and spec['metadata'][name]['category'] == 'integer':
                    value = parameters.get(aliases.get(name, name))
                    if not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_)):
                        use_integer = False
        method = variants['integer' if use_integer else 'real']
        spec = self._bridge._specs[method]
        aliases = spec.get('input_names', {})
        allowed = {aliases.get(name, name) for name in spec['inputs'] if name != 'data'}
        unexpected = set(parameters)-allowed
        if unexpected:
            raise TypeError('Unexpected score parameter(s): '+', '.join(sorted(unexpected)))
        parameters = dict(parameters)
        for name in spec['inputs']:
            public = aliases.get(name, name)
            if name == 'data' or public not in parameters:
                continue
            value = parameters[public]
            if np.ma.isMaskedArray(value):
                raise TypeError(public+' cannot be a masked array')
            if spec['metadata'][name]['rank']:
                value = Distribution._real_array(value, public)
                if value.ndim != 1:
                    raise ValueError(public+' must be a vector')
                if np.may_share_memory(data, value):
                    value = value.copy()
            elif isinstance(value, np.ndarray) and value.ndim == 0:
                value = value.copy()
            parameters[public] = value
        if not use_integer:
            data = np.asarray(data, dtype=np.float64)
        outputs = None if out is None else {'gradient': out}
        result = getattr(self._bridge, method)(data, out=outputs, **parameters)
        if result.status:
            raise ValueError(f'Aggregate-score adapter failed: status {result.status}')
        return result.outputs['gradient']
