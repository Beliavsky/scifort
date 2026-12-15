# SPDX-License-Identifier: MIT
"""Native scalar solvers with Python callables and decoded result records."""
from dataclasses import dataclass
from functools import partial
from inspect import signature
from types import MappingProxyType
from typing import Mapping
import numpy as np

SOLVER_GROUPS = ('scalar_roots', 'scalar_minimize')
ROOT_METHODS = ('', 'bisect', 'brentq', 'brenth', 'ridder', 'toms748', 'newton', 'secant', 'halley')
MINIMUM_METHODS = ('', 'bounded', 'brent', 'golden')
ROOT_FLAGS = ((0, 'converged'), (-1, 'sign error'), (-2, 'convergence error'),
              (-3, 'value error'), (-5, 'invalid input'))
MINIMUM_FLAGS = ((0, 'converged'), (-1, 'bracket error'), (-2, 'convergence error'),
                 (-3, 'value error'), (-5, 'invalid input'))


@dataclass(frozen=True)
class SolverResult:
    """Native completion code and immutable named fields; failure remains inspectable."""

    status: int
    values: Mapping[str, object]

    def __post_init__(self):
        object.__setattr__(self, 'values', MappingProxyType(dict(self.values)))

    def __getattr__(self, name):
        values = object.__getattribute__(self, 'values')
        try:
            return values[name]
        except KeyError:
            raise AttributeError(name) from None

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self.values))

    def __reduce__(self):
        return type(self), (self.status, dict(self.values))

    @property
    def success(self):
        """Native success flag, or the root result's native convergence flag."""
        if 'success' in self.values:
            return self.values['success']
        return self.values['converged']


class ScalarSolvers:
    """Scalar root finding, minimization and bracket search; native defaults retained."""

    def __init__(self, api):
        self._api = api
        self._methods = {}
        for group in SOLVER_GROUPS:
            bridge = getattr(api, group)
            for name in bridge._specs:
                if name in self._methods:
                    raise ValueError('Ambiguous scalar solver method: '+name)
                self._methods[name] = (group, bridge)

    @property
    def vector_roots(self):
        """Vector nonlinear solvers with complete copied native result records."""
        if '_vector_roots' not in self.__dict__:
            from .vector_roots import VectorRoots
            self._vector_roots = VectorRoots(self._api)
        return self._vector_roots

    @property
    def linear(self):
        """Dense linear optimization, monotone regression and assignment procedures."""
        if '_linear' not in self.__dict__:
            from .linear_optimization import LinearOptimization
            self._linear = LinearOptimization(self._api)
        return self._linear

    @property
    def least_squares(self):
        """Nonlinear least squares and curve fitting with copied native diagnostics."""
        if '_least_squares' not in self.__dict__:
            from .least_squares import NonlinearLeastSquares
            self._least_squares = NonlinearLeastSquares(self._api)
        return self._least_squares

    @property
    def elementwise(self):
        """Independent grid solvers with shaped native diagnostic arrays."""
        if '_elementwise' not in self.__dict__:
            from .elementwise_solvers import ElementwiseSolvers
            self._elementwise = ElementwiseSolvers(self._api)
        return self._elementwise

    @property
    def methods(self):
        """Available native scalar method names, in alphabetical order."""
        return tuple(sorted(self._methods))

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self._methods))

    def __getattr__(self, name):
        methods = self.__dict__.get('_methods', {})
        if name not in methods:
            raise AttributeError(name)
        method = partial(self.evaluate, name)
        method.__doc__ = 'Evaluate native '+name+' and retain numerical failure details.'
        method.__signature__ = signature(getattr(methods[name][1], name))
        return method

    def evaluate(self, name, *args, **kwargs):
        """Use string method selectors; adapter errors raise, native failure returns a record."""
        if not isinstance(name, str) or name not in self._methods:
            raise ValueError('Unknown scalar solver: '+str(name))
        group, bridge = self._methods[name]
        native = getattr(bridge, name)
        bound = signature(native).bind(*args, **kwargs)
        methods = ROOT_METHODS if group == 'scalar_roots' else MINIMUM_METHODS
        if 'method' in bound.arguments and bound.arguments['method'] is not None:
            method = bound.arguments['method']
            if not isinstance(method, str):
                raise TypeError('method must be a string or None')
            try:
                bound.arguments['method'] = methods.index(method.strip().lower())
            except ValueError:
                raise ValueError('Unknown '+name+' method: '+method) from None
        for array in ('bracket', 'bounds'):
            if array in bound.arguments and np.ma.isMaskedArray(bound.arguments[array]):
                raise TypeError(array+' cannot be a masked array')
        result = native(**bound.arguments)
        if result.status:
            raise ValueError(name+': adapter returned status '+str(result.status))
        values = dict(result.outputs)
        status = int(values.pop('native_status'))
        for flag in ('converged', 'success'):
            if flag in values:
                if values[flag] not in (0, 1):
                    raise ValueError(name+': invalid logical result encoding')
                values[flag] = bool(values[flag])
        if 'flag_code' in values:
            flags = ROOT_FLAGS if group == 'scalar_roots' else MINIMUM_FLAGS
            try:
                values['flag'] = dict(flags)[values.pop('flag_code')]
            except KeyError:
                raise ValueError(name+': unknown result flag code') from None
        if 'method_used' in values:
            code = values.pop('method_used')
            if type(code) is not int or not 0 <= code < len(methods):
                raise ValueError(name+': unknown result method code')
            values['method'] = methods[code]
        for field in ('xa', 'xb'):
            if 'result_'+field in values:
                values[field] = values.pop('result_'+field)
        return SolverResult(status, values)
