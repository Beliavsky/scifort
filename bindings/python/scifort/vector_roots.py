# SPDX-License-Identifier: MIT
"""Vector nonlinear solvers with copied native diagnostics and private result ownership."""
from functools import partial
from inspect import signature
import numpy as np
from .optimize import SolverResult


class VectorRoots:
    """Run native vector solvers once; numerical nonconvergence returns diagnostics."""

    methods = ('fsolve', 'broyden1', 'broyden2', 'anderson', 'linearmixing',
               'diagbroyden', 'excitingmixing', 'root', 'newton_krylov')

    def __init__(self, api):
        self._raw = api.vector_roots

    def __getattr__(self, name):
        if name not in self.methods:
            raise AttributeError(name)
        method = partial(self.evaluate, name)
        native = signature(getattr(self._raw, name))
        method.__signature__ = native.replace(parameters=[
            p for p in native.parameters.values() if p.name not in ('destination', 'out')])
        return method

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self.methods))

    @staticmethod
    def _checked(result, operation):
        if result.status:
            raise ValueError(operation+': adapter returned status '+str(result.status))
        return result.outputs

    def _array(self, handle, field, rank):
        method = getattr(self._raw, 'result_'+field)
        query = method(handle)
        # Zero-capacity queries report required dimensions with status 9.
        if query.status not in (0, 9):
            self._checked(query, field)
        capacities = {'capacity_'+str(i): query.outputs['used_'+str(i)]
                      for i in range(1, rank+1)}
        value = self._checked(method(handle, **capacities), field)['value']
        value.setflags(write=False)
        return value

    def _text(self, handle, field):
        method = getattr(self._raw, 'result_'+field)
        query = method(handle)
        if query.status not in (0, 9):
            self._checked(query, field)
        codes = self._checked(method(handle, capacity=query.outputs['used']), field)['values']
        return bytes(int(code) for code in codes).decode('ascii')

    def evaluate(self, name, *args, **kwargs):
        """Preserve native optional defaults; callbacks receive read-only point vectors."""
        if name not in self.methods:
            raise ValueError('Unknown vector root solver: '+str(name))
        if 'destination' in kwargs or 'out' in kwargs:
            raise TypeError('VectorRoots owns its result destination')
        native = getattr(self._raw, name)
        sig = signature(native)
        # Bind without exposing an owner to user callbacks or keyword arguments.
        parameters = [p for p in sig.parameters.values()
                      if p.name not in ('destination', 'out')]
        bound = sig.replace(parameters=parameters).bind(*args, **kwargs)
        for parameter, choices in self._raw._specs[name].get('character_inputs', {}).items():
            value = bound.arguments.get(parameter)
            if value is not None:
                if not isinstance(value, str):
                    raise TypeError(parameter+' must be a string or None')
                try:
                    normalized = {literal.strip().lower(): code for literal, code in choices.items()}
                    bound.arguments[parameter] = normalized[value.strip().lower()]
                except KeyError:
                    raise ValueError('Unknown '+parameter+': '+value) from None
        for parameter in ('inner_m', 'jacobian_product', 'jacobian_transpose_product',
                          'inner_m_diag_rank_two_nonsymmetric_base_fun'):
            function = bound.arguments.get(parameter)
            if function is None:
                continue
            if not callable(function):
                raise TypeError(parameter+' must be callable or None')
            def paired_operator(*values, _function=function):
                result = _function(*values)
                if (isinstance(result, tuple) and len(result) == 2
                        and isinstance(result[1], (bool, np.bool_))):
                    result, success = result
                else:
                    success = True
                return result, np.array([int(success)], dtype=np.intc)
            bound.arguments[parameter] = paired_operator
        norm = bound.arguments.get('tol_norm')
        if norm is not None:
            if not callable(norm):
                raise TypeError('tol_norm must be callable or None')
            def paired_norm(x):
                value = np.asarray(norm(x))
                if value.ndim or value.dtype.kind not in 'fiu':
                    raise TypeError('tol_norm must return a real numeric scalar')
                return np.array([float(value)])
            bound.arguments['tol_norm'] = paired_norm
        handle = self._checked(self._raw.root_result_create(), 'create result')['handle']
        try:
            self._checked(native(**bound.arguments, destination=handle), name)
            values = {field: self._array(handle, field, rank) for field, rank in
                      (('x', 1), ('fun', 1), ('fjac', 2), ('r', 1), ('qtf', 1), ('ipvt', 1))}
            for field in ('nfev', 'njev', 'nit', 'success', 'status'):
                values[field] = self._checked(
                    getattr(self._raw, 'result_'+field)(handle), field)['value']
            for field in ('method', 'message'):
                values[field] = self._text(handle, field)
            return SolverResult(int(values.pop('status')), values)
        finally:
            handle.close()
