# SPDX-License-Identifier: MIT
"""Nonlinear least squares with native diagnostics copied from private result owners."""
from inspect import signature
import numpy as np
from .optimize import SolverResult


class NonlinearLeastSquares:
    """Preserve native defaults, including explicit residual counts and callback stops."""

    _fields = {
        'least_squares': dict(x=1, cost=0, fun=1, jac=2, jac_is_operator=0,
            grad=1, optimality=0, active_mask=1, nfev=0, njev=0, status=0, success=0),
        'leastsq': dict(x=1, cov_x=2, fvec=1, fjac=2, ipvt=1, qtf=1,
            nfev=0, njev=0, status=0, success=0),
        'curve_fit': dict(popt=1, pcov=2, fvec=1, cost=0, nfev=0, njev=0,
            status=0, success=0),
    }

    def __init__(self, api):
        self._raw = api.least_squares

    @staticmethod
    def _checked(result, operation):
        if result.status:
            raise ValueError(operation+': adapter returned status '+str(result.status))
        return result.outputs

    def _array(self, handle, prefix, field, rank):
        method = getattr(self._raw, prefix+'_result_'+field)
        query = method(handle)
        if query.status not in (0, 9):
            self._checked(query, field)
        capacities = {'capacity_'+str(i): query.outputs['used_'+str(i)]
                      for i in range(1, rank+1)}
        value = self._checked(method(handle, **capacities), field)['value']
        value.setflags(write=False)
        return value

    def _text(self, handle, prefix, field):
        method = getattr(self._raw, prefix+'_result_'+field)
        query = method(handle)
        if query.status not in (0, 9):
            self._checked(query, field)
        codes = self._checked(method(handle, capacity=query.outputs['used']), field)['values']
        return bytes(int(code) for code in codes).decode('ascii')

    def least_squares(self, fun, x0, m, **options):
        """Fit m residuals; x_scale accepts a numeric vector, None, or 'jac'."""
        scale = options.get('x_scale')
        name = ('least_squares_jac_scale' if isinstance(scale, str)
                else 'least_squares_numeric_scale')
        return self._evaluate(name, fun, x0, m, **options)

    def leastsq(self, fun, x0, m, **options):
        """Run native MINPACK leastsq, retaining covariance and QR diagnostics."""
        return self._evaluate('leastsq', fun, x0, m, **options)

    def curve_fit(self, model, xdata, ydata, p0, **options):
        """Fit a model using native data weights, bounds and covariance rules."""
        return self._evaluate('curve_fit', model, xdata, ydata, p0, **options)

    def _evaluate(self, name, *args, **options):
        if 'destination' in options or 'out' in options:
            raise TypeError('NonlinearLeastSquares owns its result destination')
        native = getattr(self._raw, name)
        sig = signature(native)
        parameters = [p for p in sig.parameters.values()
                      if p.name not in ('destination', 'out')]
        bound = sig.replace(parameters=parameters).bind(*args, **options)
        for parameter, choices in self._raw._specs[name].get('character_inputs', {}).items():
            value = bound.arguments.get(parameter)
            if value is not None:
                if not isinstance(value, str):
                    raise TypeError(parameter+' must be a string or None')
                normalized = {literal.strip().lower(): code for literal, code in choices.items()}
                try:
                    bound.arguments[parameter] = normalized[value.strip().lower()]
                except KeyError:
                    raise ValueError('Unknown '+parameter+': '+value) from None
        callback = bound.arguments.get('callback')
        sparsity = bound.arguments.get('jac_sparsity')
        if sparsity is not None:
            mask = np.asarray(sparsity)
            if mask.dtype.kind == 'b':
                bound.arguments['jac_sparsity'] = mask.astype(np.intc)
        if callback is not None:
            if not callable(callback):
                raise TypeError('callback must be callable or None')
            def predicate(x, fvec, cost, nit, nfev):
                stop = callback(x, fvec, float(cost[0]), int(nit[0]), int(nfev[0]))
                if not isinstance(stop, (bool, np.bool_)):
                    raise TypeError('iteration callback must return a boolean stop decision')
                return np.array([int(stop)], dtype=np.intc)
            bound.arguments['callback'] = predicate
        label = 'least_squares' if name.startswith('least_squares_') else name
        handle = self._checked(getattr(self._raw, label+'_create')(), 'create')['handle']
        try:
            self._checked(native(*bound.args, **bound.kwargs, destination=handle), name)
            fields = {}
            for field, rank in self._fields[label].items():
                if rank:
                    fields[field] = self._array(handle, label, field, rank)
                else:
                    value = self._checked(getattr(self._raw, label+'_result_'+field)(handle), field)['value']
                    fields[field] = bool(value) if field in ('success', 'jac_is_operator') else value
            fields['message'] = self._text(handle, label, 'message')
            if label == 'least_squares':
                fields['method'] = self._text(handle, label, 'method')
            return SolverResult(int(fields.pop('status')), fields)
        finally:
            handle.close()
