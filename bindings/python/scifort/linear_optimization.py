# SPDX-License-Identifier: MIT
"""Native linear optimization and assignment with copied diagnostics and Python indices."""
from functools import partial
from inspect import signature
import numpy as np
from .optimize import SolverResult


class LinearOptimization:
    _owners = dict(lsq_linear='linear_lsq', lsq_linear_slsqp='linear_lsq',
        isotonic_regression='isotonic', quadratic_assignment='qap', linprog='linprog', milp='milp')
    _fields = dict(linear_lsq=dict(x=1, fun=1, grad=1, active_mask=1, cost=0,
        optimality=0, nit=0, status=0, success=0), isotonic=dict(x=1, weights=1, blocks=1, status=0),
        qap=dict(col_ind=1, fun=0, nit=0, status=0, success=0),
        linprog=dict(x=1, slack=1, con=1, fun=0, status=0, nit=0, success=0),
        milp=dict(x=1, fun=0, mip_dual_bound=0, mip_gap=0, mip_node_count=0, nit=0, status=0, success=0))
    methods = (*_owners, 'nnls', 'nnls_slsqp', 'linear_sum_assignment', 'quadratic_assignment_score')

    def __init__(self, api):
        self._raw = api.linear_optimization

    def __getattr__(self, name):
        if name not in self.methods:
            raise AttributeError(name)
        return partial(self.evaluate, name)

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self.methods))

    @staticmethod
    def _checked(result, operation):
        if result.status:
            raise ValueError(operation+': adapter returned status '+str(result.status))
        return result.outputs

    @staticmethod
    def _indices(value):
        array = np.asarray(value)
        if not array.size and isinstance(value, (list, tuple)):
            array = array.astype(np.intc)
        if array.dtype.kind not in 'iu':
            raise TypeError('indices must be integers')
        if np.any(array < -2**31) or np.any(array > 2**31-2):
            raise OverflowError('indices cannot be represented after one-based conversion')
        return (array.astype(np.int64)+1).astype(np.intc)

    def _fields_from(self, handle, label):
        values = {}
        for field, rank in self._fields[label].items():
            method = getattr(self._raw, label+'_result_'+field)
            if rank:
                query = method(handle)
                if query.status not in (0, 9):
                    self._checked(query, field)
                result = method(handle, capacity_1=query.outputs['used_1'])
                value = self._checked(result, field)['value']
                if (label, field) in (('qap', 'col_ind'), ('isotonic', 'blocks')):
                    value = value-1
                value.setflags(write=False)
            else:
                value = self._checked(method(handle), field)['value']
                if field == 'success':
                    value = bool(value)
            values[field] = value
        if label in ('linear_lsq', 'linprog', 'milp'):
            method = getattr(self._raw, label+'_result_message')
            query = method(handle)
            if query.status not in (0, 9):
                self._checked(query, 'message')
            codes = self._checked(method(handle, capacity=query.outputs['used']), 'message')['values']
            values['message'] = bytes(map(int, codes)).decode('ascii')
        code = int(values.pop('status'))
        if label == 'isotonic':
            values['success'] = code == 0
        return SolverResult(code, values)

    def evaluate(self, name, *args, **options):
        if name not in self.methods:
            raise ValueError('Unknown linear optimization method: '+str(name))
        if any(n in options for n in ('destination', 'out', 'n_x', 'n_row_ind', 'n_col_ind')):
            raise TypeError('LinearOptimization manages result buffers')
        method = getattr(self._raw, name)
        parameters = [p for p in signature(method).parameters.values()
            if p.name not in ('destination', 'out', 'n_x', 'n_row_ind', 'n_col_ind')]
        bound = signature(method).replace(parameters=parameters).bind(*args, **options)
        for arg, choices in self._raw._specs[name].get('character_inputs', {}).items():
            value = bound.arguments.get(arg)
            if value is not None:
                if not isinstance(value, str):
                    raise TypeError(arg+' must be a string or None')
                mapping = {s.lower().strip(): code for s, code in choices.items()}
                try:
                    bound.arguments[arg] = mapping[value.lower().strip()]
                except KeyError:
                    raise ValueError('Unknown '+arg+': '+value) from None
        for arg in ('partial_match', 'partial_guess', 'col_ind'):
            if arg in bound.arguments and bound.arguments[arg] is not None:
                bound.arguments[arg] = self._indices(bound.arguments[arg])
        if name.startswith('nnls'):
            matrix = np.asarray(bound.arguments['a'])
            if matrix.ndim != 2:
                raise ValueError('a must be a matrix')
            output = self._checked(method(**bound.arguments, n_x=matrix.shape[1]), name)
            output['x'].setflags(write=False)
            code = int(output['native_code'])
            return SolverResult(code, dict(x=output['x'], rnorm=output['rnorm'], success=code == 0))
        if name == 'linear_sum_assignment':
            matrix = np.asarray(bound.arguments['cost_matrix'])
            if matrix.ndim != 2:
                raise ValueError('cost_matrix must be a matrix')
            capacity = min(matrix.shape)
            output = self._checked(method(**bound.arguments, n_row_ind=capacity, n_col_ind=capacity), name)
            values = {}
            for field in ('row_ind', 'col_ind'):
                value = output[field][:output[field+'_used']]-1
                value.setflags(write=False)
                values[field] = value
            code = int(output['native_code'])
            return SolverResult(code, dict(values, success=code == 0))
        if name == 'quadratic_assignment_score':
            return self._checked(method(**bound.arguments), name)['value']
        label = self._owners[name]
        handle = self._checked(getattr(self._raw, label+'_create')(), 'create result')['handle']
        try:
            self._checked(method(**bound.arguments, destination=handle), name)
            return self._fields_from(handle, label)
        finally:
            handle.close()
