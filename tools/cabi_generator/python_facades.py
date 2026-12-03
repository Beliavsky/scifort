# SPDX-License-Identifier: MIT
"""Named reduction facade mixins; callers supply the reviewed group as _nd."""
import numpy as np


class _ReductionFacade:
    _facade_specs = {}

    def _evaluate_nd(self, name, data, parameters, axis, keepdims, out):
        rule = self._facade_specs[name]
        if rule['integer_method'] is not None:
            limits = np.iinfo(np.intc)

            def check_nested(value):
                # Check Python integers before NumPy can promote mixed signed/unsigned
                # values to float64 and lose information. Do not copy array views.
                if isinstance(value, (list, tuple)):
                    for item in value:
                        check_nested(item)
                elif isinstance(value, np.ndarray) and value.dtype.kind in 'iu':
                    if value.size and (int(value.min()) < limits.min or int(value.max()) > limits.max):
                        raise ValueError('integer observations must fit C int')
                elif isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
                    if not limits.min <= int(value) <= limits.max:
                        raise ValueError('integer observations must fit C int')

            check_nested(data)
        original = np.asarray(data)
        use_integer = False
        if rule['integer_method'] is not None:
            if original.dtype.kind in 'iu':
                if original.size and (int(original.min()) < limits.min or int(original.max()) > limits.max):
                    raise ValueError('integer observations must fit C int')
                use_integer = all(isinstance(parameters[arg], (int, np.integer))
                    and not isinstance(parameters[arg], (bool, np.bool_))
                    for arg in rule['integer_parameters'])
        # Scalar views may alias observations or outputs. The C ABI receives
        # independent scalar storage, as in the existing vector facade.
        parameters = {k: v.copy() if isinstance(v, np.ndarray) and v.ndim == 0 else v
                      for k, v in parameters.items()}
        method = rule['integer_method'] if use_integer else rule['method']
        result = getattr(self._nd, method)(original, axis=axis, keepdims=keepdims, out=out, **parameters)
        if result.status:
            raise ValueError(f'Likelihood reduction adapter failed: status {result.status}')
        return result
