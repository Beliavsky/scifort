# SPDX-License-Identifier: MIT
"""Validate opt-in flat reduction roles and emit shaped Python methods."""


def prepare(rules, specs, defaults, prefix, py_name):
    if not isinstance(rules, dict):
        raise ValueError('reductions must map native procedures to role objects')
    reviewed, methods = {}, []
    names = set(specs)
    fields = {'name', 'input', 'shape', 'output', 'output_shape', 'output_rank',
              'count', 'axis', 'keepdims', 'max_rank'}
    for native, rule in sorted(rules.items()):
        if not native.startswith(prefix) or native[len(prefix):] not in specs:
            raise ValueError('reduction must name a selected array procedure')
        method = native[len(prefix):]
        spec = specs[method]
        if any(spec.get(key) for key in ('optional_arrays', 'dimension_defaults', 'dimension_sources',
                                        'zero_based_indices', 'array_defaults', 'state_codecs',
                                        'opaque_handles', 'result_argument', 'synthetic_status',
                                        'length_choices', 'integer_limits', 'integer_sums')):
            raise ValueError('reduction roles cannot combine with other array conversion policies')
        if not isinstance(rule, dict) or set(rule) != fields:
            raise ValueError('reduction needs explicit array, count, axis and result roles')
        if type(rule['max_rank']) is not int or not 1 <= rule['max_rank'] <= 15:
            raise ValueError('reduction max_rank must be an integer in [1,15]')
        for field in fields - {'max_rank'}:
            if not isinstance(rule[field], str):
                raise ValueError('reduction names and roles must be identifiers')
            py_name(rule[field])
        alias = rule['name']
        if alias.startswith('_') or alias in names or alias in {'out', 'self'} or hasattr(object, alias):
            raise ValueError('duplicate or reserved reduction method name')
        names.add(alias)
        roles = [rule[k] for k in fields - {'name', 'max_rank'}]
        if len(set(roles)) != len(roles):
            raise ValueError('reduction roles must be distinct')
        expected = {'input': ('real', 1, 'in'), 'shape': ('integer', 1, 'in'),
                    'output': ('real', 1, 'out'), 'output_shape': ('integer', 1, 'out'),
                    'output_rank': ('integer', 0, 'out'), 'axis': ('integer', 0, 'in'),
                    'keepdims': ('integer', 0, 'in')}
        for role, (category, rank, intent) in expected.items():
            info = spec['metadata'].get(rule[role], {})
            if ((info.get('category'), info.get('rank'), info.get('intent')) !=
                    (category, rank, intent) or info.get('optional')):
                raise ValueError(f'reduction {role} must be a required {intent} {category} rank-{rank} argument')
        if set(spec['outputs']) != {rule[k] for k in ('output', 'output_shape', 'output_rank')}:
            raise ValueError('reduction needs exactly value, shape and rank outputs')
        sizes = {}
        for role in ('input', 'shape', 'output'):
            shape = spec['shapes'][rule[role]]
            if len(shape) != 1:
                raise ValueError('reduction roles require one-dimensional buffers')
            dim = shape[0]
            definition = spec['definitions'].get(dim, {})
            if (definition.get('argument') != rule[role] or
                    definition.get('axis') not in (None, 1)):
                raise ValueError('reduction dimensions must be defined by their buffer lengths')
            sizes[role] = dim
        if (len(set(sizes.values())) != 3 or set(spec['dimensions']) != set(sizes.values())
                or sizes['output'] != rule['count']
                or spec['shapes'][rule['output_shape']] != [sizes['shape']]
                or spec.get('output_dimensions') != {rule['count']: 1}):
            raise ValueError('reduction shape/count roles disagree with the reviewed contract')
        reserved = {'data', 'axis', 'keepdims', 'out', 'self'}
        hidden = {rule[k] for k in ('input', 'shape', 'axis', 'keepdims')}
        residual = [arg for arg in spec['inputs'] if arg not in hidden]
        for arg in residual:
            info = spec['metadata'][arg]
            if (arg in reserved or info['rank'] or info['category'] not in ('real', 'integer', 'logical')
                    or info.get('optional')):
                raise ValueError('reduction additional inputs must be ordinary scalar parameters')
        values = defaults.get(native, {})
        if values.get(rule['axis']) != 0 or values.get(rule['keepdims']) != 0:
            raise ValueError('reduction raw defaults must reduce all elements and drop dimensions')
        required = [arg for arg in residual if arg not in values]
        optional = [f'{arg}={values[arg]!r}' for arg in residual if arg in values]
        signature = ', '.join(['self', 'data', *required, 'axis=None', 'keepdims=False',
                               *optional, '*', 'out=None'])
        actuals = ', '.join(f'{arg!r}: {arg}' for arg in residual)
        methods += [f'    def {alias}({signature}):',
                    '        """Reduce one NumPy axis or all elements; return shaped ArrayResult outputs."""',
                    f'        return self._invoke_reduction({alias!r}, data, {{{actuals}}}, axis, keepdims, out)', '']
        reviewed[alias] = dict(rule, method=method)
    return reviewed, methods
