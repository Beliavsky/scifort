# SPDX-License-Identifier: MIT
"""Validate explicit summary batch protocols and emit named event-aware facades."""
import math
from pathlib import Path
from pprint import pformat


def prepare(options, metadata, py_name, *, kind='summary'):
    if kind not in ('summary', 'density'):
        raise ValueError('unknown event facade kind')
    if (not isinstance(options, dict) or set(options) != {'group', 'methods'}
            or not isinstance(options['group'], str) or options['group'] not in metadata
            or not isinstance(options['methods'], dict) or not options['methods']):
        raise ValueError('summary_facades needs a reviewed group and named methods')
    group = metadata[options['group']]
    if group['reductions']:
        raise ValueError('summary protocols cannot combine with reductions')
    lines, reviewed = [], {}
    for name, rule in sorted(options['methods'].items()):
        py_name(name)
        if name.startswith('_') or hasattr(object, name):
            raise ValueError('reserved summary name')
        if (not isinstance(rule, dict)
                or set(rule) - ({'booleans'} if kind == 'density' else set()) !=
                    {'method', 'parameters', 'outputs', 'defaults'}
                or not isinstance(rule['method'], str) or rule['method'] not in group['specs']
                or not isinstance(rule['parameters'], dict) or not rule['parameters']
                or not isinstance(rule['outputs'], dict) or not rule['outputs']
                or not isinstance(rule['defaults'], dict)):
            raise ValueError('summary needs a target, parameter/output event roles and defaults')
        params, outputs = rule['parameters'], rule['outputs']
        if set(params) & set(outputs):
            raise ValueError('summary input and output roles must be disjoint')
        for arg, event in {**params, **outputs}.items():
            py_name(arg)
            if arg in ('self', 'out') or arg.startswith('_') or not isinstance(event, list):
                raise ValueError('invalid summary argument or event shape')
            if len(event) > 2:
                raise ValueError('summary inputs and outputs support up to two event axes')
            for dim in event:
                py_name(dim)
                if dim == 'nbatch':
                    raise ValueError('nbatch cannot be an event dimension')
        spec = group['specs'][rule['method']]
        shapes = {arg: ev+['nbatch'] for arg, ev in {**params, **outputs}.items()}
        definitions = {}
        for arg, event in params.items():
            for axis, dim in enumerate(event, 1):
                definitions.setdefault(dim, dict(argument=arg, axis=axis))
        first = next(iter(params))
        definitions['nbatch'] = dict(argument=first, axis=len(params[first])+1 if params[first] else None)
        if any(dim not in definitions for event in outputs.values() for dim in event):
            raise ValueError('output event dimensions must come from inputs')
        if (spec['shapes'] != shapes or spec['dimensions'] != list(definitions)
                or spec['definitions'] != definitions or spec['status'] != 'status'
                or set(spec['outputs']) != set(outputs) or set(spec['inputs']) != set(params)
                or set(spec['metadata']) != set(shapes) or spec['minimums'].get('nbatch') != 0
                or set(spec['minimums']) != set(definitions)):
            raise ValueError('summary dimensions, argument roles or shapes disagree with the protocol')
        integers = []
        for arg, shape in shapes.items():
            info = spec['metadata'][arg]
            if (info['rank'] != len(shape) or info['intent'] != ('in' if arg in params else 'out')
                    or info['category'] not in (('real', 'integer') if arg in params else ('real',))):
                raise ValueError('invalid summary argument rank, category or intent')
            if info['category'] == 'integer':
                integers.append(arg)
        if group['defaults'].get(rule['method']) or any(spec.get(key) for key in (
                'optional_arrays', 'dimension_defaults', 'dimension_sources', 'array_defaults',
                'output_dimensions', 'state_codecs', 'opaque_handles', 'length_choices',
                'logical_inputs', 'integer_limits', 'integer_sums', 'zero_based_indices',
                'synthetic_status', 'result_argument')):
            raise ValueError('summary protocol cannot combine with other conversion policies')
        booleans = rule.get('booleans', [])
        if (not isinstance(booleans, list) or any(not isinstance(a, str) for a in booleans)
                or len(set(booleans)) != len(booleans)
                or any(arg not in integers or params[arg] for arg in booleans)):
            raise ValueError('boolean event parameters must name scalar-event integer inputs')
        defaults = rule['defaults']
        if set(defaults)-set(params) or any(params[arg] for arg in defaults):
            raise ValueError('summary defaults must name scalar event parameters')
        for arg, value in defaults.items():
            if arg in booleans:
                if type(value) is not bool:
                    raise ValueError('boolean defaults must be bool')
                continue
            if (type(value) not in ((int,) if arg in integers else (int, float))
                    or not math.isfinite(value) or arg in integers and not -2147483648 <= value <= 2147483647):
                raise ValueError('summary defaults must match finite native parameter categories')
        signature = ['self', '*']+[arg+(f'={defaults[arg]!r}' if arg in defaults else '') for arg in params]+['out=None']
        lines += [f'    def {name}({", ".join(signature)}):',
            f'        """Evaluate independent {kind} values with batch axes leading and event axes last."""',
            f'        return self._event({name!r},',
            '                             {'+', '.join(f'{arg!r}: {arg}' for arg in params)+'}, out)', '']
        reviewed[name] = dict(rule, integers=integers, minimums=spec['minimums'])
    template = Path(__file__).with_name('python_summary_facades.py').read_text(encoding='utf-8')
    template = template.replace('# SPDX-License-Identifier: MIT\n',
        '# SPDX-License-Identifier: MIT\n# Generated by cabi_generator; do not edit.\n', 1)
    title = 'Summary' if kind == 'summary' else 'Density'
    return '\n'.join([template, f'class {title}Methods(_EventFacade):',
        f'    _{kind}_specs = '+pformat(reviewed, width=96).replace('\n', '\n    '),
        f'    _event_specs = _{kind}_specs', '', *lines])
