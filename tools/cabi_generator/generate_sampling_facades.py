# SPDX-License-Identifier: MIT
"""Validate reviewed per-draw array protocols and emit shaped sampling facades."""
import math
import keyword
from pathlib import Path
from pprint import pformat


def prepare(options, metadata, py_name):
    if (not isinstance(options, dict) or set(options) != {'group', 'methods'}
            or not isinstance(options['group'], str) or options['group'] not in metadata
            or not isinstance(options['methods'], dict) or not options['methods']):
        raise ValueError('sampling_facades requires a reviewed group and methods')
    group = metadata[options['group']]
    if group['reductions']:
        raise ValueError('sampling facades cannot combine with reductions')
    methods, reviewed = [], {}
    for name, rule in sorted(options['methods'].items()):
        py_name(name)
        if name.startswith('_') or hasattr(object, name):
            raise ValueError('reserved sampling facade name')
        if (not isinstance(rule, dict) or set(rule) != {'method', 'parameters', 'defaults', 'probabilities'}
                or not isinstance(rule['method'], str) or rule['method'] not in group['specs']
                or not isinstance(rule['parameters'], dict) or not rule['parameters']
                or not isinstance(rule['defaults'], dict)):
            raise ValueError('sampling method needs a target, parameter aliases, defaults and probability role')
        spec = group['specs'][rule['method']]
        aliases = rule['parameters']
        for alias, native in aliases.items():
            if not isinstance(alias, str) or not alias.isascii() or not alias.isidentifier() or keyword.iskeyword(alias):
                raise ValueError("invalid public sampling parameter name")
            if alias in ('self', 'state', 'size', 'out') or not isinstance(native, str):
                raise ValueError('invalid sampling parameter alias')
        params = set(aliases.values())
        probability = rule['probabilities']
        if len(params) != len(aliases) or 'loc' not in params or probability is not None and probability not in params:
            raise ValueError('sampling roles must be distinct reviewed parameters including loc')
        if probability == 'loc':
            raise ValueError('location cannot be the probability matrix')
        shapes = dict(samples=['n_samples'], **{arg: ['n_prob', 'n_samples'] if arg == probability else ['n_samples'] for arg in params})
        definitions = dict(n_samples=dict(argument='loc', axis=None))
        if probability:
            definitions['n_prob'] = dict(argument=probability, axis=1)
        dims = ['n_samples']+(['n_prob'] if probability else [])
        expected = {arg: dict(category='real', rank=len(shape), intent='out' if arg == 'samples' else 'in')
                    for arg, shape in shapes.items()}
        expected['state'] = dict(category='state', rank=0, intent='inout')
        if (spec['shapes'] != shapes or spec['metadata'] != expected or spec['status'] != 'status'
                or spec['dimensions'] != dims or spec['definitions'] != definitions
                or spec['minimums'] != {dim: 0 for dim in dims} or spec['outputs'] != ['samples']
                or set(spec['inputs']) != params | {'state'}):
            raise ValueError('sampling declarations disagree with the per-draw protocol')
        codecs = spec.get('state_codecs', {})
        if set(codecs) != {'state'} or type(codecs['state'].get('length')) is not int or codecs['state']['length'] < 1:
            raise ValueError('sampling requires one explicit reviewed state codec')
        if group['defaults'].get(rule['method']) or any(spec.get(key) for key in (
                'optional_arrays', 'dimension_defaults', 'dimension_sources', 'array_defaults',
                'output_dimensions', 'length_choices', 'logical_inputs', 'integer_limits', 'integer_sums',
                'zero_based_indices', 'opaque_handles', 'synthetic_status', 'result_argument')):
            raise ValueError('sampling protocol cannot combine with other conversion policies')
        defaults = rule['defaults']
        if set(defaults)-set(aliases) or any(type(v) not in (int, float) or not math.isfinite(v) for v in defaults.values()):
            raise ValueError('sampling defaults must be finite real parameter values')
        signature = ['self', 'state', 'size=None', '*']
        signature += [alias+(f'={defaults[alias]!r}' if alias in defaults else '') for alias in aliases]
        signature += ['out=None']
        actuals = ', '.join(f'{native!r}: {alias}' for alias, native in aliases.items())
        methods += [f'    def {name}({", ".join(signature)}):',
            '        """Draw with broadcast parameters and explicit state, visiting output in Fortran order."""',
            f'        return self._sample_nd({name!r}, state, size,', f'                               {{{actuals}}}, out)', '']
        reviewed[name] = rule
    template = Path(__file__).with_name('python_sampling_facades.py').read_text(encoding='utf-8')
    template = template.replace('# SPDX-License-Identifier: MIT\n',
        '# SPDX-License-Identifier: MIT\n# Generated by cabi_generator; do not edit.\n', 1)
    return '\n'.join([template, 'class SamplingNDMethods(_SamplingND):',
        '    _sampling_nd_specs = '+pformat(reviewed, width=96).replace('\n', '\n    '), '', *methods])
