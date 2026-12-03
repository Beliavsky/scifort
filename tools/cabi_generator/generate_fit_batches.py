# SPDX-License-Identifier: MIT
"""Validate reviewed column-fit protocols and generate shaped public methods."""
from pathlib import Path
from pprint import pformat


def prepare(options, metadata, py_name):
    if (not isinstance(options, dict) or set(options) != {'group', 'methods'}
            or not isinstance(options['group'], str) or options['group'] not in metadata
            or not isinstance(options['methods'], dict) or not options['methods']):
        raise ValueError('fit_batches needs a reviewed group and nonempty method policy')
    group = metadata[options['group']]
    if group['reductions']:
        raise ValueError('batch fits cannot combine with reduction policies')
    reviewed, methods = {}, []
    for name, rule in sorted(options['methods'].items()):
        py_name(name)
        if name.startswith('_') or hasattr(object, name):
            raise ValueError('reserved batch fit method name')
        if (not isinstance(rule, dict) or set(rule)-{'integer_method'} != {'method','parameter_count','censored'}
                or type(rule['censored']) is not bool or not isinstance(rule['method'], str)
                or (rule['parameter_count'] is not None and
                    (type(rule['parameter_count']) is not int or not 1 <= rule['parameter_count'] <= 2147483647))):
            raise ValueError('batch fit needs method, censoring flag and explicit parameter count')
        for integer, target in enumerate([rule['method']]+([rule['integer_method']] if 'integer_method' in rule else [])):
            if not isinstance(target, str) or target not in group['specs'] or integer and rule['censored']:
                raise ValueError('batch fit target must be a reviewed compatible array procedure')
            spec = group['specs'][target]
            samples = dict(uncensored='nu',left='nl',right='nr',interval_lower='ni',interval_upper='ni') if rule['censored'] else dict(data='n')
            shapes = {key:[dim,'nbatch'] for key,dim in samples.items()}
            shapes.update(lower=['np'],upper=['np'],guess=['np','nbatch'],params=['np','nbatch'])
            outputs = ['nllf','iterations','evaluations','fit_status','success','adapter_status']
            shapes.update({key:['nbatch'] for key in outputs})
            dims = list(dict.fromkeys(samples.values()))+['np','nbatch']
            definitions = {dim:dict(argument=key,axis=1) for key,dim in samples.items() if key!='interval_upper'}
            definitions.update(np=dict(argument='lower',axis=None),
                               nbatch=dict(argument=next(iter(samples)),axis=2))
            if (spec['shapes'] != shapes or spec['dimensions'] != dims or spec['definitions'] != definitions
                    or spec['minimums'] != {d:int(d=='np') for d in dims}
                    or set(spec['outputs']) != {'params',*outputs} or spec['status']!='status'):
                raise ValueError('batch fit dimensions, roles or capacities disagree with the protocol')
            if any(spec.get(key) for key in ('optional_arrays','dimension_defaults','dimension_sources',
                    'zero_based_indices','array_defaults','state_codecs','opaque_handles','result_argument',
                    'synthetic_status','length_choices','integer_limits','integer_sums','output_dimensions','logical_inputs')):
                raise ValueError('batch fit protocol cannot combine with other conversion policies')
            all_args = set(shapes)|{'has_guess','max_iter','tolerance'}
            if set(spec['metadata']) != all_args or set(spec['inputs']) != all_args-{'params',*outputs}:
                raise ValueError('batch fit has missing or additional arguments')
            for arg, info in spec['metadata'].items():
                category = 'integer' if arg in outputs[1:]+['has_guess','max_iter'] or integer and arg=='data' else 'real'
                expected = dict(category=category,rank=len(shapes.get(arg, [])),
                                intent='out' if arg in {'params',*outputs} else 'in')
                if info != expected:
                    raise ValueError('batch fit argument categories/ranks/intents disagree with the protocol')
            defaults = group['defaults'].get(target, {})
            if set(defaults) != {'has_guess','max_iter','tolerance'} or defaults['has_guess']!=0:
                raise ValueError('batch fit requires explicit defaults for the shared controls')
            if integer and defaults != group['defaults'][rule['method']]:
                raise ValueError('integer partner defaults must match the real procedure')
        default = group['defaults'][rule['method']]
        first = 'uncensored=None' if rule['censored'] else 'data'
        signature = ['self',first,'*','lower','upper','guess=None',f"max_iter={default['max_iter']!r}",
                     f"tolerance={default['tolerance']!r}",'axis=0']
        if rule['censored']:signature += ['left=None','right=None','interval=None']
        reviewed[name] = rule
        methods += [f'    def {name}({", ".join(signature)}):',
            '        """Fit independent sample slices and return shaped per-slice diagnostics."""',
            f'        return self._fit_batch({name!r}, '+('uncensored' if rule['censored'] else 'data')+',',
            '                               lower, upper, guess, max_iter, tolerance, axis'+
            (', left, right, interval)' if rule['censored'] else ')'), '']
    template = Path(__file__).with_name('python_fit_batches.py').read_text(encoding='utf-8')
    template = template.replace('# SPDX-License-Identifier: MIT\n',
        '# SPDX-License-Identifier: MIT\n# Generated by cabi_generator; do not edit.\n',1)
    return '\n'.join([template,'class FitBatchMethods(_FitBatches):',
        '    _fit_batch_specs = '+pformat(reviewed,width=96).replace('\n','\n    '),'',*methods])
