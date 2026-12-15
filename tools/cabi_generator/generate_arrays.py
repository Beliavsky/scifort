# SPDX-License-Identifier: MIT
"""Generate Python array-procedure metadata from reviewed native/C contracts."""
import json
import math
from pprint import pformat

import generate
import generate_reductions
import python_array_cache


def prepare(policy, root, py_name, *, _cache_groups=False):
    # General helper callers may supply custom formatters. Preserve their
    # validation/execution behavior; caching is an internal canonical opt-in.
    if not _cache_groups or not isinstance(policy.get('array_groups', {}), dict):
        return _prepare(policy, root, py_name)
    lines, groups, protected, metadata = [], [], set(), {}
    for group, settings in sorted(policy.get('array_groups', {}).items()):
        subset = dict(groups=policy['groups'], array_groups={group: settings})
        part = python_array_cache.prepare(group, settings, policy['groups'], root,
                                         lambda: _prepare(subset, root, py_name))
        lines.extend(part[0]); groups.extend(part[1]); protected.update(part[2]); metadata.update(part[3])
    return lines, groups, protected, metadata


def _prepare(policy, root, py_name):
    options = policy.get('array_groups', {})
    if not isinstance(options, dict):
        raise ValueError('array_groups must be an object')
    lines, groups, protected, group_metadata = [], [], set(), {}
    for group, settings in sorted(options.items()):
        py_name(group)
        if group in policy['groups'] or group in {'api', 'library', 'distribution', 'path', 'arraygroup'}:
            raise ValueError(f'{group}: reserved or duplicate array group')
        if (not isinstance(settings, dict) or set(settings) -
                {'prefix', 'dimension_defaults', 'dimension_sources', 'zero_based_indices', 'output_dimensions', 'reductions', 'input_names'} !=
                {'manifests', 'defaults'}):
            raise ValueError('array groups need manifests and defaults')
        prefix = settings.get('prefix', '')
        if not isinstance(prefix, str):
            raise ValueError('array group prefix must be a string')
        paths, defaults = settings['manifests'], settings['defaults']
        if (not isinstance(paths, list) or not paths or not all(isinstance(p, str) for p in paths)
                or len(set(paths)) != len(paths) or not isinstance(defaults, dict)):
            raise ValueError('array manifests must be a unique nonempty list; defaults must be an object')
        dimension_defaults = settings.get('dimension_defaults', {})
        if not isinstance(dimension_defaults, dict):
            raise ValueError('dimension_defaults must map native procedures to dimension values')
        sources = settings.get('dimension_sources', {})
        indices = settings.get('zero_based_indices', {})
        output_dimensions = settings.get('output_dimensions', {})
        if not isinstance(output_dimensions, dict):
            raise ValueError('output_dimensions must map native procedures to dimension defaults')
        if not isinstance(sources, dict) or not isinstance(indices, dict):
            raise ValueError('dimension_sources and zero_based_indices must map native procedures')
        used_sources, used_indices = set(), set()
        used_output_dimensions = set()
        input_names=settings.get('input_names',{})
        if not isinstance(input_names,dict):raise ValueError('input_names must map native procedures to input aliases')
        used_input_names=set()
        specs, methods, used_defaults, used_dimension_defaults = {}, [], set(), set()
        for path in paths:
            manifest = (root/path).resolve()
            config = json.loads(manifest.read_text(encoding='utf-8'))
            generate.generate(config, root)
            source = (root/config['source']).resolve()
            protected.update({manifest, source, *((root/p).resolve() for p in config['outputs'].values())})
            protected.update(generate.explicit_arrays.opaque_releases.protected_paths(config,root))
            api = generate.public_api(source, config['module'], specifics=config.get('generic_specifics'),
                                      omit_internal_implementations=config.get('omit_internal_implementations'))
            entries = generate.explicit_arrays.prepare(config, api, generate.identifier,
                                                       source.read_text(encoding='utf-8').splitlines(), root=root)
            entries += generate.constant_exports.prepare(config,api,generate.identifier,source)
            if not entries:
                raise ValueError('array manifests need selected subroutines')
            for entry in entries:
                native_name = entry['name']
                if not native_name.startswith(prefix):
                    raise ValueError('array method must start with its configured prefix')
                name = py_name(native_name[len(prefix):])
                if name in specs or name in {'self', 'out'} or hasattr(object, name):
                    raise ValueError(f'duplicate or reserved array method: {name}')
                contract = entry.get('shape_contract')
                if not contract:
                    raise ValueError(f'{name}: Python arrays require a reviewed structured shape contract')
                status = entry['policy']['status_argument']
                metadata = entry['metadata']
                optional_arrays = entry.get('optional_arrays', {})
                optional_scalars = entry.get('optional_scalars',{})
                flags = set(optional_arrays.values()) | set(optional_scalars.values())
                contexts = {r['context'] for r in entry.get('callbacks', {}).values()}
                inputs = [a for a in entry['args'] if a != status and a not in flags | contexts
                          and (metadata[a]['intent'] == 'in' or metadata[a]['category'] in ('state', 'handle')
                               and metadata[a]['intent'] == 'inout')]
                # State is explicit/required even when it follows native optional inputs.
                inputs = ([a for a in inputs if metadata[a]['category'] == 'state'] +
                          [a for a in inputs if metadata[a]['category'] != 'state'])
                outputs = [a for a in entry['args'] if a != status and metadata[a]['intent'] == 'out']
                if set(inputs + outputs + [status]) | flags | contexts != set(entry['args']):
                    raise ValueError('Python array adapters do not yet support native intent(inout)')
                aliases=input_names.get(native_name,{})
                if native_name in input_names:used_input_names.add(native_name)
                if (not isinstance(aliases,dict) or native_name in input_names and not aliases
                        or set(aliases)-set(inputs)):
                    raise ValueError('input_names requires a nonempty mapping of native inputs')
                public_inputs={arg:aliases.get(arg,arg) for arg in inputs}
                for arg in entry['args']:
                    public=public_inputs.get(arg,arg)
                    py_name(public)
                    if public in {'self', 'out'}:
                        raise ValueError(f'{arg}: reserved Python argument')
                if len(set(public_inputs.values()))!=len(public_inputs):
                    raise ValueError('Python input aliases must be distinct')
                output_sizes = output_dimensions.get(native_name, {})
                if native_name in output_dimensions:
                    used_output_dimensions.add(native_name)
                if not isinstance(output_sizes, dict) or (native_name in output_dimensions and not output_sizes):
                    raise ValueError('output dimensions need a nonempty dimension/default object')
                if set(output_sizes) & set(entry.get('dimension_inputs', {})):
                    raise ValueError('derived dimensions cannot also have explicit dimension defaults')
                for dim, value in output_sizes.items():
                    py_name(dim)
                    if dim in {'self', 'out'}:
                        raise ValueError('output dimension name conflicts with a Python parameter')
                    definition = contract['definitions'].get(dim, {})
                    if (definition.get('argument') not in outputs or dim in entry['args']
                            or type(value) is not int or not entry['dimensions'][dim] <= value <= 2147483647):
                        raise ValueError('output dimension must be defined by an output array and have a valid default')
                if set(public_inputs.values()) & set(output_sizes):
                    raise ValueError('Python input aliases must not shadow output dimensions')
                for dim, definition in contract['definitions'].items():
                    if dim in entry.get('fixed_dimensions',{}):continue
                    if dim in output_sizes:
                        continue
                    if dim in entry.get('dimension_inputs', {}):
                        continue
                    fallback=dimension_defaults.get(native_name,{})
                    has_fallback=isinstance(fallback,dict) and dim in fallback
                    if (definition['argument'] not in inputs
                            or definition['argument'] in optional_arrays and not has_fallback):
                        raise ValueError(f'{name}: dimension {dim} must be determined by an input array')
                values = defaults.get(native_name, {})
                if native_name in defaults:
                    used_defaults.add(native_name)
                if not isinstance(values, dict) or set(values) - set(inputs):
                    raise ValueError(f'{name}: defaults must name scalar inputs')
                for arg, value in values.items():
                    if arg in optional_scalars:
                        raise ValueError('presence-controlled scalars use None, not configured defaults')
                    if arg in entry.get('character_inputs',{}):
                        choices=entry['character_inputs'][arg]
                        if ((isinstance(value,str) and value in choices)
                                or type(value) is int and value in choices.values()):
                            continue
                        raise ValueError('character enum defaults must name a reviewed literal or integer value')
                    if metadata[arg]['category'] in ('state', 'handle', 'callback', 'callback_context'):
                        raise ValueError('state/handle/callback arguments cannot have defaults')
                    if arg in optional_arrays:
                        raise ValueError('presence-controlled arrays use None, not configured fills/defaults')
                    info = metadata[arg]
                    if info['rank']:
                        fill = value.get('fill') if isinstance(value, dict) else None
                        shape = entry['policy']['shapes'][arg]
                        if (not info.get('optional') or not isinstance(value, dict) or set(value) != {'fill'}
                                or not (fill == 'zeros' or (fill == 'identity' and len(shape) == 2
                                                           and shape[0] == shape[1]))):
                            raise ValueError(f'{name}: array defaults need an optional array and zeros or square identity fill')
                        continue
                    valid = (type(value) is bool if info['category'] == 'logical' else
                             type(value) is int and -2147483648 <= value <= 2147483647
                             if info['category'] == 'integer' else
                             type(value) in (int, float) and math.isfinite(value))
                    if not valid:
                        raise ValueError(f'{name}: defaults must match scalar input types')
                parameters, seen_default, keyword_only = [], False, False
                for arg in inputs:
                    public=public_inputs[arg]
                    if arg in optional_arrays or arg in optional_scalars or metadata[arg].get('nullable'):
                        parameters.append(f'{public}=None')
                        seen_default = True
                    elif arg in values:
                        default = None if metadata[arg]['rank'] else values[arg]
                        parameters.append(f'{public}={default!r}')
                        seen_default = True
                    else:
                        if seen_default and not keyword_only:
                            # Fortran permits required inputs after optional inputs.
                            # Keep native/C ordering and make the remaining Python
                            # parameters keyword-only instead of inventing defaults.
                            parameters.append('*')
                            keyword_only = True
                        parameters.append(public)
                spec = dict(symbol=entry['policy']['symbol'], arguments=entry['args'], status=status,
                            metadata=metadata, inputs=inputs, outputs=outputs,
                            dimensions=list(entry['dimensions']), shapes=entry['policy']['shapes'],
                            definitions=contract['definitions'], minimums=contract['minimums'],
                            logical_inputs=entry['policy'].get('logical_inputs', {}))
                if optional_arrays:
                    spec['optional_arrays'] = optional_arrays
                if entry.get('fixed_dimensions'):
                    spec['fixed_dimensions']=entry['fixed_dimensions']
                if entry.get('dimension_maxima'):
                    spec['dimension_maxima']=entry['dimension_maxima']
                if entry.get('optional_outputs'):
                    spec['optional_outputs'] = entry['optional_outputs']
                if entry['policy'].get('logical_outputs'):
                    spec['logical_outputs']=entry['policy']['logical_outputs']
                if entry.get('text_inputs'):spec['text_inputs']=entry['text_inputs']
                if entry.get('character_inputs'):
                    spec['character_inputs'] = entry['character_inputs']
                if optional_scalars:
                    spec['optional_scalars'] = optional_scalars
                if entry.get('state_codecs'):
                    spec['state_codecs'] = entry['state_codecs']
                if entry.get('callbacks'):
                    spec['callbacks'] = entry['callbacks']
                if entry.get('opaque_handles'):
                    spec['opaque_handles'] = entry['opaque_handles']
                if entry.get('borrowed_handle_arrays'):
                    spec['borrowed_handle_arrays']=entry['borrowed_handle_arrays']
                if entry.get('dimension_inputs'):
                    spec['dimension_inputs'] = entry['dimension_inputs']
                if entry.get('allocatable_outputs'):
                    spec['allocatable_outputs'] = entry['allocatable_outputs']
                    spec['output_error_status'] = entry['policy']['output_error_status']
                if output_sizes:
                    spec['output_dimensions'] = output_sizes
                array_defaults = {a: v['fill'] for a, v in values.items() if metadata[a]['rank']}
                if array_defaults:
                    spec['array_defaults'] = array_defaults
                fallback = dimension_defaults.get(native_name, {})
                if native_name in dimension_defaults:
                    used_dimension_defaults.add(native_name)
                expected_fallback = {dim for dim, definition in contract['definitions'].items()
                                     if definition['argument'] in array_defaults or (
                                         definition['argument'] in optional_arrays
                                         and dim not in entry.get('fixed_dimensions',{})
                                         and dim not in entry.get('dimension_inputs',{})
                                         and dim not in output_sizes)}
                if (not isinstance(fallback, dict) or set(fallback) != expected_fallback
                        or any(type(value) is not int or not contract['minimums'][dim] <= value <= 2147483647
                               for dim, value in fallback.items())):
                    raise ValueError('dimension defaults must cover exactly defaulted dimension sources with valid C extents')
                if fallback:
                    spec['dimension_defaults'] = fallback
                if native_name in sources:
                    used_sources.add(native_name)
                    rules = sources[native_name]
                    if not isinstance(rules, dict) or not rules or set(rules) - set(fallback):
                        raise ValueError('dimension sources need dimensions with explicit fallbacks')
                    for dim, candidates in rules.items():
                        if (not isinstance(candidates, list) or len(candidates) < 2
                                or candidates[0] != contract['definitions'][dim]):
                            raise ValueError('ordered dimension sources must begin with the declared source')
                        seen = []
                        for candidate in candidates:
                            if not isinstance(candidate, dict) or set(candidate) != {'argument', 'axis'}:
                                raise ValueError('dimension sources need argument/axis objects')
                            arg, axis = candidate['argument'], candidate['axis']
                            info = metadata.get(arg, {}) if isinstance(arg, str) else {}
                            rank = info.get('rank', 0)
                            if (not isinstance(arg, str) or arg not in array_defaults
                                    or not rank or candidate in seen
                                    or not (axis is None and rank == 1 or
                                            type(axis) is int and 1 <= axis <= rank)
                                    or entry['policy']['shapes'][arg][(axis or 1)-1] != dim):
                                raise ValueError('dimension source must be a distinct matching optional array axis')
                            seen.append(candidate)
                    spec['dimension_sources'] = rules
                if native_name in indices:
                    used_indices.add(native_name)
                    rules = indices[native_name]
                    if not isinstance(rules, dict) or not rules:
                        raise ValueError('zero_based_indices needs input-array/dimension mappings')
                    for arg, dim in rules.items():
                        info = metadata.get(arg, {})
                        if (arg not in inputs or info.get('category') != 'integer'
                                or info.get('rank') not in (1, 2) or not isinstance(dim, str)
                                or dim not in entry['dimensions'] or arg in values):
                            raise ValueError('zero-based indices need required rank-one/two integer inputs and a bound dimension')
                        if any(arg in entry['policy'].get(key, {}) for key in ('integer_limits', 'integer_sums')):
                            raise ValueError('zero-based indices cannot combine with native integer guards')
                    spec['zero_based_indices'] = rules
                if 'result_argument' in entry:
                    spec['result_argument'] = entry['result_argument']
                if entry.get('synthetic_status'):
                    spec['synthetic_status'] = True
                if entry.get('length_choices'):
                    spec['length_choices'] = entry['length_choices']
                for key in ('integer_limits', 'integer_sums'):
                    if entry['policy'].get(key):
                        spec[key] = entry['policy'][key]
                specs[name] = spec
                if aliases:spec['input_names']=aliases
                actuals = ', '.join([*(f'{a!r}: {public_inputs[a]}' for a in inputs),
                                     *(f'{d!r}: {d}' for d in output_sizes)])
                function_result = 'result_argument' in entry
                scalar_result = function_result and not metadata[entry['result_argument']]['rank']
                complex_scalar_result=scalar_result and metadata[entry['result_argument']]['category']=='complex'
                keywords = [f'{d}={v}' for d, v in output_sizes.items()]
                if not scalar_result or complex_scalar_result:
                    keywords.append('out=None')
                tail = ([*keywords] if keyword_only else ['*', *keywords]) if keywords else []
                signature = ', '.join(['self', *parameters] + tail)
                doc = ('Return the native complex scalar; optionally use a zero-dimensional out buffer.' if complex_scalar_result else
                       'Return the native scalar value.' if scalar_result else
                       'Return the native array result; optionally use caller-owned out.' if function_result else
                       'Return ArrayResult; allocated-result buffers are preserved on failure.' if entry.get('allocatable_outputs') else
                       'Return ArrayResult(call status, outputs); native NaN/infinity is retained.' if entry.get('synthetic_status') else
                       'Return ArrayResult(status, outputs); retain native failure outputs.')
                output = 'None' if scalar_result and not complex_scalar_result else 'out'
                methods += [f'    def {name}({signature}):',
                            f'        """{doc}"""',
                            f'        return self._invoke({name!r}, {{{actuals}}}, {output})', '']
        if set(dimension_defaults) != used_dimension_defaults:
            raise ValueError('unused dimension defaults')
        if set(sources) != used_sources or set(indices) != used_indices:
            raise ValueError('unused dimension sources or zero-based index policies')
        if set(output_dimensions) != used_output_dimensions:
            raise ValueError('unused output dimension policies')
        if set(input_names)!=used_input_names:raise ValueError('unused input_names policies')
        if set(defaults) != used_defaults:
            raise ValueError('unused array method defaults')
        reduction_specs, reduction_methods = generate_reductions.prepare(
            settings.get('reductions', {}), specs, defaults, prefix, py_name)
        group_metadata[group] = dict(specs=specs, reductions=reduction_specs,
            defaults={name[len(prefix):]: values for name, values in defaults.items()})
        cls = group.capitalize()
        base = 'ReductionGroup' if reduction_specs else 'ArrayGroup'
        lines += [f'class {cls}({base}):',
                  '    _specs = ' + pformat(specs, width=96).replace('\n', '\n    '), '']
        if reduction_specs:
            lines += ['    _reduction_specs = ' + pformat(reduction_specs, width=96).replace('\n', '\n    '), '']
        lines += [*methods, *reduction_methods]
        groups.append((group, cls))
    return lines, groups, protected, group_metadata
