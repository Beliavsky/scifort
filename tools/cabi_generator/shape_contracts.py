# SPDX-License-Identifier: MIT
"""Small, non-executing shape-contract prototype for explicit-array adapters."""
import re
import json
import entry_docs


def dimension_input_expression(rule):
    """Format a validated affine extent without evaluating policy text."""
    if isinstance(rule, str):
        return rule
    argument = rule['argument']
    multiplier = rule.get('multiplier', 1)
    expression = f'{multiplier}*{argument}' if multiplier != 1 else argument
    return expression + (f"+{rule['offset']}" if rule['offset'] else '')


def length_choices(policy, dimensions):
    """Validate finite choices of another dimension minus a nonnegative offset."""
    choices = policy.get('length_choices', {})
    if not isinstance(choices, dict):
        raise ValueError('length_choices must be an object')
    for dim, rule in choices.items():
        if (dim not in dimensions or not isinstance(rule, dict)
                or set(rule) != {'dimension', 'offsets'} or rule['dimension'] not in dimensions
                or rule['dimension'] == dim):
            raise ValueError('length choices must relate two distinct declared dimensions')
        offsets = rule['offsets']
        if (not isinstance(offsets, list) or not offsets
                or any(type(v) is not int or not -2147483647 <= v <= 0 for v in offsets)
                or len(set(offsets)) != len(offsets)):
            raise ValueError('length choice offsets must be distinct nonpositive C int values')
    return choices


def choice_text(rule):
    return ','.join(rule['dimension'] + (str(v) if v else '') for v in rule['offsets'])


def prepare(node, source_lines, entry):
    """Validate source annotations against an explicitly reviewed wrapper policy."""
    name, policy = entry['name'], entry['policy']
    definitions, minimums, conditions, choices = {}, {}, [], {}
    # Only the procedure's initial documentation block is eligible for directives.
    for line in source_lines[node.content[0].item.span[1]:]:
        text = line.strip()
        if text and not text.startswith('!'):
            break
        if not text.startswith('!! @'):
            continue
        text = text[3:].strip()
        match = re.fullmatch(r'@dimension\s+(\w+)\s*=\s*size\(\s*(\w+)\s*(?:,\s*([1-9]|1[0-5]))?\s*\)',
                             text, re.I)
        if match:
            dim, arg = match[1].lower(), match[2].lower()
            axis = int(match[3]) if match[3] else None
            if dim in definitions or dim not in entry['dimensions']:
                raise ValueError(f'{name}: duplicate or unknown dimension {dim}')
            rank = entry['metadata'].get(arg, {}).get('rank', 0)
            if not rank or (axis is None and rank != 1) or (axis and axis > rank):
                raise ValueError(f'{name}: dimension definition must reference a valid array axis')
            if policy['shapes'][arg][(axis or 1)-1] != dim:
                raise ValueError(f'{name}: dimension definition disagrees with array shape for {arg}')
            definitions[dim] = dict(argument=arg, axis=axis)
            continue
        match = re.fullmatch(r'@dimension\s+(\w+)\s*=\s*(\w+)',text,re.I)
        if match:
            dim,arg=match[1].lower(),match[2].lower()
            info=entry['metadata'].get(arg,{})
            alias=entry.get('dimension_inputs',{}).get(dim)
            if (dim in definitions or dim not in entry['dimensions']
                    or alias is None or dimension_input_expression(alias)!=arg
                    or info.get('category')!='integer' or info.get('rank')!=0
                    or info.get('intent')!='in' or info.get('optional')):
                raise ValueError(f'{name}: scalar dimension needs its required integer dimension_inputs alias')
            definitions[dim]=dict(argument=arg,axis=None,scalar=True)
            continue
        match = re.fullmatch(r'@require\s+(\w+)\s*>=\s*(0|[1-9][0-9]*)', text, re.I)
        if match:
            dim, minimum = match[1].lower(), int(match[2])
            if dim in minimums or dim not in entry['dimensions']:
                raise ValueError(f'{name}: duplicate or unknown minimum dimension {dim}')
            if minimum != entry['dimensions'][dim]:
                raise ValueError(f'{name}: minimum for {dim} disagrees with wrapper policy')
            minimums[dim] = minimum
            continue
        match = re.fullmatch(r'@require\s+(\w+)\s+in\s*\(([^)]+)\)', text, re.I)
        if match:
            dim = match[1].lower()
            terms = [re.fullmatch(r'([a-z]\w*)(?:\s*-\s*([1-9][0-9]*))?', t.strip(), re.I)
                     for t in match[2].split(',')]
            if dim in choices or not all(terms) or len({t[1].lower() for t in terms}) != 1:
                raise ValueError(f'{name}: unsupported or repeated dimension choices')
            rule = dict(dimension=terms[0][1].lower(), offsets=[-int(t[2] or 0) for t in terms])
            length_choices(dict(length_choices={dim:rule}), entry['dimensions'])
            choices[dim] = rule
            continue
        match = re.fullmatch(r'@when\s+(\w+)\s*==\s*(0|[1-9][0-9]*)\s*:\s*(.+)', text, re.I)
        if match:
            dim, value, description = match[1].lower(), int(match[2]), match[3].strip()
            if dim not in entry['dimensions'] or value < entry['dimensions'][dim]:
                raise ValueError(f'{name}: conditional note must reference an allowed dimension value')
            if not description.isascii() or any(c in description for c in '|`<>'):
                raise ValueError(f'{name}: conditional note must be plain ASCII text')
            record = dict(dimension=dim, value=value, description=description)
            if record in conditions:
                raise ValueError(f'{name}: repeated conditional note')
            conditions.append(record)
            continue
        raise ValueError(f'{name}: unsupported shape-contract annotation: {text}')
    expected = set(entry['dimensions'])
    if set(definitions) != expected or set(minimums) != expected:
        raise ValueError(f'{name}: shape contract needs one definition and minimum for every dimension')
    if entry['documentation_review']:
        raise ValueError(f'{name}: shape contract requires matching trailing shape comments')
    if choices != entry.get('length_choices', {}):
        raise ValueError(f'{name}: source length choices disagree with wrapper policy')
    contract = dict(schema_version=1, definitions=definitions, minimums=minimums, conditions=conditions)
    if choices:
        contract['length_choices'] = choices
    return contract


def markdown(config, entries):
    lines = ['# Native shape contracts', '', '<!-- Generated by cabi_generator; do not edit. -->', '',
             f"Source: `{config['source']}`; module: `{config['module']}`.", '',
             'These declared contracts are checked against reviewed C adapter policies.',
             'They do not prove that the numerical implementation obeys the contract.', '']
    for entry in entries:
        docs = entry_docs.merged(config, entry['policy'])
        specific = config.get('generic_specifics', {}).get(entry['name'])
        if specific:
            lines += [f"Public generic `{entry['name']}`: reviewed specific `{specific}`.", '']
        contract = entry.get('shape_contract')
        if not contract:
            continue
        lines += [f"## {entry['name']}", '', entry['policy']['description'], '']
        if entry.get('native_constant'):
            lines += ['Public scalar PARAMETER; this getter reads the compiled native value.',
                      'Initializers are not evaluated or copied into Python by the generator.', '']
        elif entry['policy'].get('scalar_only'):
            lines += ['Scalar native arguments; no array shape constraints.', '']
        else:
            lines += ['| Dimension | Definition | Minimum |', '| --- | --- | ---: |']
        for dim in entry['dimensions']:
            definition = contract['definitions'][dim]
            axis = f",{definition['axis']}" if definition['axis'] else ''
            expression=(definition['argument'] if definition.get('scalar') else
                        f"size({definition['argument']}{axis})")
            lines.append(f"| `{dim}` | `{expression}` | {contract['minimums'][dim]} |")
        if entry['policy']['shapes']:
            lines += ['', '| Argument | Declared shape | Required shape | Meaning |',
                      '| --- | --- | --- | --- |']
        for arg in entry['args']:
            if arg not in entry['policy']['shapes']:
                continue
            rank = entry['metadata'][arg]['rank']
            required = ','.join(entry['policy']['shapes'][arg])
            declared = ','.join(entry['result_extents'] if arg == entry.get('result_argument')
                                and 'result_extents' in entry else [':']*rank)
            meaning = docs[arg].replace('|', r'\|')
            lines.append(f"| `{arg}` | `({declared})` | `({required})` | {meaning} |")
        lines.append('')
        for arg, info in entry['metadata'].items():
            if info.get('category') == 'complex':
                extents = ','.join(entry['policy']['shapes'][arg]) if info['rank'] else ''
                lines += [f'`{arg}` is native complex; C uses double pairs (real, imaginary),',
                          f"with physical Fortran shape `({'2,'+extents if info['rank'] else '2'})`."]
                if info['intent'] == 'out':
                    lines += ['The adapter publishes this buffer only on status 0; errors preserve it.']
                lines.append('')
        if entry.get('allocatable_outputs'):
            lines += ['Native allocatable results remain inside Fortran. Caller buffers are published',
                      'only after native success and validation of every allocated result shape.',
                      f"Missing/wrong-sized results return status {entry['policy']['output_error_status']}.", '']
        for dim, rule in entry.get('dimension_inputs', {}).items():
            arg = rule if isinstance(rule, str) else rule['argument']
            offset = 0 if isinstance(rule, str) else rule['offset']
            expression = dimension_input_expression(rule)
            lines += [f'Required exact extent: `{dim} == {expression}`; checked before native execution.', '']
        for arg, codec in entry.get('state_codecs', {}).items():
            lines += [f"`{arg}` is native `type({codec['type']})`; C uses caller-owned `int64_t[{codec['length']}]`.",
                      f"Invalid serialized state returns status {codec['invalid_status']} without native execution.", '']
        for arg, handle in entry.get('opaque_handles', {}).items():
            lines += [f"`{arg}` is an opaque `{handle['type']}` handle, transported as `void *` input",
                      'or a `void **` output/inout slot. No descriptor or object layout crosses the ABI.',
                      f"Release ownership using `{handle['release_symbol']}`; copied aliases become invalid.", '']
        for arg,handle in entry.get('borrowed_handle_arrays',{}).items():
            lines += [f"`{arg}` borrows a rank-one array of `{handle['type']}` handles as `void *const *`.",
                      'Repeated entries are permitted. Keep all objects alive; no ownership is transferred.',
                      'Python freezes the list and locks all distinct owners through native execution.', '']
        for arg,rule in entry.get('text_inputs',{}).items():
            lines += [f"`{arg}` is printable ASCII in an explicit-length `const char *` buffer.",
                      f"Permitted length: {rule['minimum_length']}..{rule['maximum_length']} bytes; exclude any NUL terminator.",
                      'Python accepts str/bytes/bytearray and keeps the encoded bytes alive through the call.', '']
        if entry.get('synthetic_status'):
            lines += ['The adapter appends a call-level status; the native subroutine has no status argument.',
                      'Status 0 retains native numerical NaN/infinity; invalid extents preserve outputs.', '']
        for arg, codec in entry.get('state_codecs', {}).items():
            if codec.get('promote_optional'):
                lines += [f'`{arg}` is optional natively but required and present through this C ABI.', '']
        if entry.get('optional_arrays'):
            for arg, flag in entry['optional_arrays'].items():
                lines += [f'`{arg}` is optional natively: C flag `{flag}` is 0 absent or 1 present.',
                          'The C buffer remains required/full-sized when absent, but its values are ignored.', '']
        for arg,extents in entry.get('explicit_input_shapes',{}).items():
            lines += [f'`{arg}` has native literal explicit shape `{tuple(extents)}`.',
                      'Matching C extents are checked before native execution; no redundant shape comment is required.', '']
        for arg in entry.get('required_optional_outputs',[]):
            success_only=not entry['policy'].get('logical_outputs',{}).get(arg,{}).get('publish_on_error',True)
            lines += [f'`{arg}` is optional natively but always required/present through C.',
                      ('Publication requires status 0; native failure preserves the caller buffer.' if success_only else
                       'Ordinary adapter publication rules apply, including native scalar failure metadata.'), '']
        for arg,mapping in entry['policy'].get('logical_outputs',{}).items():
            lines += [f"`{arg}` is a C int logical output: false={mapping['false']}, true={mapping['true']}.",
                      ('Python returns a NumPy boolean array; C buffers contain mapped integers.'
                       if entry['metadata'][arg]['rank'] else 'Python returns bool;')+
                      ' presence-controlled absence or failure returns None.',
                      ('Publication requires status 0; native failure preserves the caller buffer.'
                       if not mapping.get('publish_on_error',True) else
                       'Required/promoted logical outputs retain native failure metadata.'), '']
        for arg, flag in entry.get('optional_outputs',{}).items():
            lines += [f'`{arg}` is optional natively: C flag `{flag}` is 0 absent or 1 present.',
                      'Its buffer remains valid/full-sized when absent; absence and native failure leave it unchanged.',
                      'The Python result is None when absent. Publication requires native status 0.', '']
        for arg,choices in entry.get('character_inputs',{}).items():
            lines += [f'`{arg}` uses an integer enum selecting a native character literal:', '']
            for text,value in choices.items():
                literal=json.dumps(text,ensure_ascii=True)
                fence='`'*(max([len(m) for m in re.findall(r'`+',literal)]+[0])+1)
                lines.append(f'- `{value}`: {fence}{literal}{fence}')
            lines += ['', 'Unknown enums fail before native execution; no C character storage is exposed.', '']
        for arg,flag in entry.get('optional_scalars',{}).items():
            lines += [f'`{arg}` is an optional native scalar: C flag `{flag}` is 0 absent or 1 present.',
                      ('The C double-pair buffer is ignored when absent. Python None preserves native defaults.'
                       if entry['metadata'][arg]['category']=='complex' else
                       'The by-value C input is ignored when absent. Python None preserves native defaults.'), '']
        if entry.get('result_extents'):
            lines += [f"`{entry['result_argument']}` is the adapter output for the native array-valued result.", '']
        for dim, rule in contract.get('length_choices', {}).items():
            lines += [f"Required length choice: `{dim} in ({choice_text(rule)})`.", '']
        for arg, bounds in entry['policy'].get('integer_limits', {}).items():
            lines += [f"Adapter integer bounds: `{bounds['minimum']} <= {arg} <= {bounds['maximum']}`.", '']
        for arg, ceiling in entry['policy'].get('integer_sums', {}).items():
            lines += [f"Adapter widened sum bound: `sum(abs({arg})) <= {ceiling}`.", '']
        for note in contract['conditions']:
            lines += [f"When `{note['dimension']} == {note['value']}`: {note['description']}", '']
    return '\n'.join(lines).rstrip()+'\n'
