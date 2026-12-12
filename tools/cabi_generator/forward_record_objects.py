# SPDX-License-Identifier: MIT
"""Reviewed owning fields of native result records; descriptors remain in Fortran."""
import re
import discover
import generate
import forward_owned_results


def prepare(rules, components, provider, tree, config, root, types, objects, reserved):
    if not isinstance(rules, dict) or not rules or set(rules)-set(components):
        raise ValueError('owned_fields must review existing record components')
    output = dict(arguments=[], checks=[], copies=[])
    handles = list(objects['actuals'])
    imports = discover.imports(provider)
    status = config['status_argument']
    for field, rule in rules.items():
        if (not isinstance(rule, dict) or set(rule) != {'argument', 'type', 'completion'}
                or not isinstance(rule['type'], str) or rule['type'] not in types):
            raise ValueError('owned record field requires argument/type/completion')
        name = generate.identifier(rule['argument'])
        if name in reserved or name.startswith('fb_'):
            raise ValueError('owned record destinations must have unique nonreserved names')
        reserved.add(name)
        info = components[field]
        match = re.fullmatch(r'type\s*\(\s*([a-z][a-z0-9_]*)\s*\)', info['type'])
        label = rule['type']; spec = types[label]; policy = spec['policy']
        if not match or info['rank'] or info['attributes']:
            raise ValueError('owned record field must be an ordinary scalar native value')
        if imports.get(match[1], (str(provider.content[0].items[1]).lower(), match[1])) != (policy['module'], policy['type']):
            raise ValueError('owned record field identity disagrees with its reviewed provider')
        pointer = generate.identifier('fb_record_destination_'+field)
        value = generate.identifier('fb_record_value_'+field)
        allocation = generate.identifier('fb_record_allocation_'+field)
        member = 'fb_result%'+field
        output['checks'] += forward_owned_results.completion_lines(
            rule['completion'], label, tree, config, root, types, actual=member)
        output['checks'].append('        if ('+status+'/=0) return')
        objects['declarations'] += ['        type('+spec['box']+'), pointer :: '+pointer,
            '        type('+spec['alias']+'), allocatable :: '+value,
            '        integer :: '+allocation]
        objects['prepare'] += ['        '+status+'='+str(config['invalid_status']),
            '        if (.not.c_associated('+name+')) return']
        for other in handles:
            objects['prepare'].append('        if (c_associated('+name+','+other+')) return')
        objects['prepare'] += ['        call c_f_pointer('+name+','+pointer+')',
            '        if (.not.allocated('+pointer+'%value)) return',
            '        '+status+'='+str(policy['allocation_status']),
            '        allocate('+value+',stat='+allocation+')',
            '        if ('+allocation+'/=0) return']
        output['copies'].append('        '+value+'='+member)
        objects['commit'].append('        call move_alloc('+value+','+pointer+'%value)')
        objects['used'].add(label); handles.append(name)
        output['arguments'].append(dict(name=name, type='type(c_ptr)', intent='in',
            rank=0, shape=None, attributes=['intent(in)'], optional=False, _owned=True))
    return output
