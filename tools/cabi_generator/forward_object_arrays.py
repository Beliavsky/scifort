# SPDX-License-Identifier: MIT
"""Copy borrowed opaque value handles into invocation-local native arrays."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate


def bind(mapping, args, node, tree, config, types, objects):
    """Review required rank-one value inputs; snapshot before native execution."""
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError('owned_array_arguments requires reviewed array inputs')
    native = {a['name']: a for a in args}
    if set(mapping)-set(native):
        raise ValueError('owned arrays must name native dummies')
    if set(mapping) & set(objects['actuals']):
        raise ValueError('owned scalar and array arguments must be distinct')
    module = next(m for m in walk(tree, F.Module)
                  if str(m.content[0].items[1]).lower() == config['native_module'])
    imports = dict(discover.imports(module), **discover.imports(node))
    status = config['status_argument']
    objects['array_handles'] = []
    for name, rule in mapping.items():
        if (not isinstance(rule, dict) or set(rule) != {'type', 'access'}
                or rule['access'] != 'snapshot' or not isinstance(rule['type'], str)
                or rule['type'] not in types):
            raise ValueError('owned array policy requires a known type and snapshot access')
        info = native[name]
        match = re.fullmatch(r'(?:type|class)\(([a-z][a-z0-9_]*)\)',
                             (info['type'] or '').replace(' ', ''))
        if (not match or info['rank'] != 1 or info.get('assumed_rank') or info['optional']
                or info['shape'].replace(' ', '') != ':'
                or set(info['attributes']) != {'intent(in)'}):
            raise ValueError('owned arrays require required rank-one assumed-shape intent(in) values')
        spec = types[rule['type']]
        policy = spec['policy']
        if imports.get(match[1], (config['native_module'], match[1])) != (policy['module'], policy['type']):
            raise ValueError('owned array identity disagrees with its reviewed provider')
        values = generate.identifier('fb_array_'+name)
        pointer = generate.identifier('fb_element_'+name)
        index = generate.identifier('fb_index_'+name)
        allocation = generate.identifier('fb_allocation_'+name)
        objects['declarations'] += [
            '        type('+spec['alias']+'), allocatable :: '+values+'(:)',
            '        type('+spec['box']+'), pointer :: '+pointer,
            '        integer :: '+index+','+allocation]
        objects['prepare'] += [
            '        '+status+'='+str(policy['allocation_status']),
            '        allocate('+values+'(size('+name+')),stat='+allocation+')',
            '        if ('+allocation+'/=0) return',
            '        '+status+'='+str(config['invalid_status']),
            '        do '+index+'=1,size('+name+')',
            '            if (.not.c_associated('+name+'('+index+'))) return',
            '            call c_f_pointer('+name+'('+index+'),'+pointer+')',
            '            if (.not.allocated('+pointer+'%value)) return',
            '            '+values+'('+index+')='+pointer+'%value',
            '        end do']
        objects['actuals'][name] = values
        objects['used'].add(rule['type'])
        objects['array_handles'].append((name, index))
        info.update(type='type(c_ptr)', intent='in', attributes=['intent(in)'], _owned_array=True)
