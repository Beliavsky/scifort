# SPDX-License-Identifier: MIT
"""Copy borrowed opaque value handles into invocation-local native arrays."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate


def bind(mapping, args, node, tree, config, types, objects):
    """Snapshot borrowed flat handles into reviewed fixed-rank native arrays."""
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
        if (not isinstance(rule, dict) or set(rule)-{'shape_argument'} != {'type', 'access'}
                or rule['access'] != 'snapshot' or not isinstance(rule['type'], str)
                or rule['type'] not in types):
            raise ValueError('owned array policy requires a known type and snapshot access')
        info = native[name]
        match = re.fullmatch(r'(?:type|class)\(([a-z][a-z0-9_]*)\)',
                             (info['type'] or '').replace(' ', ''))
        rank = info['rank']
        if (not match or not 1 <= rank <= 15 or info.get('assumed_rank') or info['optional']
                or info['shape'].replace(' ', '') != ','.join(':' for _ in range(rank))
                or set(info['attributes']) != {'intent(in)'}):
            raise ValueError('owned arrays require required assumed-shape intent(in) values')
        shape = rule.get('shape_argument')
        if rank == 1 and shape is not None or rank > 1 and shape is None:
            raise ValueError('multidimensional owned arrays require an explicit shape_argument')
        if shape is not None:
            generate.identifier(shape)
            if shape.startswith('fb_') or shape in native or shape == status:
                raise ValueError('owned array shape argument must be new and nonreserved')
            native[shape] = dict(name=shape, type='integer', intent='in', rank=1,
                shape=str(rank), attributes=['intent(in)'], optional=False, _owned_array_shape=True)
            args.append(native[shape])
        spec = types[rule['type']]
        policy = spec['policy']
        if imports.get(match[1], (config['native_module'], match[1])) != (policy['module'], policy['type']):
            raise ValueError('owned array identity disagrees with its reviewed provider')
        values = generate.identifier('fb_array_'+name)
        pointer = generate.identifier('fb_element_'+name)
        index = generate.identifier('fb_index_'+name)
        allocation = generate.identifier('fb_allocation_'+name)
        extents = ':' if rank == 1 else ','.join(':' for _ in range(rank))
        sizes = 'size('+name+')' if rank == 1 else ','.join(shape+'('+str(i+1)+')' for i in range(rank))
        element = index if rank == 1 else ','.join('fb_indices_'+name+'('+str(i+1)+')' for i in range(rank))
        objects['declarations'] += [
            '        type('+spec['alias']+'), allocatable :: '+values+'('+extents+')',
            '        type('+spec['box']+'), pointer :: '+pointer,
            '        integer :: '+index+','+allocation]
        if rank > 1:
            objects['declarations'] += ['        integer :: fb_total_'+name+',fb_axis_'+name+
                ',fb_linear_'+name+',fb_indices_'+name+'('+str(rank)+')']
            objects['prepare'] += [
                '        '+status+'='+str(config['invalid_status']),
                '        if (any('+shape+'<0)) return',
                '        fb_total_'+name+'=0',
                '        if (all('+shape+'>0)) then',
                '            fb_total_'+name+'=1',
                '            do fb_axis_'+name+'=1,'+str(rank),
                '                if (fb_total_'+name+'>size('+name+')/'+shape+'(fb_axis_'+name+')) return',
                '                fb_total_'+name+'=fb_total_'+name+'*'+shape+'(fb_axis_'+name+')',
                '            end do',
                '        end if',
                '        if (fb_total_'+name+'/=size('+name+')) return']
        objects['prepare'] += [
            '        '+status+'='+str(policy['allocation_status']),
            '        allocate('+values+'('+sizes+'),stat='+allocation+')',
            '        if ('+allocation+'/=0) return',
            '        '+status+'='+str(config['invalid_status']),
            '        do '+index+'=1,size('+name+')',
            '            if (.not.c_associated('+name+'('+index+'))) return',
            '            call c_f_pointer('+name+'('+index+'),'+pointer+')',
            '            if (.not.allocated('+pointer+'%value)) return']
        if rank > 1:
            objects['prepare'] += [
                '            fb_linear_'+name+'='+index+'-1',
                '            do fb_axis_'+name+'=1,'+str(rank),
                '                fb_indices_'+name+'(fb_axis_'+name+')=mod(fb_linear_'+name+
                    ','+shape+'(fb_axis_'+name+'))+1',
                '                fb_linear_'+name+'=fb_linear_'+name+'/'+shape+'(fb_axis_'+name+')',
                '            end do']
        objects['prepare'] += [
            '            '+values+'('+element+')='+pointer+'%value',
            '        end do']
        objects['actuals'][name] = values
        objects['used'].add(rule['type'])
        objects['array_handles'].append((name, index))
        info.update(type='type(c_ptr)', intent='in', rank=1, shape=':',
                    attributes=['intent(in)'], _owned_array=True)
