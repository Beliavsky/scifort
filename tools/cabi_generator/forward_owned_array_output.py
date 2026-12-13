# SPDX-License-Identifier: MIT
"""Publish one allocated native value array into distinct caller-owned boxes."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate


def prepare(policy,args,node,tree,config,types,objects,side_outputs=()):
    if (not isinstance(policy,dict) or set(policy)!={'argument','type','size'}
            or not isinstance(policy['type'],str) or policy['type'] not in types):
        raise ValueError('owned_array_output requires argument/type/size and a reviewed value type')
    if not isinstance(node,F.Subroutine_Subprogram):
        raise ValueError('owned array output requires a native subroutine')
    name=generate.identifier(policy['argument']);used=generate.identifier(policy['size'])
    original={a['name']:a for a in args}
    if name not in original or used in original or used.startswith('fb_') or used==config['status_argument']:
        raise ValueError('owned array output needs a native argument and a new nonreserved size')
    info=original[name]
    match=re.fullmatch(r'type\(([a-z][a-z0-9_]*)\)',info['type'].replace(' ',''))
    if (not match or info['rank']!=1 or info['optional'] or info.get('assumed_rank')
            or info['shape'].replace(' ','')!=':'
            or set(info['attributes'])!={'intent(out)','allocatable'}):
        raise ValueError('owned array output requires a required allocated rank-one native value array')
    if any('intent(out)' in a['attributes'] and a['name'] not in (name,config['status_argument'])
           and a['name'] not in side_outputs for a in args):
        raise ValueError('owned array output cannot combine ordinary native output arguments')
    spec=types[policy['type']];owner=spec['policy']
    module=next(m for m in walk(tree,F.Module) if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(module),**discover.imports(node))
    if imports.get(match[1],(config['native_module'],match[1]))!=(owner['module'],owner['type']):
        raise ValueError('owned array output identity disagrees with the reviewed provider')
    native=generate.identifier('fb_output_'+name);trials=generate.identifier('fb_trials_'+name)
    pointer=generate.identifier('fb_destination_'+name);i=generate.identifier('fb_output_index_'+name)
    j=generate.identifier('fb_output_other_'+name);allocation=generate.identifier('fb_output_allocation_'+name)
    status=config['status_argument'];invalid=str(config['invalid_status']);failed=str(owner['allocation_status'])
    objects['declarations'] += ['        type('+spec['alias']+'), allocatable :: '+native+'(:)',
        '        type('+spec['box']+'), allocatable :: '+trials+'(:)',
        '        type('+spec['box']+'), pointer :: '+pointer,
        '        integer :: '+i+','+j+','+allocation]
    checks=['        '+status+'='+invalid,'        do '+i+'=1,size('+name+')',
        '            if (.not.c_associated('+name+'('+i+'))) return',
        '            call c_f_pointer('+name+'('+i+'),'+pointer+')',
        '            if (.not.allocated('+pointer+'%value)) return',
        '            do '+j+'=1,'+i+'-1',
        '                if (c_associated('+name+'('+i+'),'+name+'('+j+'))) return',
        '            end do']
    arrays=dict(objects.get('array_handles',[]))
    for other in objects['actuals']:
        if other in arrays:
            index=arrays[other]
            checks+=['            do '+index+'=1,size('+other+')',
                '                if (c_associated('+name+'('+i+'),'+other+'('+index+'))) return',
                '            end do']
        else:checks+=['            if (c_associated('+name+'('+i+'),'+other+')) return']
    checks+=['        end do'];objects['prepare']+=checks
    objects['actuals'][name]=native;objects['used'].add(policy['type']);objects['mutable']=True
    objects['commit']+=['        do '+i+'=1,'+used,
        '            call c_f_pointer('+name+'('+i+'),'+pointer+')',
        '            call move_alloc('+trials+'('+i+')%value,'+pointer+'%value)',
        '        end do']
    info.update(type='type(c_ptr)',intent='in',attributes=['intent(in)'],optional=False,_owned_array=True)
    args.append(dict(name=used,type='integer',rank=0,shape='',intent='out',attributes=['intent(out)'],optional=False))
    metadata=['        if (.not.allocated('+native+')) return',
        '        if (size('+native+',kind=fb_owned_array_size_kind)>'+
        'int(huge('+used+'),fb_owned_array_size_kind)) return',
        '        '+used+'=size('+native+')']
    bounds=['        if (size('+name+')<'+used+') return']
    stage=['        '+status+'='+failed,'        allocate('+trials+'('+used+'),stat='+allocation+')',
        '        if ('+allocation+'/=0) return','        do '+i+'=1,'+used,
        '            allocate('+trials+'('+i+')%value,source='+native+'('+i+'),stat='+allocation+')',
        '            if ('+allocation+'/=0) return','        end do','        '+status+'=0']
    finish=['        if ('+status+'/=0) return','        '+status+'='+invalid,
            *metadata,*bounds,*stage]
    # Keep the established no-side-output path byte-for-byte unchanged.
    return dict(initial=['        '+used+'=0'],finish=finish,
                metadata=metadata,checks=bounds,stage=stage)
