# SPDX-License-Identifier: MIT
"""Reviewed scalar value-state forwarding; serialization belongs to C policies."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_objects


def prepare(policies,args,node,tree,config,root):
    if not isinstance(policies,dict) or not policies:
        raise ValueError('value_arguments requires a nonempty reviewed type mapping')
    native={a['name']:a for a in args}
    if set(policies)-set(native):raise ValueError('value arguments must name native arguments')
    module=next(m for m in walk(tree,F.Module)
                if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(module),**discover.imports(node))
    result={}
    for name,policy in policies.items():
        plain={'source','module','type'}
        copied=plain|{'copy_policy','allocation_status','component_types'}
        if not isinstance(policy,dict) or set(policy) not in (plain,copied):
            raise ValueError('value arguments require source/module/type')
        for field in ('module','type'):generate.identifier(policy[field])
        if not isinstance(policy['source'],str) or not policy['source']:
            raise ValueError('value source must name a plain Fortran provider')
        info=native[name]
        match=re.fullmatch(r'type\s*\(\s*([a-z][a-z0-9_]*)\s*\)',info['type'])
        if (not match or info['rank'] or info.get('assumed_rank')
                or set(info['attributes'])!={'intent(inout)'}|({'optional'} if info['optional'] else set())
                or info.get('_owned')):
            raise ValueError('value arguments require scalar native intent(inout) value objects')
        identity=(policy['module'],policy['type'])
        if imports.get(match[1],(config['native_module'],match[1]))!=identity:
            raise ValueError('value type policy disagrees with native type import')
        source=(root/policy['source']).resolve();text=source.read_text(encoding='utf-8')
        if not generation_cache.cacheable_source(text):
            raise ValueError('value provider requires plain Fortran source')
        provider_tree=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
        if policy['type'] not in generate.public_api(source,policy['module'],tree=provider_tree):
            raise ValueError('value type must be a public derived type in its provider')
        provider=next(m for m in walk(provider_tree,F.Module)
                      if str(m.content[0].items[1]).lower()==policy['module'])
        types=[t for t in walk(provider,F.Derived_Type_Def)
               if str(t.content[0].items[1]).lower()==policy['type']]
        if len(types)!=1 or types[0].content[0].items[2] is not None:
            raise ValueError('value type must be local and nonparameterized')
        if policy['type'].startswith('fb_'):
            raise ValueError('value type name uses a reserved generated prefix')
        info['_value_type']=policy['type']
        if set(policy)==copied:
            review=dict(policy,create='value_copy_'+name+'_create',destroy='value_copy_'+name+'_destroy')
            forward_objects.prepare({'value_copy_'+name:review},config,root)
            info['_value_copy_allocation_status']=policy['allocation_status']
        if policy['type'] in result and result[policy['type']]!=identity:
            raise ValueError('value type imports collide')
        result[policy['type']]=identity
    return result


def snapshots(args,config,objects):
    """Stage explicitly reviewed values and copy back only after successful completion."""
    actuals=objects.setdefault('value_actuals',{})
    for arg in args:
        if '_value_copy_allocation_status' not in arg:continue
        name=arg['name'];work='fb_value_copy_'+name;allocation='fb_value_allocation_'+name
        objects['declarations']+=['        type('+arg['_value_type']+'), allocatable :: '+work,
                                  '        integer :: '+allocation]
        lines=['        '+config['status_argument']+'='+str(arg['_value_copy_allocation_status']),
               '        allocate('+work+',source='+name+',stat='+allocation+')',
               '        if ('+allocation+'/=0) return']
        commit=['        '+name+'='+work]
        if arg['optional']:
            lines=['        if (present('+name+')) then',*['    '+s for s in lines],'        end if']
            commit=['        if (present('+name+')) '+name+'='+work]
        objects['prepare']+=lines;objects['commit']+=commit;objects['mutable']=True
        actuals[name]=work;arg['_value_transactional']=True
