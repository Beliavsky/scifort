# SPDX-License-Identifier: MIT
"""Reviewed exact-width integer forwarding; C policies enforce ABI width."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate


def prepare(policies,args,node,tree,config):
    if not isinstance(policies,dict) or not policies:
        raise ValueError('integer_kinds requires a nonempty kind policy')
    native={a['name']:a for a in args}
    if set(policies)-set(native):
        raise ValueError('integer kinds must name native arguments')
    module=next(m for m in walk(tree,F.Module)
                if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(module),**discover.imports(node));used={}
    for name,rule in policies.items():
        if (not isinstance(rule,dict) or set(rule)!={'module','kind','bits'}
                or type(rule['bits']) is not int or rule['bits'] not in (32,64)):
            raise ValueError('forward integer kind needs module/kind/bits=32 or 64')
        for field in ('module','kind'):generate.identifier(rule[field])
        info=native[name]
        match=re.fullmatch(r'integer\((?:kind=)?([a-z][a-z0-9_]*)\)',info['type'].replace(' ',''))
        rank=info['rank'];attrs=set(info['attributes'])-{'optional'}
        scalar=rank==0 and attrs in ({'intent(in)'},{'intent(out)'})
        array=(type(rank) is int and 1<=rank<=15 and not info.get('assumed_rank')
               and info['shape'].replace(' ','')==','.join(':' for _ in range(rank))
               and attrs in ({'intent(in)'},{'intent(out)'},{'intent(out)','allocatable'}))
        if (not match or match[1]!=rule['kind'] or not (scalar or array)
                or info['optional'] and not (scalar and attrs=={'intent(in)'})
                or name==config['status_argument']):
            raise ValueError('forward integer kinds require ordinary scalars or required numeric arrays')
        identity=imports.get(rule['kind'],(config['native_module'],rule['kind']))
        if identity!=(rule['module'],rule['kind']):
            raise ValueError('forward integer kind disagrees with the native import')
        if rule['kind'] in used and used[rule['kind']]!=(rule['module'],rule['bits']):
            raise ValueError('forward integer kind imports collide')
        used[rule['kind']]=(rule['module'],rule['bits']);info['_integer_kind']=rule['kind']
    return used


def prepare_result(rule,result,node,tree,config,imports):
    """Review the original result declaration before exposing a new output dummy."""
    info=dict(result,name='fb_integer_result',optional=False,
              attributes=['intent(out)',*result['attributes']])
    used=prepare({'fb_integer_result':rule},[info],node,tree,config)
    for name,identity in used.items():
        if name in imports and imports[name]!=identity:
            raise ValueError('function result integer kind conflicts with argument imports')
        imports[name]=identity
    result['_integer_kind']=info['_integer_kind']


def prepare_component(rule,native_type,tree,module_name,imports):
    """Review a component kind in its defining module, then share checked imports."""
    if imports is None:
        raise ValueError('component integer kinds require module-level import collection')
    module=next(m for m in walk(tree,F.Module)
                if str(m.content[0].items[1]).lower()==module_name)
    info=dict(name='fb_component_value',type=native_type,rank=0,shape='',optional=False,
              attributes=['intent(in)'])
    used=prepare({'fb_component_value':rule},[info],module,tree,
                 dict(native_module=module_name,status_argument='fb_component_status'))
    for name,identity in used.items():
        if name in imports and imports[name]!=identity:
            raise ValueError('component integer kind imports collide')
        imports[name]=identity
    return 'integer('+info['_integer_kind']+')'
