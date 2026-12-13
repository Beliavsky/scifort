# SPDX-License-Identifier: MIT
"""Reviewed exact-width integer scalar forwarding; C policies enforce ABI width."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate


def prepare(policies,args,node,tree,config):
    if not isinstance(policies,dict) or not policies:
        raise ValueError('integer_kinds requires a nonempty scalar kind policy')
    native={a['name']:a for a in args}
    if set(policies)-set(native):
        raise ValueError('integer kinds must name native scalar arguments')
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
        if (not match or match[1]!=rule['kind'] or info['rank'] or info['optional']
                or set(info['attributes']) not in ({'intent(in)'},{'intent(out)'})
                or name==config['status_argument']):
            raise ValueError('forward integer kinds require required ordinary integer scalars')
        identity=imports.get(rule['kind'],(config['native_module'],rule['kind']))
        if identity!=(rule['module'],rule['kind']):
            raise ValueError('forward integer kind disagrees with the native import')
        if rule['kind'] in used and used[rule['kind']]!=(rule['module'],rule['bits']):
            raise ValueError('forward integer kind imports collide')
        used[rule['kind']]=(rule['module'],rule['bits']);info['_integer_kind']=rule['kind']
    return used
