# SPDX-License-Identifier: MIT
"""Inspect public type-bound calls without exposing private implementations."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate


def type_node(tree,module,typename):
    modules=[n for n in walk(tree,F.Module) if str(n.content[0].items[1]).lower()==module]
    if len(modules)!=1:raise ValueError('method provider must define its reviewed module')
    types=[n for n in walk(modules[0],F.Derived_Type_Def)
           if str(n.content[0].items[1]).lower()==typename]
    if len(types)!=1:raise ValueError('method provider must define its reviewed type')
    return modules[0],types[0]


def resolve(config,entry,tree,source,root,types):
    receiver=generate.identifier(entry['method_receiver'])
    mapping=entry.get('owned_arguments',{})
    rule=mapping.get(receiver) if isinstance(mapping,dict) else None
    if not isinstance(rule,dict) or rule.get('type') not in types:
        raise ValueError('method receiver requires a reviewed owned argument')
    policy=types[rule['type']]['policy']
    if (policy['module']!=config['native_module']
            or (root/policy['source']).resolve()!=source):
        raise ValueError('method receiver must use the exact native type provider')
    module,typ=type_node(tree,policy['module'],policy['type'])
    parts=[n for n in typ.content if isinstance(n,F.Type_Bound_Procedure_Part)]
    if len(parts)!=1:raise ValueError('reviewed type needs concrete type-bound procedures')
    part=parts[0]
    private=any(isinstance(n,F.Binding_Private_Stmt) for n in part.content)
    specifics={};generics={}
    for item in part.content:
        if isinstance(item,F.Specific_Binding):
            interface,attrs,_,name,target=item.items
            name=str(name).lower()
            if name in specifics:raise ValueError('duplicate specific method binding')
            attributes=[str(a).lower().replace(' ','') for a in attrs.items] if attrs else []
            specifics[name]=(interface,attributes,str(target or name).lower())
        elif isinstance(item,F.Generic_Binding):
            access,name,bindings=item.items
            name=str(name).lower()
            if name in generics:raise ValueError('duplicate generic method binding')
            generics[name]=(str(access).lower() if access else None,
                            [str(b).lower() for b in bindings.items])
    target=entry['target']
    if target in generics:
        access,bindings=generics[target]
        if access=='private' or access is None and private:
            raise ValueError('selected generic method must be public')
        selected=entry.get('specific')
        if not isinstance(selected,str) or selected not in bindings:
            raise ValueError('generic method needs an exact reviewed specific binding')
    else:
        if 'specific' in entry:raise ValueError('specific selection is only valid for generic methods')
        selected=target
    if selected not in specifics:raise ValueError('selected method needs a local specific binding')
    interface,attrs,implementation=specifics[selected]
    if target not in generics and ('private' in attrs or private and 'public' not in attrs):
        raise ValueError('selected specific method must be public')
    if interface is not None or any(a not in ('public','private','pass','non_overridable')
                                   and not re.fullmatch(r'pass\([a-z][a-z0-9_]*\)',a) for a in attrs):
        raise ValueError('method forwarding requires a concrete passed-object binding')
    nodes=[n for n in module.content if isinstance(n,F.Module_Subprogram_Part)]
    candidates=[n for part in nodes for n in part.content
                if isinstance(n,(F.Function_Subprogram,F.Subroutine_Subprogram))
                and str(n.content[0].items[1]).lower()==implementation]
    if len(candidates)!=1:raise ValueError('method implementation must be one local module procedure')
    node=candidates[0]
    args=discover.arguments(node)
    passed=[a[5:-1] for a in attrs if a.startswith('pass(')]
    if len(passed)>1 or not args or (passed[0] if passed else args[0]['name'])!=receiver:
        raise ValueError('method receiver disagrees with its passed-object argument')
    return node,receiver


def status_lines(rule,entry,tree,config,root,types,objects):
    if (not isinstance(rule,dict) or set(rule)!={'argument','component'}
            or rule['argument'] not in entry.get('owned_arguments',{})):
        raise ValueError('object_status needs a reviewed owned argument and component')
    argument=generate.identifier(rule['argument']);component=generate.identifier(rule['component'])
    label=entry['owned_arguments'][argument]['type'];policy=types[label]['policy']
    if (root/policy['source']).resolve()!=(root/config['source']).resolve():
        parsed,_=audit_parser.parse((root/policy['source']).read_text(encoding='utf-8'))
    else:parsed=tree
    _,typ=type_node(parsed,policy['module'],policy['type'])
    private=any(isinstance(n,F.Private_Components_Stmt) for n in walk(typ))
    found=[]
    for declaration in walk(typ,F.Data_Component_Def_Stmt):
        dtype,attributes,entities=declaration.items
        attrs=[str(a).lower().replace(' ','') for a in attributes.items] if attributes else []
        for entity in entities.items:
            if str(entity.items[0]).lower()==component:found.append((dtype,attrs,entity))
    if len(found)!=1:raise ValueError('object_status needs one declared component')
    dtype,attrs,entity=found[0]
    if (str(dtype).lower()!='integer' or entity.items[1] is not None or entity.items[2] is not None
            or set(attrs)-{'public','private'} or 'private' in attrs or private and 'public' not in attrs):
        raise ValueError('object_status must be an accessible default integer scalar component')
    return ['        '+config['status_argument']+'='+objects['actuals'][argument]+'%'+component]
