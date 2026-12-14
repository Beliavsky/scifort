# SPDX-License-Identifier: MIT
"""Reviewed allocated-record results for ordinary native forwarding bridges."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_record_objects
import forward_record_encodings


def prepare(policy,result,native_tree,node,config,root,names,dtype,*,owned_types=None,objects=None):
    required={'source','module','type','status','fields'}
    if not isinstance(policy,dict) or set(policy)-{'owned_fields','array_size','field_encodings','status_output','transport_status','automatic_array'}!=required:
        raise ValueError('result_record requires source/module/type/status/fields')
    if not isinstance(policy['source'],str) or not policy['source']:
        raise ValueError('record source must name a plain Fortran source file')
    for key in ('module','type'):generate.identifier(policy[key])
    external_status=policy['status'] is None
    if not external_status:generate.identifier(policy['status'])
    transport_status=policy.get('transport_status',False)
    if 'transport_status' in policy and (transport_status is not True or not external_status
            or not policy.get('array_size') or config['status_argument'] in names):
        raise ValueError('transport_status requires a record array without a native status argument')
    detached_status=policy.get('status_output')
    if 'status_output' in policy:
        generate.identifier(detached_status)
        if external_status:
            raise ValueError('status_output requires a native integer record status field')
    array_size=policy.get('array_size')
    if 'array_size' in policy:generate.identifier(array_size)
    automatic='automatic_array' in policy
    if automatic:
        rule=policy['automatic_array']
        if not isinstance(rule,dict) or set(rule)!={'argument'} or not array_size:
            raise ValueError('automatic_array requires one reviewed extent argument and array_size')
        argument=generate.identifier(rule['argument'])
        arguments=audit_parser.arguments(node,discover.arguments)
        source_argument=next((a for a in arguments if a['name']==argument),None)
        source_rank=source_argument.get('rank',0) if source_argument else 0
        expected=','.join('size('+argument+','+str(axis)+')'
                          for axis in range(1,source_rank+1))
        extents=(expected,'size('+argument+')') if source_rank==1 else (expected,)
        if (not isinstance(node,F.Function_Subprogram) or source_argument is None
                or not 1<=source_rank<=15 or source_argument.get('assumed_rank')
                or source_argument['optional'] or set(source_argument['attributes'])!={'intent(in)'}
                or (source_argument.get('shape') or '').replace(' ','')!=','.join(':' for _ in range(source_rank))
                or not re.match(r'^(real|complex|integer)(\(|$)',source_argument.get('type') or '')
                or result['rank']!=source_rank or result['attributes']
                or (result.get('shape') or '').lower().replace(' ','') not in extents):
            raise ValueError('automatic record arrays require exact extents of a required numeric input array')
    typename=policy['type'];module=policy['module']
    match=re.fullmatch(r'type\s*\(\s*([a-z][a-z0-9_]*)\s*\)',result['type'])
    if (not match or (not array_size and (result['rank'] or result['attributes']))
            or array_size and (not external_status
                or not automatic and (result['rank']!=1 or result['attributes']!=['allocatable']
                    or result['shape'].replace(' ','')!=':'))):
        raise ValueError('record results require a scalar value or reviewed allocated rank-one array')
    if external_status and config['status_argument'] not in names and not transport_status:
        raise ValueError('status-null record results require a native status argument')
    native_module=next(m for m in walk(native_tree,F.Module)
                       if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(native_module),**discover.imports(node))
    actual=imports.get(match[1],(config['native_module'],match[1]))
    if actual!=(module,typename):raise ValueError('record type policy disagrees with native result import')
    source=(root/policy['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('record source needs tracked plain Fortran')
    if source==(root/config['source']).resolve():tree=native_tree
    else:tree,_=audit_parser.parse(text)
    if typename not in generate.public_api(source,module,tree=tree):
        raise ValueError('record type must be public in its declared provider')
    provider=next(m for m in walk(tree,F.Module) if str(m.content[0].items[1]).lower()==module)
    types=[t for t in walk(provider,F.Derived_Type_Def) if str(t.content[0].items[1]).lower()==typename]
    if len(types)!=1:raise ValueError('record type must have one local declaration')
    record=types[0];attrs,_,params=record.content[0].items
    if params is not None or any(str(a).lower() not in ('public','private') for a in (attrs.items if attrs else ())):
        raise ValueError('record inheritance and type parameters are unsupported')
    if walk(record,F.Private_Components_Stmt) or walk(record,F.Type_Bound_Procedure_Part):
        raise ValueError('record fields must be public data without type-bound procedures')
    components={}
    encodings=policy.get('field_encodings',{})
    if 'field_encodings' in policy and (not isinstance(encodings,dict) or not encodings):
        raise ValueError('field_encodings requires a nonempty reviewed field mapping')
    conversions={}
    owned_fields=policy.get('owned_fields',{})
    if 'owned_fields' in policy and (not isinstance(owned_fields,dict) or not owned_fields):
        raise ValueError('owned_fields must be a nonempty reviewed field mapping')
    for declaration in walk(record,F.Data_Component_Def_Stmt):
        typ,attributes,entities=declaration.items
        attributes=[str(a).lower() for a in attributes.items] if attributes else []
        if set(attributes)-{'allocatable'}:
            raise ValueError('record components only support scalar values and allocated numeric arrays')
        for entity in entities.items:
            shape=entity.items[1];rank=len(shape.items) if shape else 0
            info=dict(type=str(typ).lower(),rank=rank,shape=str(shape).lower() if shape else None,
                      attributes=attributes,optional=False)
            if array_size and (rank or attributes):
                raise ValueError('record arrays require scalar numeric value components')
            field=str(entity.items[0]).lower()
            if field in owned_fields:
                components[field]=info
                continue
            if field in encodings:
                conversions[field]=forward_record_encodings.prepare(encodings[field],info)
                components[field]=info
                continue
            dtype(info,config['kind_name'])
            if not info['type'].startswith(('integer','real','complex')):
                raise ValueError('record fields require numeric values')
            if rank and (not 1<=rank<=15 or attributes!=['allocatable'] or
                         str(shape).replace(' ','')!=','.join(':' for _ in range(rank))):
                raise ValueError('record arrays must be allocatable deferred-shape numeric arrays')
            if not rank and attributes:raise ValueError('scalar record fields cannot own storage')
            components[str(entity.items[0]).lower()]=info
    status=config['status_argument'];native_status=policy['status']
    if not external_status and components.get(native_status)!={'type':'integer','rank':0,'shape':None,'attributes':[],'optional':False}:
        raise ValueError('record status must be a default integer scalar component')
    fields=policy['fields']
    if not isinstance(fields,dict) or set(fields)!=set(components)-{native_status}-set(owned_fields) or (not fields and not owned_fields):
        raise ValueError('result_record must review every non-status field exactly')
    if set(encodings)-set(fields):
        raise ValueError('field_encodings must name reviewed non-status result fields')
    reserved=set(names)|{status};args=[];initial=[];checks=[];copies=[];metadata=[]
    if detached_status:
        if detached_status in reserved or detached_status.startswith('fb_'):
            raise ValueError('status_output must be a unique nonreserved output name')
        reserved.add(detached_status)
        args.append(dict(name=detached_status,type='integer',rank=0,shape=None,intent='out',
                         attributes=['intent(out)'],optional=False))
        initial.append('        '+detached_status+'=0')
    if array_size:
        if array_size in reserved or array_size.startswith('fb_'):
            raise ValueError('record array size must be a new nonreserved name')
        reserved.add(array_size)
        args.append(dict(name=array_size,type='integer',rank=0,shape=None,intent='out',
                         attributes=['intent(out)'],optional=False))
        initial.append('        '+array_size+'=0')
        checks+=['        if (.not.allocated(fb_result)) return']
        metadata+=['        if (allocated(fb_result)) then',
                   '            if (size(fb_result,kind=fb_record_size_kind)>int(huge('+array_size+'),fb_record_size_kind)) return',
                   '            '+array_size+'=int(size(fb_result,kind=fb_record_size_kind))','        end if']
        if owned_fields:raise ValueError('record arrays cannot contain owned fields')
    nested=dict(arguments=[],checks=[],copies=[])
    if owned_fields:
        if objects is None or native_status in owned_fields:
            raise ValueError('owned record fields require reviewed ownership and cannot replace status')
        nested=forward_record_objects.prepare(owned_fields,components,provider,tree,config,root,
            owned_types or {},objects,reserved)
        args.extend(nested['arguments'])
    alias='fb_type_'+typename;generate.identifier(alias)
    for field,options in fields.items():
        generate.identifier(field)
        if not isinstance(options,dict) or set(options)!={'argument','sizes','allow_unallocated'}:
            raise ValueError('record field requires argument/sizes/allow_unallocated')
        name=generate.identifier(options['argument']);sizes=options['sizes'];info=components[field]
        if (not isinstance(sizes,list) or len(sizes)!=info['rank'] or
                type(options['allow_unallocated']) is not bool or
                (options['allow_unallocated'] and not info['rank'])):
            raise ValueError('record size outputs must match array rank; absent scalar fields are unsupported')
        for value in [name,*sizes]:
            generate.identifier(value)
            if value in reserved or value.startswith('fb_'):raise ValueError('record outputs must have unique new names')
            reserved.add(value)
        transport=dict(info,type='integer') if field in conversions else info
        args.append(dict(transport,name=name,rank=1 if array_size else info['rank'],
                         intent='out',attributes=['intent(out)']))
        initial.append('        '+name+'=0')
        for size in sizes:
            args.append(dict(name=size,type='integer',rank=0,shape=None,intent='out',
                             attributes=['intent(out)'],optional=False))
            initial.append('        '+size+'=0')
        member='fb_result%'+field
        if array_size and result['rank']>1:
            member='reshape('+member+',['+array_size+'])'
        if field in conversions:
            output=name
            if array_size:
                if conversions[field]['category']!='logical':
                    raise ValueError('encoded record arrays require scalar logical fields')
                checks.append('        if (size('+name+',kind=fb_record_size_kind)<'+array_size+') return')
                output=name+'(1:'+array_size+')'
            encoded_checks,encoded_copies=forward_record_encodings.render(conversions[field],member,output)
            checks.extend(encoded_checks)
            copies.extend(encoded_copies)
            continue
        if array_size:
            checks.append('        if (size('+name+',kind=fb_record_size_kind)<'+array_size+') return')
            copies.append('        '+name+'(1:'+array_size+')='+member)
        elif info['rank']:
            if not options['allow_unallocated']:checks.append('        if (.not.allocated('+member+')) return')
            metadata.append('        if (allocated('+member+')) then')
            metadata += ['            '+size+'=size('+member+','+str(i)+')' for i,size in enumerate(sizes,1)]
            metadata.append('        end if')
            # Validate every field before publishing any field's data.
            checks+=['        if (any(shape('+name+')<['+','.join(sizes)+'])) return']
            section=','.join('1:'+size for size in sizes)
            copies+=['        if (allocated('+member+')) '+name+'('+section+')='+member]
        else:copies+=['        '+name+'='+member]
    finish=([] if external_status or detached_status else ['        '+status+'=fb_result%'+native_status])+['        if ('+status+'/=0) return',
            *nested['checks'],'        '+status+'='+str(config['invalid_status']),
            *metadata,*checks,*nested['copies'],*copies,
            *(['        '+detached_status+'=fb_result%'+native_status] if detached_status else []),
            '        '+status+'=0']
    record_shape='('+','.join(':' for _ in range(result['rank']))+')' if array_size else ''
    return dict(arguments=args,declarations=['        type('+alias+')'+(', allocatable' if array_size else '')+' :: fb_result'+record_shape],
                initial=initial,finish=finish,module=module,typename=typename,alias=alias)
