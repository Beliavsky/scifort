# SPDX-License-Identifier: MIT
"""Project reviewed scalar record callbacks into numeric vectors and a stop code."""
import hashlib
import json
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_callback_capture
import forward_record_encodings


def names(rule):
    tag=hashlib.sha256(json.dumps(rule,sort_keys=True).encode('ascii')).hexdigest()[:20]
    return 'fb_record_arrays_'+tag,'fb_record_native_'+tag,'fb_record_type_'+tag


def prepare(rule,arg,tree,imports,config,root):
    required={'source','module','interface','mode','lifetime','record'}
    if (not isinstance(rule,dict) or set(rule)!=required or rule['mode']!='record_stop_subroutine'
            or rule['lifetime']!='call' or not arg.get('_procedure')
            or set(arg['attributes'])-{'intent(in)','optional'}):
        raise ValueError('record stop callbacks require a synchronous reviewed procedure input')
    for key in ('module','interface'):generate.identifier(rule[key])
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('record callback source must name plain Fortran')
    interface=arg['type'][len('procedure('):-1]
    if imports.get(interface,(config['native_module'],interface))!=(rule['module'],rule['interface']):
        raise ValueError('record callback interface disagrees with its native import')
    record=rule['record']
    if (not isinstance(record,dict) or set(record)!=
            {'source','module','type','real_fields','integer_fields','logical_fields'}):
        raise ValueError('record callbacks require an explicit complete scalar-field layout')
    for key in ('module','type'):generate.identifier(record[key])
    for key in ('real_fields','integer_fields'):
        if not isinstance(record[key],list):raise ValueError('record field order must be a list')
        for field in record[key]:generate.identifier(field)
    if not isinstance(record['logical_fields'],dict):raise ValueError('logical fields need explicit encodings')
    for field in record['logical_fields']:generate.identifier(field)
    fields=record['real_fields']+record['integer_fields']+list(record['logical_fields'])
    if not fields or len(fields)!=len(set(fields)):
        raise ValueError('every record callback field must be reviewed exactly once')
    source=(root/rule['source']).resolve()
    text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback provider needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    provider=next((m for m in walk(parsed,F.Module)
                   if str(m.content[0].items[1]).lower()==rule['module']),None)
    if provider is None:raise ValueError('record callback provider module is absent')
    bodies=[body for block in walk(provider,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Subroutine_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('record callbacks require one abstract subroutine')
    body=bodies[0];prefix,_,parameters,binding=body.content[0].items
    if prefix is not None or binding is not None or parameters is None:
        raise ValueError('record stop callback must be a non-pure native subroutine')
    args=audit_parser.arguments(body,discover.arguments)
    if len(args)!=2:raise ValueError('record callbacks require state input and logical stop output')
    state,stop=args
    if (state['rank'] or state['optional'] or state['attributes']!=['intent(in)']
            or stop['type']!='logical' or stop['rank'] or stop['optional']
            or stop['attributes']!=['intent(out)']):
        raise ValueError('record callback state/stop declarations disagree with the reviewed contract')
    match=re.fullmatch(r'type\s*\(\s*(\w+)\s*\)',state['type'] or '')
    local_imports=dict(discover.imports(provider),**discover.imports(body))
    if not match or local_imports.get(match[1],(rule['module'],match[1]))!=(record['module'],record['type']):
        raise ValueError('record callback state type disagrees with its reviewed provider')
    if not isinstance(record['source'],str) or not record['source']:
        raise ValueError('record type source must name plain Fortran')
    path=(root/record['source']).resolve();text=path.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('record type source needs plain Fortran')
    record_tree=parsed if path==source else audit_parser.parse(text)[0]
    if record['type'] not in generate.public_api(path,record['module'],tree=record_tree):
        raise ValueError('callback record type must be public')
    module=next(m for m in walk(record_tree,F.Module)
                if str(m.content[0].items[1]).lower()==record['module'])
    types=[t for t in walk(module,F.Derived_Type_Def)
           if str(t.content[0].items[1]).lower()==record['type']]
    if len(types)!=1:raise ValueError('callback record requires one local type declaration')
    typ=types[0];attrs,_,params=typ.content[0].items
    if (params is not None or any(str(a).lower() not in ('public','private') for a in (attrs.items if attrs else ()))
            or walk(typ,F.Private_Components_Stmt) or walk(typ,F.Type_Bound_Procedure_Part)):
        raise ValueError('callback records require public scalar data without inheritance or type-bound procedures')
    found={};logical={};kind=config['kind_name']
    for declaration in walk(typ,F.Data_Component_Def_Stmt):
        dtype,attributes,entities=declaration.items
        if attributes is not None:raise ValueError('callback fields cannot own or point to storage')
        category=str(dtype).lower().replace(' ','').replace('kind=','')
        for entity in entities.items:
            field=str(entity.items[0]).lower()
            if entity.items[1] is not None:raise ValueError('callback fields must be scalar')
            found[field]=category
    expected={field:'real('+kind+')' for field in record['real_fields']}
    expected.update({field:'integer' for field in record['integer_fields']})
    expected.update({field:'logical' for field in record['logical_fields']})
    if found!=expected:raise ValueError('record callback layout must match every field and native type')
    for field,encoding in record['logical_fields'].items():
        logical[field]=forward_record_encodings.prepare(encoding,
            dict(type='logical',rank=0,shape=None,attributes=[],optional=False))
    paired,native,alias=names(rule)
    nr=len(record['real_fields']);ni=len(record['integer_fields'])+len(logical)
    interfaces={paired:[
        '    abstract interface','        subroutine '+paired+'(reals,integers,decision,fb_native_status)',
        '            import '+kind,'            implicit none',
        '            !! nr=size(reals)>=0; ni=size(integers)>=0; size(decision)=1.',
        '            real('+kind+'), intent(in) :: reals(:) !! shape (nr); reviewed real record fields',
        '            integer, intent(in) :: integers(:) !! shape (ni); integer and encoded logical fields',
        '            real('+kind+'), intent(out) :: decision(:) !! shape (1); zero continue, one stop',
        '            integer, intent(out) :: fb_native_status !! zero callback success',
        '        end subroutine '+paired,'    end interface'],
        native:['    abstract interface','        subroutine '+native+'(state,stop)',
        '            import '+alias,'            implicit none',
        '            type('+alias+'), intent(in) :: state !! borrowed native iteration record',
        '            logical, intent(out) :: stop !! true to stop the native iteration',
        '        end subroutine '+native,'    end interface']}
    adapter=generate.identifier('fb_adapter_'+arg['name'])
    callback,actual,declarations,initialize=forward_callback_capture.prepare(
        arg['name'],paired,native,adapter,arg['optional'])
    arg.update(type='procedure('+paired+')',_paired_procedure=paired)
    reals=['state%'+field for field in record['real_fields']]
    integers=['state%'+field for field in record['integer_fields']]
    for field,encoding in record['logical_fields'].items():
        integers+=['merge('+forward_record_encodings.integer_literal(encoding['true'])+','+
                   forward_record_encodings.integer_literal(encoding['false'])+',state%'+field+')']
    adapters=['        recursive subroutine '+adapter+'(state,stop)',
        '            type('+alias+'), intent(in) :: state !! native iteration record',
        '            logical, intent(out) :: stop !! true for requested stop or callback failure',
        '            real('+kind+') :: reals('+str(nr)+'),decision(1)',
        '            integer :: integers('+str(ni)+'),callback_status',
        '            stop=.true.','            if (fb_callback_failure/=0) return',
        '            reals=[real('+kind+')::'+','.join(reals)+']',
        '            integers=[integer::'+','.join(integers)+']',
        '            decision=0','            callback_status=0',
        '            call '+callback+'(reals,integers,decision,callback_status)',
        '            if (callback_status/=0) then',
        '                fb_callback_failure=callback_status','                return','            end if',
        '            if (decision(1)==0) then','                stop=.false.',
        '            else if (decision(1)/=1) then',
        '                fb_callback_failure='+str(config['invalid_status']),'            end if',
        '        end subroutine '+adapter]
    return dict(interfaces=interfaces,adapters=adapters,declarations=declarations,initialize=initialize,
                actual=actual,type_imports={alias:(record['module'],record['type'])})
