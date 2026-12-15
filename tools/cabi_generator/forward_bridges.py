#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Emit reviewed fixed-rank forwarding and allocated-result copy bridges.

Only interface declarations are read from a non-executable syntax projection.
Original numerical bodies are never emitted or interpreted. A Fortran compiler
must compile the original provider together with the generated bridge.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_records
import forward_procedures
import forward_capacity
import forward_objects
import forward_methods
import fortran_lines
import forward_properties
import forward_value_constructors
import forward_character
import forward_character_arrays
import forward_dispatch
import forward_polymorphic
import forward_owned_results
import forward_ownership
import forward_optional_arrays
import forward_scalar_limits
import forward_logical_inputs
import forward_independent_ranks
import forward_values
import forward_object_arrays
import forward_integer_kinds
import forward_owned_array_output
import forward_text_inputs
import forward_automatic_results
import forward_optional_ranks
import forward_flat_shapes


def comment(value):
    if (not isinstance(value,str) or not value or not value.isascii()
            or any(c in value for c in '\r\n')):
        raise ValueError('documentation must be nonempty single-line ASCII')
    return value


def native_alias(target):
    legacy='fb_native_'+target
    if len(legacy)<=63:return legacy
    return 'fb_long_'+target[:30]+'_'+hashlib.sha256(target.encode('ascii')).hexdigest()[:24]


def dtype(info,kind):
    if info.get('_integer_kind'):return 'integer('+info['_integer_kind']+')'
    value=info['type'].replace(' ','')
    if value in ('integer','logical','character(*)','character(len=*)'):
        return value
    if (re.fullmatch(r'character\((?:len=)?[1-9][0-9]*\)',value)
            and not info['rank'] and 'intent(in)' in info['attributes']
            and not set(info['attributes'])-{'intent(in)','optional'}):
        return value
    if value in tuple(f'{cat}({k})' for cat in ('real','complex') for k in (kind,'kind='+kind)):
        return value
    raise ValueError('forwarding supports configured real/complex kind and default integer/logical/character')


def view_dtype(info,kind):
    """Runtime native views retain logical typing after integer transport conversion."""
    return 'logical' if info.get('_native_logical_input') else dtype(info,kind)


def fixed_extents(info):
    """Return only directly declared literal extents; never evaluate expressions."""
    shape=(info.get('shape') or '').replace(' ','').split(',')
    if (not info.get('rank') or len(shape)!=info['rank']
            or any(not re.fullmatch(r'\d+',extent) or int(extent)>=2**31 for extent in shape)):
        return None
    return [int(extent) for extent in shape]


def declaration(name,info,rank,kind,doc,shape=None,required=False):
    if info.get('_text_buffer'):
        return ('        character(kind=fb_text_c_char), intent(in) :: '+name+'(:) !! shape ('
                +','.join(shape)+'); '+comment(doc))
    if info.get('_owned_array'):
        return ('        type(c_ptr), intent(in) :: '+name+'(:) !! shape ('
                +','.join(shape)+'); '+comment(doc))
    if info.get('_value_type'):
        optional=', optional' if info['optional'] and not required else ''
        return '        type('+info['_value_type']+'), intent(inout)'+optional+' :: '+name+' !! '+comment(doc)
    if info.get('_owned'):
        return '        type(c_ptr), intent(in) :: '+name+' !! '+comment(doc)
    if info.get('_paired_procedure'):
        return forward_procedures.declaration(dict(info,name=name),comment(doc))
    attrs=set(info['attributes'])
    allowed={'intent(in)','intent(out)','optional','contiguous','target'}
    if info.get('_allocated_forward'):allowed.add('allocatable')
    if attrs-allowed or info.get('intent') not in ('in','out'):
        raise ValueError('forwarding requires explicit in/out arguments without ownership attributes')
    suffix='('+','.join(':' for _ in range(rank))+')' if rank else ''
    optional=', optional' if info['optional'] and not required else ''
    if info.get('_allocated_forward'):optional+=', allocatable'
    if info.get('runtime_array'):optional+=', contiguous, target'
    shape_text='shape ('+','.join(shape)+'); ' if rank else ''
    return f'        {dtype(info,kind)}, intent({info["intent"]}){optional} :: {name}{suffix} !! '+shape_text+comment(doc)


def procedure(config,entry,tree,source,root,owned_types=None):
    required={'name','target','shapes','description','argument_docs'}
    if not isinstance(entry,dict) or set(entry)-{'specific','ranks','rank_dispatch','result_argument','result_capacity','notes','result_record','output_record','omit_optional','callback_adapters','allocatable_outputs','initialize_inout','native_status_output','output_capacity','owned_arguments','method_receiver','object_status','character_result','polymorphic_inputs','owned_result','object_preconditions','copy_optional_arrays','dimension_minimums','argument_names','scalar_limits','logical_array_inputs','character_array_inputs','value_arguments','owned_array_arguments','integer_kinds','owned_array_output','text_inputs','result_integer_kind','automatic_result','optional_rank_inputs','flat_shape_inputs'}!=required:
        raise ValueError('bridge entry requires name/target/shapes/description/argument_docs')
    name,target=(generate.identifier(entry[k]) for k in ('name','target'))
    receiver=None
    if 'method_receiver' in entry:
        node,receiver=forward_methods.resolve(config,entry,tree,source,root,owned_types or {})
    else:
        specifics={target:entry['specific']} if 'specific' in entry else None
        api=generate.public_api(source,config['native_module'],tree=tree,specifics=specifics)
        node=api.get(target)
    if not isinstance(node,(F.Function_Subprogram,F.Subroutine_Subprogram)):
        raise ValueError('bridge target must be a local public procedure or selected public generic')
    args=audit_parser.arguments(node,discover.arguments)
    argument_names=entry.get('argument_names',{})
    if (not isinstance(argument_names,dict) or ('argument_names' in entry and not argument_names)
            or set(argument_names)-{a['name'] for a in args}):
        raise ValueError('argument_names must rename known native arguments')
    if argument_names and any(k in entry for k in ('callback_adapters',
            'rank_dispatch','polymorphic_inputs','output_record','allocatable_outputs')):
        raise ValueError('argument aliases require fixed-rank numeric forwarding without callbacks/records')
    original_names={}
    original_set={a['name'] for a in args}
    for a in args:
        if a['name'] not in argument_names:continue
        old=a['name'];new=generate.identifier(argument_names[old])
        attrs=set(a['attributes'])
        ordinary=attrs in ({'intent(in)'},{'intent(out)'})
        allocated_output=(attrs=={'intent(out)','allocatable'}
                          and new in entry.get('output_capacity',{}))
        if (old==config['status_argument'] or new==config['status_argument']
                or new in original_set or new.startswith('fb_')
                or a['optional'] or a.get('assumed_rank')
                or not (ordinary or allocated_output)
                or not a['type'].startswith(('real','complex','integer'))):
            raise ValueError('argument aliases require required numeric inputs/outputs with reviewed capacities')
        original_names[new]=old;a['name']=new
    if len(args)!=len({a['name'] for a in args}):
        raise ValueError('argument aliases must be distinct')
    declarations=discover.declarations(node)
    args=forward_procedures.describe(node,args)
    record_argument=None
    if 'output_record' in entry:
        policy=entry['output_record']
        if (not isinstance(policy,dict) or 'argument' not in policy
                or isinstance(node,F.Function_Subprogram) or 'result_record' in entry
                or 'result_argument' in entry or 'object_status' in entry):
            raise ValueError('output_record requires one subroutine record output and no other result channel')
        record_argument=generate.identifier(policy['argument'])
        selected=[a for a in args if a['name']==record_argument]
        array=(len(selected)==1 and selected[0]['rank']==1
               and not selected[0].get('assumed_rank') and selected[0]['shape']==':'
               and set(selected[0]['attributes'])=={'intent(out)','allocatable'}
               and bool(policy.get('array_size')))
        scalar=(len(selected)==1 and not selected[0]['rank']
                and set(selected[0]['attributes'])=={'intent(out)'})
        if len(selected)!=1 or selected[0]['optional'] or not (array or scalar):
            raise ValueError('output_record requires a required scalar or allocated vector intent(out) record')
        record_info=dict(selected[0],attributes=['allocatable'] if array else [])
        args=[a for a in args if a['name']!=record_argument]
    omitted=entry.get('omit_optional',{})
    if (not isinstance(omitted,dict) or ('omit_optional' in entry and not omitted)
            or set(omitted)-{a['name'] for a in args}):
        raise ValueError('omit_optional must review known optional input arguments')
    for arg in args:
        if arg['name'] not in omitted:continue
        omission=omitted[arg['name']]
        if isinstance(omission,dict):
            if set(omission)-{'component'}!={'type','reason'}:
                raise ValueError('omitted optional objects require a reviewed type and reason')
            comment(omission['reason'])
            if not arg['optional'] or 'intent(inout)' not in arg['attributes']:
                raise ValueError('reviewed object omission requires optional intent(inout)')
            # Reuse the ordinary owned-input identity/attribute review on a
            # scratch inventory. The omitted object has no C handle or copy.
            review=dict(type=omission['type'],access='transactional',promote_optional=True)
            if 'component' in omission:review['component']=omission['component']
            forward_objects.bind({arg['name']:review},[dict(arg)],node,
                tree,config,owned_types or {},root=root)
            continue
        comment(omission)
        side_output=(any(k in entry for k in ('owned_array_output','owned_result',
                                            'output_capacity','result_capacity'))
                     and 'intent(out)' in arg['attributes']
                     and 'allocatable' in arg['attributes'] and arg['rank']>0
                     and arg['type'].startswith(('real','complex','integer','logical')))
        if (not arg['optional'] or not ('intent(in)' in arg['attributes']
                or arg.get('_procedure') or side_output) or arg['name']==config['status_argument']):
            raise ValueError('only optional inputs or reviewed allocated side outputs can be omitted')
    args=[a for a in args if a['name'] not in omitted]
    if 'owned_result' in entry:
        args=forward_owned_results.side_outputs(entry['owned_result'],args,node,config,entry.get('shapes'))
    args=forward_polymorphic.prepare(entry,args,config['kind_name'])
    owned=entry.get('owned_arguments',{})
    if 'owned_arguments' in entry and not owned:
        raise ValueError('owned_arguments must review native scalar objects')
    objects=forward_objects.bind(owned,args,node,tree,config,owned_types or {},root=root)
    objects['integer_imports']=(forward_integer_kinds.prepare(entry['integer_kinds'],args,node,tree,config)
                                if 'integer_kinds' in entry else {})
    if 'owned_array_arguments' in entry:
        forward_object_arrays.bind(entry['owned_array_arguments'],args,node,tree,config,
                                  owned_types or {},objects)
    objects['value_imports']=(forward_values.prepare(entry['value_arguments'],args,node,tree,config,root)
                              if 'value_arguments' in entry else {})
    forward_values.snapshots(args,config,objects)
    preconditions=forward_owned_results.preconditions(entry,tree,config,root,owned_types or {},objects)
    owned_output_checks=forward_owned_results.output_completions(entry,node,tree,config,root,
        owned_types or {},objects)
    text_buffers=forward_text_inputs.prepare(entry,args,config)
    native_names={a['name'] for a in args if not a.get('_owned_array_shape')}
    owned_array_output=None
    if 'owned_array_output' in entry:
        if any(k in entry for k in ('callback_adapters','rank_dispatch','result_record','result_argument',
                'result_capacity','owned_result','output_record','allocatable_outputs',
                'native_status_output','object_status')):
            raise ValueError('owned_array_output cannot combine other result/callback/dispatch protocols')
        owned_array_output=forward_owned_array_output.prepare(entry['owned_array_output'],args,node,
            tree,config,owned_types or {},objects,side_outputs=entry.get('output_capacity',{}))
    capacity=dict(declarations=[],initial=[],finish=[],actuals={})
    if 'output_capacity' in entry:
        if not isinstance(entry['output_capacity'],dict):
            raise ValueError('output_capacity requires a nonempty output policy')
        retained=entry.get('allocatable_outputs',[])
        if isinstance(retained,list) and any(n in retained for n in entry['output_capacity']):
            raise ValueError('capacity outputs cannot also retain allocatable bridge arguments')
        capacity=forward_capacity.prepare(entry['output_capacity'],args,config,dtype)
    allocated=entry.get('allocatable_outputs',[])
    if (not isinstance(allocated,list) or any(not isinstance(n,str) for n in allocated)
            or len(set(allocated))!=len(allocated)
            or ('allocatable_outputs' in entry and not allocated)
            or set(allocated)-{a['name'] for a in args}):
        raise ValueError('allocatable_outputs needs distinct known native output names')
    initialized=entry.get('initialize_inout',{})
    if (not isinstance(initialized,dict) or ('initialize_inout' in entry and not initialized)
            or set(initialized)-{a['name'] for a in args}):
        raise ValueError('initialize_inout needs reviewed native array names and reasons')
    for a in args:
        if a['name'] in allocated:
            if (set(a['attributes'])-{'intent(out)','allocatable','optional'}
                    or 'intent(out)' not in a['attributes'] or 'allocatable' not in a['attributes']
                    or a.get('assumed_rank') or not a['rank']
                    or not a['type'].startswith(('real','complex','integer'))):
                raise ValueError('allocatable_outputs requires allocated native output arrays')
            dtype(a,config['kind_name'])
            a['_allocated_forward']=True
            a['optional']=False
            a['attributes']=[x for x in a['attributes'] if x!='optional']
        if a['name'] in initialized:
            comment(initialized[a['name']])
            if (set(a['attributes'])-{'intent(inout)','contiguous','target'}
                    or 'intent(inout)' not in a['attributes'] or a['optional']
                    or not(a['rank'] or a.get('assumed_rank'))
                    or not a['type'].startswith(('real','complex','integer','logical'))):
                raise ValueError('initialize_inout requires a required native numeric or logical array')
            dtype(a,config['kind_name'])
            a['attributes']=['intent(out)' if x=='intent(inout)' else x for x in a['attributes']]
    callbacks=forward_procedures.prepare(entry.get('callback_adapters',{}),args,node,tree,config,root)
    if callbacks['adapters'] and any(rule['access']!='snapshot' for rule in owned.values()):
        raise ValueError('owned callback inputs require snapshot access')
    if objects['mutable']:
        if callbacks['adapters']:
            raise ValueError('mutable owned forwarding does not support borrowed callbacks')
        if allocated:
            raise ValueError('mutable objects require bridge-validated capacities for allocated outputs')
    optional_ranks=forward_optional_ranks.prepare(entry,args,config)
    flat_shapes=forward_flat_shapes.prepare(entry,args)
    dispatch=entry.get('rank_dispatch')
    dispatch_optional=set();dispatch_fixed={}
    dispatch_independent={}
    assumed={a['name'] for a in args if a.get('assumed_rank')}
    if dispatch is not None:
        if (not isinstance(dispatch,dict) or set(dispatch)-{'rank_offsets','optional_arrays','fixed_ranks','independent_arrays','coupled_arrays','optional_array_limit','factor_presence'}!={'arrays','minimum_rank','maximum_rank'}
                or not isinstance(dispatch['arrays'],dict) or set(dispatch['arrays'])!=assumed or not assumed
                or type(dispatch['minimum_rank']) is not int or type(dispatch['maximum_rank']) is not int
                or not 0<=dispatch['minimum_rank']<=dispatch['maximum_rank']<=15 or 'ranks' in entry):
            raise ValueError('rank_dispatch needs all assumed-rank arrays and a reviewed rank interval in 0..15')
        offsets=dispatch.get('rank_offsets',{})
        if (not isinstance(offsets,dict) or ('rank_offsets' in dispatch and not offsets)
                or set(offsets)-set(dispatch['arrays'])
                or any(type(v) is not int or not 0<=dispatch['minimum_rank']+v<=dispatch['maximum_rank']+v<=15
                       for v in offsets.values())):
            raise ValueError('rank offsets must preserve valid reviewed native ranks')
        shape_names=list(dispatch['arrays'].values())
        for n in shape_names:generate.identifier(n)
        if len(set(shape_names))!=len(shape_names):raise ValueError('dispatch shape arguments must be distinct')
        if set(shape_names)&{a['name'] for a in args}:raise ValueError('dispatch shape names must be new arguments')
        if config['status_argument'] in shape_names:raise ValueError('dispatch shapes must not shadow status')
        if isinstance(node,F.Function_Subprogram):
            varying=[a for a in args if a.get('assumed_rank')]
            if (callbacks['adapters'] or not any(k in entry for k in ('owned_result','result_capacity'))
                    or len(varying)!=1 or varying[0]['optional']
                    or 'intent(in)' not in varying[0]['attributes']
                    or any(k in dispatch for k in ('optional_arrays','fixed_ranks',
                        'independent_arrays','coupled_arrays','rank_offsets'))):
                raise ValueError('function rank dispatch requires one required input and reviewed owned/capacity result')
        if 'optional_arrays' in dispatch or 'fixed_ranks' in dispatch or 'optional_array_limit' in dispatch:
            dispatch_optional,dispatch_fixed=forward_dispatch.prepare(dispatch,args)
        dispatch_independent=forward_independent_ranks.prepare(dispatch,args)
    ranks=entry.get('ranks',{})
    if not isinstance(ranks,dict) or set(ranks)-{a['name'] for a in args if a.get('assumed_rank')}:
        raise ValueError('ranks must select only original assumed-rank arguments')
    fixed_checks=[]
    for a in args:
        a['intent']=next((i for i in ('in','out') if 'intent('+i+')' in a['attributes']),None)
        if a.get('assumed_rank'):
            rank=1 if dispatch or optional_ranks else ranks.get(a['name'])
            if type(rank) is not int or not 0<=rank<=15:
                raise ValueError('each assumed-rank argument needs a reviewed rank in 0..15')
            a['rank']=rank
            if optional_ranks:
                a['runtime_array']=True
            if dispatch:
                if not a['type'].startswith(('real','complex','integer','logical')):
                    raise ValueError('runtime dispatch requires numeric arrays or logical outputs')
                logical_rules=entry.get('logical_array_inputs',{})
                decoded=(isinstance(logical_rules,dict) and a['name'] in logical_rules and a['intent']=='in')
                if a['type']=='logical' and not (a['intent']=='out' and not a['optional'] or decoded):
                    raise ValueError('runtime logical arrays need required outputs or reviewed input encodings')
                if a['optional'] and a['name'] not in dispatch_optional:
                    raise ValueError('runtime arrays must be required arguments or explicitly reviewed optional arrays')
                a['runtime_array']=True
        elif a['rank'] and a['shape'].replace(' ','')!=','.join(':' for _ in range(a['rank'])):
            extents=fixed_extents(a)
            if extents is None:
                raise ValueError('arrays require assumed shape, selected rank or literal explicit extents')
            fixed_checks.append((a['name'],extents,a['optional']))
    names=[a['name'] for a in args if a['name'] in native_names and a['name']!=receiver]
    if any(n.startswith('fb_') for n in names):raise ValueError('fb_ names are reserved for bridge locals')
    if dispatch:
        args=[dict(name=n,type='integer',rank=1,shape=':',intent='in',optional=False,
                   attributes=['intent(in)']) for n in dispatch['arrays'].values()]+args
    if optional_ranks:
        args=forward_optional_ranks.shape_arguments(optional_ranks)+args
    status=config['status_argument']
    native_status=next((a for a in args if a['name']==status),None)
    if record_argument and (native_status or 'native_status_output' in entry):
        raise ValueError('output_record completion must come from the reviewed record status')
    if native_status and (native_status['type']!='integer' or native_status['rank'] or native_status['intent']!='out'):
        raise ValueError('native status must be a default integer scalar output')
    object_status=[]
    if 'object_status' in entry:
        if native_status or 'native_status_output' in entry or 'result_record' in entry:
            raise ValueError('object_status cannot combine other native completion channels')
        object_status=forward_methods.status_lines(entry['object_status'],entry,tree,config,root,
                                                  owned_types or {},objects)
    completion=entry.get('native_status_output')
    if 'native_status_output' in entry:
        completed=completion.get('completed') if isinstance(completion,dict) else None
        nonnegative=isinstance(completed,str) and completed=='nonnegative'
        finite_codes=(isinstance(completed,list) and bool(completed)
            and all(type(v) is int and -2**31<=v<2**31 for v in completed)
            and len(set(completed))==len(completed) and 0 in completed)
        if (not isinstance(completion,dict) or set(completion)!={'argument','completed'} or not native_status
                or not (nonnegative or finite_codes)):
            raise ValueError('native_status_output needs a native status and completed codes including zero or nonnegative')
        output=generate.identifier(completion['argument'])
        if output.startswith('fb_') or output in {a['name'] for a in args}:
            raise ValueError('native status output must name a new bridge argument')
        args.append(dict(name=output,type='integer',rank=0,shape='',intent='out',optional=False,
                         attributes=['intent(out)'],_native_completion_output=True))
    function=isinstance(node,F.Function_Subprogram)
    result=None
    result_capacity=None
    record=None
    character_result=None
    owned_result=None
    if 'owned_result' in entry:
        if (not function
                or any(k in entry for k in ('result_record','result_argument','character_result',
                    'object_status','output_record'))):
            raise ValueError('owned_result needs a function without another result/completion protocol')
        if any(not rule.get('capture_status') for rule in entry.get('callback_adapters',{}).values()):
            raise ValueError('owned-result callbacks require captured failure status before commit')
    if 'result_integer_kind' in entry and (not function or any(k in entry for k in
            ('owned_result','result_record','character_result'))):
        raise ValueError('result_integer_kind requires an ordinary integer function result')
    if 'character_result' in entry and (not function or 'result_record' in entry):
        raise ValueError('character_result requires a scalar function without result_record')
    if function:
        suffix=node.content[0].items[3]
        if suffix is None or suffix.items[0] is None or suffix.items[1] is not None:
            raise ValueError('functions need explicit result and must not already bind(c)')
        result=declarations.get(str(suffix.items[0]).lower())
        if result is None:
            prefix=node.content[0].items[0]
            types=[p for p in (prefix.items if prefix else ()) if isinstance(p,F.Intrinsic_Type_Spec)]
            if len(types)!=1:raise ValueError('function result needs an explicit declaration or intrinsic type prefix')
            result_name=str(suffix.items[0]).lower()
            spec=next((n for n in node.content if isinstance(n,F.Specification_Part)),None)
            attributes=tuple(getattr(F,n) for n in ('Pointer_Stmt','Allocatable_Stmt','Dimension_Stmt',
                'Target_Stmt','Save_Stmt','External_Stmt') if hasattr(F,n))
            if spec and any(isinstance(stmt,attributes) and re.search(r'\b'+re.escape(result_name)+r'\b',str(stmt).lower())
                            for stmt in walk(spec)):
                raise ValueError('typed-prefix results cannot have separate ownership or shape attributes')
            result=dict(type=str(types[0]).lower(),rank=0,shape='',attributes=[])
            if not any(k in entry for k in ('character_result','result_integer_kind')):
                dtype(result,config['kind_name'])
        if 'result_integer_kind' in entry:
            result=dict(result)
            forward_integer_kinds.prepare_result(entry['result_integer_kind'],result,node,tree,config,
                                                 objects['integer_imports'])
        if optional_ranks and result.get('rank'):
            raise ValueError('optional ranks with array function results require a native subroutine entry')
        if 'owned_result' in entry:
            owned_result=forward_owned_results.prepare(entry['owned_result'],result,args,node,
                tree,config,root,owned_types or {},objects)
            result=None
        elif 'result_record' in entry:
            if (native_status and not (isinstance(entry['result_record'],dict)
                    and entry['result_record'].get('status','missing') is None)
                    or 'result_argument' in entry):
                raise ValueError('record results cannot combine native status arguments or result_argument')
            if isinstance(entry['result_record'],dict) and 'owned_fields' in entry['result_record']:
                if (objects['mutable'] or callbacks['adapters'] or dispatch
                        or any(a['intent']!='in' for a in args)):
                    raise ValueError('owned record fields require read-only function inputs without callbacks/dispatch')
            record=forward_records.prepare(entry['result_record'],result,tree,node,config,root,names,dtype,
                owned_types=owned_types or {},objects=objects)
            args.extend(record['arguments'])
            result=None
        else:
            result=dict(result)
        if 'character_result' in entry:
            character_result=forward_character.prepare(entry['character_result'],result)
            result=dict(result,type='integer')
        if result and set(result['attributes'])-{'allocatable'}:
            raise ValueError('function results may only use allocatable ownership')
        if 'automatic_result' in entry:
            forward_automatic_results.prepare(entry['automatic_result'],result,args,entry)
        if result and result['rank'] and (result['shape'].replace(' ','')!=','.join(':' for _ in range(result['rank']))
                               or 'allocatable' not in result['attributes']):
            if result['attributes'] or (fixed_extents(result) is None and 'automatic_result' not in entry):
                raise ValueError('array results need allocated assumed shape or literal explicit extents')
        if result:
            output=generate.identifier(entry.get('result_argument','value'))
            if output in {a['name'] for a in args} or output==status:raise ValueError('result buffer must be a new argument')
            if 'result_capacity' in entry:
                if not result['rank'] or set(result['attributes'])!={'allocatable'}:
                    raise ValueError('result_capacity requires an allocated numeric array function result')
                if not isinstance(entry['result_capacity'],dict) or entry['result_capacity'].get('allow_unallocated') is not False:
                    raise ValueError('function result capacities require allocated results on every native return')
                selected=[dict(result,name=output,optional=False,attributes=['intent(out)','allocatable'])]
                result_capacity=forward_capacity.prepare({output:entry['result_capacity']},selected,config,dtype)
                if any(a['name'] in {b['name'] for b in args}|{output,status} for a in selected[1:]):
                    raise ValueError('result capacity sizes must have unique new names')
                args.extend(selected[1:])
            result=dict(result,name=output,intent='out',optional=False,attributes=['intent(out)'])
            args.append(result)
    elif 'result_argument' in entry or 'result_record' in entry or 'automatic_result' in entry:
        raise ValueError('result policies are function-only')
    if 'result_capacity' in entry and result_capacity is None:
        raise ValueError('result_capacity requires an allocated numeric array function result')
    if record_argument:
        if 'owned_fields' in entry['output_record']:
            raise ValueError('owned record fields currently require a function result')
        record=forward_records.prepare({k:v for k,v in entry['output_record'].items() if k!='argument'},
            record_info,tree,node,config,root,names,dtype)
        args.extend(record['arguments'])
        names.append(record_argument)
    if callbacks['adapters'] and function and not record and callbacks['has_inplace']:
        raise ValueError('paired in-place callbacks currently require a reviewed record result')
    if not native_status:
        args.append(dict(name=status,type='integer',rank=0,intent='out',optional=False,attributes=['intent(out)']))
    if len(args)!=len({a['name'] for a in args}):
        raise ValueError('bridge arguments must have distinct names')
    if name in {a['name'] for a in args}:
        raise ValueError('bridge procedure name must differ from its dummy arguments')
    optional_copies=forward_optional_arrays.prepare(entry,args,config,dtype)
    logical_inputs=forward_logical_inputs.prepare(entry,args,config)
    character_inputs=forward_character_arrays.prepare(entry,args,config)
    scalar_limits=(forward_scalar_limits.prepare(entry['scalar_limits'],args,config)
                   if 'scalar_limits' in entry else [])
    docs=entry['argument_docs'];shapes=entry['shapes']
    if optional_ranks and len({a['name'] for a in args})!=len(args):
        raise ValueError('optional rank shape arguments must not shadow result fields')
    if not isinstance(docs,dict) or set(docs)!={a['name'] for a in args}:
        raise ValueError('argument_docs must describe every bridge argument exactly')
    if not isinstance(shapes,dict) or set(shapes)!={a['name'] for a in args if a['rank']}:
        raise ValueError('shapes must describe every bridge array exactly')
    definitions={}
    for arg in args:
        dims=shapes.get(arg['name'],[])
        if not isinstance(dims,list) or len(dims)!=arg['rank']:
            raise ValueError('shape rank must agree with the selected native interface')
        for axis,dim in enumerate(dims,1):
            generate.identifier(dim)
            if dim in {a['name'] for a in args}:raise ValueError('dimensions must not shadow arguments')
            definitions.setdefault(dim,(arg['name'],axis))
    minimums=entry.get('dimension_minimums',{})
    if (not isinstance(minimums,dict) or ('dimension_minimums' in entry and not minimums)
            or set(minimums)-set(definitions)
            or any(type(v) is not int or not 0<=v<2**31 for v in minimums.values())):
        raise ValueError('dimension_minimums needs known dimensions and nonnegative C integer limits')
    if minimums and dispatch:
        raise ValueError('dimension_minimums currently requires fixed-rank arrays')
    for dim in minimums:
        argument=next(a for a in args if a['name']==definitions[dim][0])
        if argument['optional']:
            raise ValueError('dimension minimum must be defined by a required array')
    heading='    recursive subroutine '+name+'('+','.join(a['name'] for a in args)
    if len(heading)>96:
        parts=[];line='    recursive subroutine '+name+'('
        for arg in args:
            part=arg['name']+(',' if arg!=args[-1] else ')')
            if len(line)+len(part)>96:parts.append(line+' &');line='        '
            line+=part
        lines=parts+[line]
    else:lines=[heading+')']
    lines+=['        !! '+comment(entry['description'])]
    for arg,review in omitted.items():
        reason=review['reason'] if isinstance(review,dict) else review
        lines+=['        !! Native optional '+arg+' is absent: '+reason]
    for dim,(arg,axis) in definitions.items():
        lines+=['        !! @dimension '+dim+' = size('+arg+','+str(axis)+')',
                '        !! @require '+dim+' >= '+str(minimums.get(dim,0))]
    for note in entry.get('notes',[]):lines.append('        !! '+comment(note))
    for arg in args:
        lines.append(declaration(arg['name'],arg,arg['rank'],config['kind_name'],docs[arg['name']],
                                 shapes.get(arg['name']),required=arg['name']==status))
    lines+=callbacks['declarations']+capacity['declarations']+objects['declarations']+preconditions['declarations']+optional_copies['declarations']
    lines+=logical_inputs['declarations']+character_inputs['declarations']+text_buffers['declarations']
    temporary=result_capacity['actuals'][result['name']] if result_capacity else 'fb_result'
    if character_result:
        lines+=['        '+character_result['native_type']+' :: '+temporary]
    if record:lines+=record['declarations']
    lines+=forward_optional_ranks.declarations(optional_ranks,args,view_dtype,config['kind_name'])
    result_initial=[]
    if result and result['rank']:
        lines+=['        '+dtype(result,config['kind_name'])+', allocatable :: '+temporary+
                '('+','.join(':' for _ in range(result['rank']))+')']
        result_initial=['        '+result['name']+('=.false.' if result['type']=='logical' else '=0')]
        if not dispatch:lines+=result_initial
    initial=list(capacity['initial'])
    if owned_array_output:initial+=owned_array_output['initial']
    if result_capacity:initial+=result_capacity['initial']
    if dispatch:initial=result_initial+initial
    if character_result:initial+=['        '+result['name']+'=0']
    if completion:initial+=['        '+completion['argument']+'=-1']
    for n,reason in initialized.items():
        value='.false.' if next(a for a in args if a['name']==n)['type']=='logical' else '0'
        initial+=['        !! Zero-initialized native inout: '+comment(reason),'        '+n+'='+value]
    if not dispatch:lines+=callbacks['initialize']+initial
    if record:lines+=record['initial']
    if dispatch:
        lines+=['        integer :: fb_rank']
        lines+=['        integer :: '+forward_independent_ranks.variable(n) for n in dispatch_independent]
        if dispatch.get('coupled_arrays'):lines+=['        integer :: fb_group_rank']
        for a in args:
            if not a.get('runtime_array'):continue
            n=a['name'];typ=view_dtype(a,config['kind_name'])
            if typ!='logical':lines+=['        type(c_ptr) :: fb_address_'+n]
            lines+=['        '+typ+', target :: fb_dummy_'+n+'(1)']
            rule=dispatch_independent.get(n,dispatch)
            base_ranks=([dispatch['minimum_rank']] if n in dispatch_fixed else
                        range(rule['minimum_rank'],rule['maximum_rank']+1))
            for base_rank in base_ranks:
                rank=forward_dispatch.rank(dispatch,n,base_rank)
                extents='('+','.join(':' for _ in range(rank))+')' if rank else ''
                # c_f_pointer reconstructs views of the contiguous flat transport.
                # Preserve that fact when a native dummy requires contiguous storage;
                # otherwise the compiler may create unnecessary argument temporaries.
                attrs=', contiguous, pointer' if rank else ', pointer'
                lines+=['        '+typ+attrs+' :: fb_'+n+'_'+str(rank)+extents]
        lines+=callbacks['initialize']+initial
        lines+=['        '+status+'='+str(config['invalid_status'])]
        first=next(iter(dispatch['arrays'].values()))
        lines+=['        fb_rank=size('+first+')'+('-('+str(offsets[next(iter(dispatch['arrays']))])+')' if offsets.get(next(iter(dispatch['arrays'])),0) else ''),
                '        if (fb_rank<'+str(dispatch['minimum_rank'])+'.or.fb_rank>'+str(dispatch['maximum_rank'])+') return']
        for n,rule in dispatch_independent.items():
            variable=forward_independent_ranks.variable(n)
            checks=['        '+variable+'=size('+dispatch['arrays'][n]+')',
                '        if ('+variable+'<'+str(rule['minimum_rank'])+'.or.'+variable+'>'+str(rule['maximum_rank'])+') return']
            if n in dispatch_optional:
                lines+=['        '+variable+'=-1','        if (present('+n+')) then',
                        *['    '+s for s in checks],'        end if']
            else:lines+=checks
        lines+=forward_independent_ranks.group_checks(dispatch,dispatch_independent,args)
        for n,shape in dispatch['arrays'].items():
            shifted=('+'+str(offsets[n]) if offsets.get(n,0)>0 else str(offsets[n]) if offsets.get(n,0)<0 else '')
            expected=(forward_independent_ranks.variable(n) if n in dispatch_independent else
                      str(dispatch_fixed[n]) if n in dispatch_fixed else 'fb_rank'+shifted)
            checks=['        if (size('+shape+')/='+expected+') return',
                    '        if (.not.fb_valid_shape('+shape+',size('+n+'),storage_size(fb_dummy_'+n+')/8)) return']
            if view_dtype(next(a for a in args if a['name']==n),config['kind_name'])!='logical':
                checks+=['        fb_dummy_'+n+'=0','        fb_address_'+n+'=c_loc(fb_dummy_'+n+')',
                         '        if (size('+n+')>0) fb_address_'+n+'=c_loc('+n+')']
            if n in dispatch_optional:
                lines+=['        if (present('+n+')) then',*['    '+s for s in checks],'        end if']
            else:lines+=checks
    if optional_ranks:
        lines+=['        '+status+'='+str(config['invalid_status'])]
        lines+=forward_optional_ranks.checks(optional_ranks)
    if flat_shapes:
        lines+=['        '+status+'='+str(config['invalid_status'])]
        lines+=forward_flat_shapes.checks(flat_shapes)
    if fixed_checks:lines+=['        '+status+'='+str(config['invalid_status'])]
    for arg,extents,optional in fixed_checks:
        indent='            ' if optional else '        '
        if optional:lines+=['        if (present('+arg+')) then']
        for axis,extent in enumerate(extents,1):
            lines+=[indent+'if (size('+arg+','+str(axis)+')/='+str(extent)+') return']
        if optional:lines+=['        end if']
    if minimums:
        lines+=['        '+status+'='+str(config['invalid_status'])]
        for dim,minimum in minimums.items():
            arg,axis=definitions[dim]
            lines+=['        if (size('+arg+','+str(axis)+')<'+str(minimum)+') return']
    lines+=objects['prepare']
    lines+=scalar_limits
    lines+=preconditions['lines']
    lines+=optional_copies['initial']
    lines+=logical_inputs['initial']+character_inputs['initial']+text_buffers['initial']
    lines+=['        '+status+'=0']
    call=(temporary+'=' if character_result or owned_result or function and record or result and result['rank'] else result['name']+'=' if result else 'call ')
    if receiver:
        call+=objects['actuals'][receiver]+'%'+target+'('
    else:
        call+=native_alias(target)+'('
    native_actuals=dict(callbacks['actuals'],**capacity['actuals'],**objects['actuals'],
        **objects['value_actuals'],**optional_copies['actuals'],**logical_inputs['actuals'],
        **character_inputs['actuals'],**text_buffers['actuals'])
    if record_argument:native_actuals[record_argument]=temporary
    actuals=[original_names.get(n,n)+'='+native_actuals.get(n,n) for n in names]
    if optional_ranks:
        lines+=['        call fb_optional_rank_0()']
    elif dispatch:
        lines+=['        select case (fb_rank)']
        for rank in range(dispatch['minimum_rank'],dispatch['maximum_rank']+1):
            lines+=['        case ('+str(rank)+')']
            for n,shape in dispatch['arrays'].items():
                if n in dispatch_independent:continue
                native_rank=forward_dispatch.rank(dispatch,n,rank)
                if view_dtype(next(a for a in args if a['name']==n),config['kind_name'])=='logical':
                    bounds=','.join('1:'+shape+'('+str(i+1)+')' for i in range(native_rank))
                    storage=logical_inputs['actuals'].get(n,n)
                    pointer='fb_'+n+'_'+str(native_rank)+('('+bounds+')' if native_rank else '')+' => '+storage+('' if native_rank else '(1)')
                else:
                    pointer='call c_f_pointer(fb_address_'+n+',fb_'+n+'_'+str(native_rank)+(','+shape if native_rank else '')+')'
                if n in dispatch_optional:
                    lines+=['            if (present('+n+')) '+pointer]
                else:lines+=['            '+pointer]
            if dispatch_independent:
                lines+=forward_independent_ranks.emit(dispatch,dispatch_independent,rank,
                                                      args,names,native_actuals,call)
            elif dispatch_optional or dispatch_fixed or character_inputs['actuals']:
                options=[a['name'] for a in args if a['name'] in names and a['optional'] and a['rank']]
                selected=dict(native_actuals,**{n:'fb_'+n+'_'+str(forward_dispatch.rank(dispatch,n,rank))
                    for n in dispatch['arrays']})
                lines+=forward_dispatch.branches(options,names,selected,call)
            else:
                lines+=['            '+call+' &']
                for i,n in enumerate(names):
                    actual='fb_'+n+'_'+str(rank+offsets.get(n,0)) if n in dispatch['arrays'] else native_actuals.get(n,n)
                    lines+=['                '+n+'='+actual+(', &' if i<len(names)-1 else ')')]
        lines+=['        end select']
    elif not optional_copies['actuals'] and (function or record or capacity['actuals'] or entry.get('polymorphic_inputs') or character_inputs['actuals']) and any(a['optional'] and (a['rank'] or a['name'] in entry.get('polymorphic_inputs',{})) for a in args if a['name'] in names):
        optional_arrays=[a['name'] for a in args if a['name'] in names and a['optional'] and (a['rank'] or a['name'] in entry.get('polymorphic_inputs',{}))]
        if len(optional_arrays)>4:
            raise ValueError('presence-branch forwarding supports at most four optional inputs')
        # Omit absent actuals before constructing native array/class descriptors.
        # This also avoids a gfortran 17 -ftrapv null-descriptor read.
        def branch(index,selected,indent):
            if index==len(optional_arrays):
                if not selected:return [indent+call+')']
                return [indent+call+' &',*[
                    indent+'    '+original_names.get(n,n)+'='+native_actuals.get(n,n)+(', &' if i<len(selected)-1 else ')')
                    for i,n in enumerate(selected)]]
            arg=optional_arrays[index]
            return [indent+'if (present('+arg+')) then',
                *branch(index+1,selected,indent+'    '),indent+'else',
                *branch(index+1,[n for n in selected if n!=arg],indent+'    '),indent+'end if']
        lines+=branch(0,names,'        ')
    elif not actuals:lines.append('        '+call+')')
    else:
        lines+=['        '+call+' &']
        for i,arg in enumerate(actuals):lines+=['            '+arg+(', &' if i<len(actuals)-1 else ')')]
    lines+=object_status
    if completion:
        condition=(status+'>=0' if completion['completed']=='nonnegative' else
            'any('+status+'==['+','.join('(-2147483647-1)' if v==-2**31 else str(v)
                for v in completion['completed'])+'])')
        lines+=['        '+completion['argument']+'='+status,'        if ('+condition+') '+status+'=0']
    if result and result['rank'] and not result_capacity:
        status_code=str(config['invalid_status'])
        lines+=['        if ('+status+'/=0) return',
                '        '+status+'='+status_code,
                '        if (.not.allocated('+temporary+')) return',
                '        if (any(shape('+result['name']+')/=shape('+temporary+'))) return',
                '        '+result['name']+'='+temporary,'        '+status+'=0']
    if character_result:
        lines+=forward_character.finish(character_result,temporary,result['name'],status,config['invalid_status'])
    if callbacks['adapters']:
        lines+=['        if (fb_callback_failure/=0) then','            '+status+'=fb_callback_failure','            return','        end if']
    lines+=owned_output_checks
    joint_capacity=result_capacity is not None and bool(capacity['actuals'])
    if joint_capacity:
        lines+=['        if ('+status+'/=0) return',
                '        '+status+'='+str(config['invalid_status']),
                *result_capacity['metadata'],*capacity['metadata'],
                *result_capacity['checks'],*capacity['checks'],
                *result_capacity['copies'],*capacity['copies'],'        '+status+'=0']
    elif result_capacity:lines+=result_capacity['finish']
    if record:lines+=record['finish']
    if owned_result:
        if native_status:lines+=['        if ('+status+'/=0) return']
        lines+=owned_result
    joint_owned_capacity=owned_array_output is not None and bool(capacity['actuals'])
    if joint_owned_capacity:
        lines+=['        if ('+status+'/=0) return',
                '        '+status+'='+str(config['invalid_status']),
                *owned_array_output['metadata'],*capacity['metadata'],
                *owned_array_output['checks'],*capacity['checks'],
                *owned_array_output['stage'],*capacity['copies']]
    else:
        if not joint_capacity:lines+=capacity['finish']
        if owned_array_output:lines+=owned_array_output['finish']
    if objects['commit']:
        lines+=['        if ('+status+'==0) then',*['    '+s for s in objects['commit']],
                '        end if']
    helpers=(forward_independent_ranks.helper(dispatch,dispatch_independent,args,names,
                native_actuals,call,view_dtype,config['kind_name']) if dispatch_independent else [])
    if optional_ranks:
        helpers+=forward_optional_ranks.helpers(optional_ranks,args,names,native_actuals,
                                               call,view_dtype,config['kind_name'])
    if callbacks['adapters'] or helpers:lines+=['    contains',*callbacks['adapters'],*helpers]
    lines+=['    end subroutine '+name]
    lines=fortran_lines.fold(lines)
    return lines,(None if receiver else target),record,callbacks,objects


def artifacts(config,root):
    fields={'schema_version','source','native_module','module','kind_module','kind_name',
            'status_argument','invalid_status','entries','output'}
    if not isinstance(config,dict) or set(config)-{'owned_types','ownership_registry','properties','value_constructors'}!=fields or type(config['schema_version']) is not int or config['schema_version']!=1:
        raise ValueError('invalid forwarding bridge module policy')
    for key in ('native_module','module','kind_module','kind_name','status_argument'):generate.identifier(config[key])
    if config['module'] in (config['native_module'],config['kind_module']):
        raise ValueError('forwarding module must differ from its providers')
    if type(config['invalid_status']) is not int or not 1<=config['invalid_status']<2**31:
        raise ValueError('invalid_status must be a positive C integer')
    source=(root/config['source']).resolve();output=(root/config['output']).resolve()
    if source==output or output.suffix.lower()!='.f90':raise ValueError('bridge output must be a new .f90 file')
    text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('forwarding source cannot use untracked includes/preprocessing')
    registry=None;registry_outputs={}
    if 'ownership_registry' in config:
        if ('owned_types' in config or not isinstance(config['ownership_registry'],str)
                or not config['ownership_registry']):
            raise ValueError('ownership_registry must name one policy instead of local owned_types')
        registry,owned_types,registry_outputs=forward_ownership.prepare(
            root/config['ownership_registry'],root)
        if (set(registry_outputs)&{source,output}
                or registry['module'] in (config['module'],config['native_module'],config['kind_module'])):
            raise ValueError('ownership registry must differ from consumer source/output/module')
    else:
        owned_types=forward_objects.prepare(config['owned_types'],config,root) if 'owned_types' in config else {}
    tree,_=audit_parser.parse(text)
    properties=config.get('properties',[])
    if not isinstance(properties,list) or 'properties' in config and not properties:
        raise ValueError('properties must be a nonempty list when present')
    constructors=config.get('value_constructors',[])
    if not isinstance(constructors,list) or 'value_constructors' in config and not constructors:
        raise ValueError('value_constructors must be a nonempty list when present')
    if not isinstance(config['entries'],list) or not (config['entries'] or properties or constructors):
        raise ValueError('entries must be nonempty unless properties are configured')
    bodies=[];targets=set();names=set();records={};interfaces={};used_types=set();value_imports={};integer_imports={}
    completion_imports={}
    for entry in config['entries']:
        body,target,record,callbacks,objects=procedure(config,entry,tree,source,root,owned_types)
        used_types.update(objects['used'])
        for local,identity in objects.get('completion_imports',{}).items():
            if local in completion_imports and completion_imports[local]!=identity:
                raise ValueError('completion function imports collide')
            completion_imports[local]=identity
        for local,module in objects.get('integer_imports',{}).items():
            if local in integer_imports and integer_imports[local]!=module:
                raise ValueError('forward integer kind imports collide')
            integer_imports[local]=module
        for local,identity in objects['value_imports'].items():
            if local in value_imports and value_imports[local]!=identity:
                raise ValueError('value type imports collide')
            value_imports[local]=identity
        for key,lines in callbacks['interfaces'].items():
            if key in interfaces and interfaces[key]!=lines:raise ValueError('callback interfaces collide')
            interfaces[key]=lines
        for alias,provider in callbacks.get('type_imports',{}).items():
            if alias in records and records[alias]!=provider:
                raise ValueError('callback record type import aliases collide')
            records[alias]=provider
        if record:
            provider=(record['module'],record['typename'])
            if record['alias'] in records and records[record['alias']]!=provider:
                raise ValueError('record type import aliases collide')
            records[record['alias']]=provider
        if entry['name'] in names:raise ValueError('bridge names must be distinct')
        names.add(entry['name']);bodies+=body
        if target is not None:targets.add(target)
    for entry in properties:
        body,label=forward_properties.prepare(entry,config,tree,root,owned_types,comment,dtype,
                                             integer_imports=integer_imports)
        if entry['name'] in names:raise ValueError('property names must be distinct from forwarded procedures')
        names.add(entry['name']);used_types.add(label);bodies+=body
    for entry in constructors:
        body,label=forward_value_constructors.prepare(entry,config,tree,root,owned_types,comment,dtype,
                                                     completion_imports=completion_imports,
                                                     integer_imports=integer_imports)
        if entry['name'] in names:raise ValueError('constructor names must be distinct')
        names.add(entry['name']);used_types.add(label);bodies+=body
    completion_providers={}
    for module,procedure_name,provider in completion_imports.values():
        if module in completion_providers and completion_providers[module]!=provider:
            raise ValueError('completion module has inconsistent reviewed source providers')
        completion_providers[module]=provider
        if Path(provider) in {output,*registry_outputs} or registry and module==registry['module']:
            raise ValueError('completion provider must not be overwritten by generated outputs')
    lines=['! SPDX-License-Identifier: MIT','! Generated by cabi_generator; do not edit.',
           'module '+config['module'],'    use '+config['kind_module']+', only: '+config['kind_name']]
    if any(isinstance(e.get(key),dict) and 'array_size' in e[key]
           for e in config['entries'] for key in ('result_record','output_record')):
        lines+=['    use iso_fortran_env, only: fb_record_size_kind => int64']
    if any('owned_array_output' in e for e in config['entries']):
        lines+=['    use iso_fortran_env, only: fb_owned_array_size_kind => int64']
    if any('text_inputs' in e for e in config['entries']):
        lines+=['    use iso_c_binding, only: fb_text_c_char => c_char']
    if any('scalar_limits' in e for e in config['entries']):
        lines+=['    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite']
    runtime=any(any(key in e for key in ('rank_dispatch','optional_rank_inputs','flat_shape_inputs'))
                for e in config['entries'])
    limited=any('maximum_nonzero_product' in rule for e in config['entries']
                for key in ('optional_rank_inputs','flat_shape_inputs')
                for rule in e.get(key,{}).values())
    if owned_types:
        lines+=['    use iso_c_binding, only: c_loc,c_f_pointer,c_ptr,c_associated,c_null_ptr'+(',c_size_t' if runtime else '')]
        for label,spec in owned_types.items():
            if registry:
                if label not in used_types:continue
                lines+=['    use '+registry['module']+', only: '+spec['alias']+','+spec['box']]
                continue
            policy=spec['policy']
            lines+=['    use '+policy['module']+', only: '+spec['alias']+' => '+policy['type']]
    elif runtime:lines+=['    use iso_c_binding, only: c_loc,c_f_pointer,c_ptr,c_size_t']
    aliases={target:native_alias(target) for target in targets}
    if set(completion_imports)&(names|set(aliases.values())|set(records)|set(value_imports)
            |set(integer_imports)|{config['kind_name'],config['module']}):
        raise ValueError('completion function import collides with a generated name')
    for local,(module,procedure_name,provider) in sorted(completion_imports.items()):
        lines+=['    use '+module+', only: '+local+' => '+procedure_name]
    if set(integer_imports)&(names|set(aliases.values())|set(records)|set(value_imports)|{config['kind_name'],config['module']}):
        raise ValueError('integer kind import collides with a generated name')
    for local,(module,bits) in sorted(integer_imports.items()):lines+=['    use '+module+', only: '+local]
    for bits in sorted({rule[1] for rule in integer_imports.values()}):
        lines+=['    use iso_c_binding, only: fb_integer_c'+str(bits)+'_kind => c_int'+str(bits)+'_t']
    if set(value_imports)&(names|set(aliases.values())|set(records)|{config['kind_name'],config['module']}):
        raise ValueError('value type import collides with a generated name')
    for local,(module,typename) in sorted(value_imports.items()):
        lines+=['    use '+module+', only: '+local]
    if len(set(aliases.values()))!=len(aliases):raise ValueError('native import aliases collide')
    for target in sorted(targets):lines+=['    use '+config['native_module']+', only: '+aliases[target]+' => '+target]
    for alias,(module,typename) in sorted(records.items()):
        lines+=['    use '+module+', only: '+alias+' => '+typename]
    lines+=['    implicit none','    private']
    for i,(local,(module,bits)) in enumerate(sorted(integer_imports.items())):
        lines+=['    integer, parameter :: fb_integer_width_'+str(i)+' = &',
                '        1/merge(1,0,'+local+'==fb_integer_c'+str(bits)+'_kind)']
    if registry:
        if not used_types:raise ValueError('ownership registry must be used by this consumer')
        owned_definitions,factory_bodies,factory_names=[],[],[]
    else:
        if used_types!=set(owned_types):raise ValueError('owned_types contains an unused object policy')
        owned_definitions,factory_bodies,factory_names=forward_objects.definitions(owned_types,config['status_argument'])
    if names & set(factory_names):raise ValueError('owned factories collide with forwarded procedure names')
    names.update(factory_names)
    lines+=owned_definitions
    lines+=['    public :: '+name for name in sorted(names)]
    for key in sorted(interfaces):lines+=interfaces[key]
    lines+=['contains',*factory_bodies,*bodies]
    if runtime:lines+=shape_helper()
    if limited:lines+=forward_flat_shapes.helper()
    lines+=['end module '+config['module'],'']
    lines=fortran_lines.fold(lines)
    return {**registry_outputs,output:'\n'.join(lines)}


def shape_helper():
    return '''    recursive pure logical function fb_valid_shape(values,n,item_bytes) result(ok)
        !! Validate flat storage and descriptor byte-stride representability.
        !! r=size(values)>=0; n>=0; a scalar shape has r=0 and requires one element.
        integer, intent(in) :: values(:) !! shape (r); nonnegative extents in Fortran axis order
        integer, intent(in) :: n !! caller-provided flat element count
        integer, intent(in) :: item_bytes !! positive byte size of one element
        integer(c_size_t) :: count,multiplier
        integer :: i
        ok=.false.
        if (n<0.or.item_bytes<1.or.any(values<0)) return
        count=1_c_size_t
        do i=1,size(values)
            multiplier=int(max(1,values(i)),c_size_t)
            if (count>huge(count)/multiplier) return
            count=count*multiplier
        end do
        if (count>huge(count)/int(item_bytes,c_size_t)) return
        if (any(values==0)) then
            ok=n==0
        else
            ok=count==int(n,c_size_t)
        end if
    end function fb_valid_shape'''.splitlines()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path);parser.add_argument('--root',type=Path,default=Path.cwd())
    parser.add_argument('--check',action='store_true');args=parser.parse_args()
    try:
        config=json.loads(args.config.read_text(encoding='utf-8'))
        output=artifacts(config,args.root.resolve())
        for path,text in output.items():
            if path==args.config.resolve():raise ValueError('output must not overwrite policy')
            if args.check:
                if not path.exists() or path.read_text(encoding='utf-8')!=text:raise ValueError('missing or stale forwarding bridge')
            else:
                if path.exists() and 'Generated by cabi_generator; do not edit.' not in path.read_text(encoding='utf-8'):
                    raise ValueError('refusing to overwrite original source')
                path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8',newline='\n')
        print(('Checked' if args.check else 'Generated')+' forwarding bridge')
        return 0
    except (OSError,ValueError,generate.FortranSyntaxError) as error:
        print('cabi_generator forwarding: '+str(error),file=sys.stderr);return 1


if __name__=='__main__':sys.exit(main())
