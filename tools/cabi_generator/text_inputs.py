# SPDX-License-Identifier: MIT
"""Reviewed printable-ASCII buffers; native character lengths stay in Fortran."""
import re
from fparser.two import Fortran2003 as F


def bounds(rule, fields):
    if (not isinstance(rule, dict) or set(rule)!=fields or rule.get('encoding')!='ascii'
            or type(rule['minimum_length']) is not int or type(rule['maximum_length']) is not int
            or not 0<=rule['minimum_length']<=rule['maximum_length']<2**31):
        raise ValueError('text inputs require ASCII encoding and ordered C integer length bounds')


def prepare(policy, args, identifier):
    rules=policy.get('text_inputs', {})
    if (not isinstance(rules, dict) or 'text_inputs' in policy and not rules
            or set(rules)-set(args)):
        raise ValueError('text_inputs must review native buffer arguments')
    for name, rule in rules.items():
        identifier(name)
        bounds(rule, {'encoding','kind','minimum_length','maximum_length'})
        identifier(rule['kind'])
        if name==policy['status_argument'] or any(name in policy.get(key,{}) for key in (
                'character_inputs','logical_inputs','logical_outputs','optional_arrays','optional_scalars',
                'opaque_handles','borrowed_handle_arrays','state_codecs','integer_kinds','callbacks')):
            raise ValueError('text buffers cannot combine other argument protocols')
    return rules


def validate_native(dtype, intent, entity, rule):
    kind=re.escape(rule['kind'])
    native=str(dtype).lower().replace(' ', '')
    shape=entity.items[1]
    if (intent!='in' or not re.fullmatch(r'character\((?:len=1,)?kind='+kind+r'\)', native)
            or not isinstance(shape,F.Assumed_Shape_Spec_List) or len(shape.items)!=1
            or str(shape.items[0])!=':' or any(entity.items[2:])):
        raise ValueError('text transport requires a required rank-one length-one C-character input')


def declarations(entry):
    return ['        integer :: cg_text_index_'+str(i)
            for i, _ in enumerate(entry.get('text_inputs',{}))]


def validate(entry):
    lines=[]
    status=entry['policy']['status_argument']
    invalid=str(entry['policy']['invalid_status'])+'_c_int'
    for i,(name,rule) in enumerate(entry.get('text_inputs',{}).items()):
        index='cg_text_index_'+str(i)
        lines += ['        if (size('+name+')<'+str(rule['minimum_length'])+
                  '.or.size('+name+')>'+str(rule['maximum_length'])+') then',
                  '            '+status+'='+invalid,'            return','        end if',
                  '        do '+index+'=1,size('+name+')',
                  '            if (iachar('+name+'('+index+'))<32.or. &',
                  '                iachar('+name+'('+index+'))>126) then',
                  '                '+status+'='+invalid,'                return',
                  '            end if','        end do']
    return lines
