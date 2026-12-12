# SPDX-License-Identifier: MIT
"""Reviewed integer enums selecting native scalar character inputs."""
import re


def local(entry,arg):
    return 'cg_character_'+str(list(entry['character_inputs']).index(arg))


def prepare(policy,native_args,identifier):
    mappings=policy.get('character_inputs',{})
    if (not isinstance(mappings,dict) or ('character_inputs' in policy and not mappings)
            or set(mappings)-set(native_args)):
        raise ValueError('character_inputs must map native arguments to reviewed enum choices')
    for arg,choices in mappings.items():
        identifier(arg)
        if (not isinstance(choices,dict) or not 1<=len(choices)<=256
                or any(not isinstance(text,str) or not 1<=len(text)<=128
                       or any(not 32<=ord(c)<=126 for c in text)
                       or type(value) is not int or not -(2**31)<=value<2**31
                       for text,value in choices.items())
                or len(set(choices.values()))!=len(choices)):
            raise ValueError('character choices require distinct C ints and nonempty printable ASCII literals')
        if arg==policy['status_argument'] or any(isinstance(policy.get(key), (dict,list)) and arg in policy[key] for key in (
                'logical_inputs','optional_arrays','optional_outputs','required_optional_scalars',
                'callbacks','state_codecs','opaque_handles','integer_kinds','allocatable_outputs')):
            raise ValueError('character inputs cannot have conflicting argument policies')
    return mappings


def validate_native(dtype,intent,entity,choices):
    text=str(dtype).lower().replace(' ','')
    fixed=re.fullmatch(r'character\((?:len=)?([0-9]+)\)',text)
    if (intent!='in' or any(entity.items[1:])
            or text not in ('character(*)','character(len=*)') and fixed is None):
        raise ValueError('character enum inputs require scalar default-kind character intent(in)')
    if fixed and any(len(choice)!=int(fixed[1]) for choice in choices):
        raise ValueError('character enum choices must match the exact fixed native length')


def declarations(entry):
    return [f'        character(len=:), allocatable :: {local(entry,arg)}'
            for arg in entry.get('character_inputs',{})]


def decode(entry):
    lines=[]
    for arg,choices in entry.get('character_inputs',{}).items():
        start=len(lines)
        lines += [f'        select case ({arg})']
        for text,value in choices.items():
            # Spell the most negative C int without an out-of-range positive literal.
            literal='(-2147483647_c_int-1_c_int)' if value==-(2**31) else str(value)+'_c_int'
            lines += [f'        case ({literal})',f'            {local(entry,arg)}= &']
            pieces=[text[i:i+32] for i in range(0,len(text),32)]
            lines += ["                '"+piece.replace("'","''")+"'"+
                      (' // &' if i<len(pieces)-1 else '') for i,piece in enumerate(pieces)]
        lines += ['        case default',
                  f"            {entry['policy']['status_argument']}={entry['policy']['invalid_status']}_c_int",
                  '            return','        end select']
        flag=entry.get('optional_scalars',{}).get(arg)
        if flag:
            lines[start:]=[f'        if ({flag} == 1_c_int) then',*[
                '    '+line for line in lines[start:]],'        end if']
    return lines
