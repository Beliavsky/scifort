# SPDX-License-Identifier: MIT
"""Preserve PRESENT for numeric, mapped logical and enum-character scalars."""
import complex_scalars
import character_inputs as character_support


def prepare(policy,native_args,identifier):
    mapping=policy.get('optional_scalars',{})
    if (not isinstance(mapping,dict) or ('optional_scalars' in policy and not mapping)
            or set(mapping)-set(native_args)):
        raise ValueError('optional_scalars must map native scalar inputs to distinct presence flags')
    for arg,flag in mapping.items():
        identifier(arg);identifier(flag)
        if arg==policy['status_argument'] or any(isinstance(policy.get(key), (dict,list)) and arg in policy[key] for key in (
                'optional_arrays','optional_outputs','required_optional_scalars',
                'opaque_handles','state_codecs','callbacks','allocatable_outputs')):
            raise ValueError('optional scalar inputs cannot have conflicting argument policies')
    return mapping


def validate(mapping,metadata):
    for arg in mapping:
        info=metadata.get(arg,{})
        if (info.get('intent')!='in' or info.get('rank')!=0 or not info.get('optional')
                or info.get('category') not in ('real','integer','complex','logical')):
            raise ValueError('optional scalars require native optional numeric/logical or enum-character intent(in)')


def local(entry,arg):
    if arg in entry.get('character_inputs',{}):return character_support.local(entry,arg)
    return 'cg_optional_scalar_'+str(list(entry['optional_scalars']).index(arg))


def declarations(entry):
    lines=[]
    for arg in entry.get('optional_scalars',{}):
        if arg in entry.get('character_inputs',{}):continue
        info=entry['metadata'][arg];bits=info.get('integer_bits')
        dtype=('logical' if info['category']=='logical' else
               f"{info['category']}(cg_kind)" if info['category']!='integer' else
               f'integer(c_int{bits}_t)' if bits else 'integer')
        lines += [f'        {dtype}, allocatable :: {local(entry,arg)}']
    return lines


def allocate(entry):
    lines=[]
    for arg,flag in entry.get('optional_scalars',{}).items():
        if arg in entry.get('character_inputs',{}):continue
        category=entry['metadata'][arg]['category']
        source=(complex_scalars.local(entry,arg) if category=='complex' else
                'cg_logical_'+arg if category=='logical' else arg)
        lines += [f'        if ({flag} == 1_c_int) then',
                  f'            allocate({local(entry,arg)},source= &',
                  f'                {source})','        end if']
    return lines
