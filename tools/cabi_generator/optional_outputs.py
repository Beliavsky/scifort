# SPDX-License-Identifier: MIT
"""Presence-controlled native optional numeric outputs with staged publication."""
import logical_outputs


def local(entry,arg):
    return 'cg_optional_out_'+str(list(entry['optional_outputs']).index(arg))


def count(entry,arg):
    name='cg_count_'+arg
    return name if len(name)<=63 else 'cg_count_'+str(entry['args'].index(arg))


def prepare(policy,native_args,identifier):
    mapping=policy.get('optional_outputs',{})
    if (not isinstance(mapping,dict) or ('optional_outputs' in policy and not mapping)
            or set(mapping)-set(native_args)):
        raise ValueError('optional_outputs must map native outputs to distinct presence flags')
    for arg,flag in mapping.items():
        identifier(arg);identifier(flag)
        if arg==policy['status_argument'] or any(isinstance(policy.get(key), (dict,list)) and arg in policy[key] for key in (
                'optional_arrays','allocatable_outputs','logical_inputs','state_codecs',
                'opaque_handles','callbacks','required_optional_scalars','character_inputs','optional_scalars')):
            raise ValueError('optional outputs cannot have conflicting native argument policies')
    return mapping


def validate(mapping,metadata):
    for arg in mapping:
        info=metadata.get(arg,{})
        if (info.get('intent')!='out' or not info.get('optional')
                or info.get('category') not in ('real','integer','complex')
                or not 0<=info.get('rank',-1)<=15):
            raise ValueError('optional outputs require numeric optional intent(out) scalars/arrays')


def declarations(entry):
    lines=[]
    for arg in entry.get('optional_outputs',{}):
        info=entry['metadata'][arg];bits=info.get('integer_bits')
        dtype=(f"{info['category']}(cg_kind)" if info['category']!='integer' else
               f'integer(c_int{bits}_t)' if bits else 'integer')
        if arg in entry['policy'].get('logical_outputs',{}):dtype='logical'
        shape='('+','.join([':']*info['rank'])+')' if info['rank'] else ''
        lines += [f'        {dtype}, allocatable :: {local(entry,arg)}{shape}']
    if entry.get('optional_outputs'):lines += ['        integer :: cg_optional_allocation_status']
    return lines


def allocate(entry):
    lines=[]
    for arg,flag in entry.get('optional_outputs',{}).items():
        shape='('+','.join(entry['policy']['shapes'][arg])+')' if entry['metadata'][arg]['rank'] else ''
        lines += [f'        if ({flag} == 1_c_int) then',
                  f'            allocate({local(entry,arg)}{shape},stat=cg_optional_allocation_status)',
                  '            if (cg_optional_allocation_status /= 0) then',
                  f"                {entry['policy']['status_argument']}={entry['policy']['output_error_status']}_c_int",
                  '                return','            end if','        end if']
    return lines


def publish(entry):
    lines=[];status=entry['policy']['status_argument']
    for arg,flag in entry.get('optional_outputs',{}).items():
        info=entry['metadata'][arg]
        variable=local(entry,arg)
        lines += [f'        if ({status} == 0_c_int .and. {flag} == 1_c_int) then']
        if arg in entry['policy'].get('logical_outputs',{}):
            lines += [f'            {arg}='+logical_outputs.encode(entry['policy']['logical_outputs'][arg],variable)]
        elif info['category']=='complex':
            if not info['rank']:
                lines += [f'            {arg}(1)=real({variable},c_double)',
                          f'            {arg}(2)=aimag({variable})']
            elif info['rank']==15:
                length=count(entry,arg)
                lines += [f'            {arg}(1:2*{length}:2)= &',
                          f'                reshape(real({variable},c_double),[{length}])',
                          f'            {arg}(2:2*{length}:2)= &',
                          f'                reshape(aimag({variable}),[{length}])']
            else:
                section=','.join([':']*info['rank'])
                lines += [f'            {arg}(1,{section})=real({variable},c_double)',
                          f'            {arg}(2,{section})=aimag({variable})']
        else:lines += [f'            {arg}={variable}']
        lines += ['        end if']
    return lines
