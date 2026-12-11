# SPDX-License-Identifier: MIT
"""Reviewed scalar native logical outputs transported through C integer values."""


def prepare(policy,native_args):
    mapping=policy.get('logical_outputs',{})
    if (not isinstance(mapping,dict) or ('logical_outputs' in policy and not mapping)
            or set(mapping)-set(native_args)):
        raise ValueError('logical_outputs must name native scalar logical outputs')
    for arg,values in mapping.items():
        if (not isinstance(values,dict) or set(values)!={'false','true'}
                or any(type(v) is not int or not -2147483647<=v<=2147483647 for v in values.values())
                or values['false']==values['true']):
            raise ValueError('logical outputs need distinct C int false/true values')
        if arg==policy['status_argument'] or arg in policy.get('logical_inputs',{}):
            raise ValueError('logical output conflicts with status or logical input policy')
        for key in ('optional_arrays','allocatable_outputs','state_codecs','opaque_handles',
                    'callbacks','required_optional_scalars','character_inputs','optional_scalars',
                    'integer_kinds'):
            if arg in policy.get(key,{}):
                raise ValueError('logical outputs cannot have conflicting native argument policies')
    return mapping


def local(entry,arg):
    return 'cg_logical_out_'+str(list(entry['policy']['logical_outputs']).index(arg))


def declarations(entry):
    return ['        logical :: '+local(entry,arg)
            for arg in entry['policy'].get('logical_outputs',{})
            if arg not in entry.get('optional_outputs',{})]


def encode(mapping,value):
    return f"merge({mapping['true']}_c_int,{mapping['false']}_c_int,{value})"


def publish(entry):
    # Required/promoted outputs retain the native failure metadata contract.
    return [f'        {arg}='+encode(mapping,local(entry,arg))
            for arg,mapping in entry['policy'].get('logical_outputs',{}).items()
            if arg not in entry.get('optional_outputs',{})]
