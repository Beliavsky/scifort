# SPDX-License-Identifier: MIT
"""Reviewed rank-one borrowed opaque-pointer arrays; ownership stays with callers."""
from fparser.two import Fortran2003 as F


def prepare(policy, args, identifier, scalar_handles, codecs, callbacks, is_function):
    rules=policy.get('borrowed_handle_arrays',{})
    if (not isinstance(rules,dict) or ('borrowed_handle_arrays' in policy and not rules)
            or set(rules)-set(args) or set(rules)&(set(scalar_handles)|set(codecs))
            or rules and is_function):
        raise ValueError('borrowed_handle_arrays needs distinct subroutine inputs')
    if callbacks and set(rules)-set(policy.get('callback_input_handles',[])):
        raise ValueError('callback handle arrays require an explicit stable-input policy')
    for arg,rule in rules.items():
        identifier(arg)
        if not isinstance(rule,dict) or set(rule)!={'type','release_symbol'}:
            raise ValueError('borrowed handle arrays need type and release_symbol')
        identifier(rule['type']);identifier(rule['release_symbol'])
    return rules


def validate_native(dtype, attrs, entity):
    shape=entity.items[1]
    if (str(dtype).lower().replace(' ','')!='type(c_ptr)' or attrs!={'intent(in)'}
            or not isinstance(shape,F.Assumed_Shape_Spec_List) or len(shape.items)!=1
            or str(shape.items[0])!=':' or any(entity.items[2:])):
        raise ValueError('borrowed handle arrays require rank-one type(c_ptr) intent(in)')
