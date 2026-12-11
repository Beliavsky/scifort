# SPDX-License-Identifier: MIT
"""Reviewed literal explicit-shape native inputs and their portable C extents."""
from fparser.two import Fortran2003 as F


def prepare(policy,native_args,identifier):
    mapping=policy.get('explicit_input_shapes',{})
    if (not isinstance(mapping,dict) or ('explicit_input_shapes' in policy and not mapping)
            or set(mapping)-set(native_args)):
        raise ValueError('explicit_input_shapes must map native inputs to literal extents')
    for arg,extents in mapping.items():
        identifier(arg)
        if (not isinstance(extents,list) or not 1<=len(extents)<=15
                or any(type(n) is not int or not 0<=n<=2147483647 for n in extents)):
            raise ValueError('explicit input extents must be nonnegative C ints, rank one through fifteen')
    return mapping


def validate_native(mapping,arg,intent,shape):
    if arg not in mapping:return False
    actual=[]
    if intent=='in' and isinstance(shape,F.Explicit_Shape_Spec_List):
        for extent in shape.items:
            lower,upper=extent.items
            text=str(upper)
            if lower is not None or not text.isdecimal():break
            actual.append(int(text))
    if actual!=mapping[arg]:
        raise ValueError('explicit_input_shapes requires exact literal native input extents with default lower bounds')
    return True


def dimensions(mapping,shapes,minimums):
    fixed={}
    for arg,extents in mapping.items():
        for dim,value in zip(shapes[arg],extents):
            if dim in fixed and fixed[dim]!=value:
                raise ValueError('explicit input arrays impose conflicting dimension extents')
            if minimums[dim]>value:
                raise ValueError('explicit input extent is below the configured dimension minimum')
            fixed[dim]=value
    return fixed
