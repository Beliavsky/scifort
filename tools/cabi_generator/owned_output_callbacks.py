# SPDX-License-Identifier: MIT
"""Synchronous scalar/array callbacks transferring independently owned handles."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURES={'real_and_array_to_owned_handle':'real',
            'real_and_complex_array_to_owned_handle':'complex'}


def is_output(rule):
    signature=rule.get('signature')
    return isinstance(signature,str) and signature in SIGNATURES


def rank(rule):
    value=rule['input_rank']
    if type(value) is not int or value not in (1,2):
        raise ValueError('owned-result callbacks require input_rank 1 or 2')
    return value


def validate(rule,module,kind):
    ir=rank(rule)
    handle=rule['result_handle']
    if (not isinstance(handle,dict) or set(handle)!={'type','release_symbol'}
            or any(not isinstance(value,str) or not re.fullmatch(r'[a-z][a-z0-9_]*',value)
                   or value.startswith('cg_') or len(value)>63 for value in handle.values())):
        raise ValueError('owned callback results require reviewed type/release_symbol identifiers')
    if type(rule['error_status']) is not int or not 1<=rule['error_status']<=2147483647:
        raise ValueError('owned-result callbacks require a positive C error_status')
    bodies=[body for block in walk(module,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Subroutine_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:
        raise ValueError('owned-result callback requires a local abstract subroutine')
    prefix,_,arguments,binding=bodies[0].content[0].items
    if prefix is not None or binding is not None or arguments is None or len(arguments.items)!=3:
        raise ValueError('owned-result callback requires non-pure subroutine(scalar,array,handle)')
    names=[str(arg).lower() for arg in arguments.items]
    if len(set(names))!=3:raise ValueError('callback arguments must be distinct')
    declared={}
    for declaration in walk(bodies[0],F.Type_Declaration_Stmt):
        dtype,attributes,entities=declaration.items
        attrs={str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:declared[str(entity.items[0]).lower()]=dtype,attrs,entity
    expected=(f'real({kind})',f'{SIGNATURES[rule["signature"]]}({kind})','type(c_ptr)')
    for i,name in enumerate(names):
        if name not in declared:raise ValueError('explicit callback argument declarations required')
        dtype,attrs,entity=declared[name]
        shape=entity.items[1]
        if (str(dtype).lower().replace(' ','').replace('kind=','')!=expected[i]
                or attrs!={f"intent({'out' if i==2 else 'in'})"} or any(entity.items[2:])
                or (i!=1 and shape is not None)
                or (i==1 and (not isinstance(shape,F.Assumed_Shape_Spec_List)
                    or len(shape.items)!=ir or any(str(s)!=':' for s in shape.items)))):
            raise ValueError('owned-result callback declaration disagrees with reviewed types/rank/intents')


def c_parameters(rule):
    return ', '.join(['double',*(['int']*rank(rule)),'const double *','void **','void *'])


def declaration(signature,function,rule):
    dims=[f'nx{i+1}' for i in range(rank(rule))]
    return ['        abstract interface',
        f"            function {signature}({','.join(['scalar',*dims,'x','owner','context'])}) result(status) bind(c)",
        '                import c_int,c_double,c_ptr',
        '                implicit none',
        '                real(c_double), value, intent(in) :: scalar !! scalar input',
        *[f'                integer(c_int), value, intent(in) :: {dim} !! logical input extent, >=0' for dim in dims],
        '                real(c_double), intent(in) :: x(*) !! borrowed elements; complex values use component pairs',
        '                type(c_ptr), intent(inout) :: owner !! null on entry; new independent owner on success',
        '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
        '                integer(c_int) :: status',
        '            end function','        end interface',
        f'        procedure({signature}), pointer :: {function}']


def adapter(name,function,rule):
    ir=rank(rule)
    category=SIGNATURES[rule['signature']]
    complex_input=category=='complex'
    failure=str(rule['error_status'])+'_c_int'
    lines=[f'        recursive subroutine {name}(cg_scalar,cg_x,cg_owner)',
        '            real(cg_kind), intent(in) :: cg_scalar !! scalar input',
        f"            {category}(cg_kind), intent(in) :: cg_x({','.join([':']*ir)}) !! unrestricted input extents",
        '            type(c_ptr), intent(out) :: cg_owner !! new owner; native consumer must release or publish it',
        '            type(c_ptr) :: cg_candidate',
        '            integer(c_int) :: cg_status,cg_release_status']
    if complex_input:
        lines += [f"            real(c_double), allocatable :: cg_pairs({','.join([':']*(ir+1))})",
                  '            integer :: cg_allocation_status']
    lines += ['            cg_owner=c_null_ptr','            if (cg_callback_failure /= 0_c_int) return']
    for axis in (None,*range(1,ir+1)):
        size='size(cg_x,'+('' if axis is None else f'dim={axis},')+'kind=c_size_t)'
        limit='int(huge(0_c_int),c_size_t)'+('/2_c_size_t' if axis is None and complex_input else '')
        lines += [f'            if ({size} > {limit}) then',
                  f'                cg_callback_failure={failure}',
                  '                return','            end if']
    if complex_input:
        dims=','.join(f'size(cg_x,{i+1})' for i in range(ir))
        section=','.join([':']*ir)
        lines += [f'            allocate(cg_pairs(2,{dims}),stat=cg_allocation_status)',
                  '            if (cg_allocation_status /= 0) then',
                  f'                cg_callback_failure={failure}',
                  '                return','            end if',
                  f'            cg_pairs(1,{section})=real(cg_x,kind=c_double)',
                  f'            cg_pairs(2,{section})=aimag(cg_x)']
    dims=','.join(f'size(cg_x,dim={i+1},kind=c_int)' for i in range(ir))
    lines += ['            cg_candidate=c_null_ptr',
              f'            cg_status={function}(cg_scalar,{dims}, &',
              f"                {'cg_pairs' if complex_input else 'cg_x'},cg_candidate,{rule['context']})",
              '            if (cg_status /= 0_c_int .or. .not. c_associated(cg_candidate)) then',
              f'                cg_callback_failure={failure}',
              '                if (c_associated(cg_candidate)) then',
              f"                    call {rule['result_handle']['release_symbol']}(cg_candidate,cg_release_status)",
              '                end if','                return','            end if',
              '            cg_owner=cg_candidate',f'        end subroutine {name}']
    return lines
