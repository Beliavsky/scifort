# SPDX-License-Identifier: MIT
"""Integer/vector input with paired real scalar outputs; no numerical interpretation."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk


def is_pair(rule):return rule['signature']=='integer_and_vector_to_real_pair'


def validate(rule,module,kind):
    if type(rule['error_status']) is not int or not 1<=rule['error_status']<=2147483647:
        raise ValueError('paired-output callbacks need positive C error_status')
    bodies=[body for block in walk(module,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Subroutine_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('paired-output callback needs a local abstract subroutine')
    body=bodies[0];prefix,_,args,binding=body.content[0].items
    if prefix is not None or binding is not None or args is None or len(args.items)!=4:
        raise ValueError('paired-output callback needs integer, vector and two scalar outputs')
    names=[str(a).lower() for a in args.items]
    if len(set(names))!=4:raise ValueError('callback argument names must be distinct')
    declared={}
    for declaration in walk(body,F.Type_Declaration_Stmt):
        dtype,attributes,entities=declaration.items
        attrs={str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:declared[str(entity.items[0]).lower()]=(dtype,attrs,entity)
    for i,name in enumerate(names):
        if name not in declared:raise ValueError('explicit callback declarations required')
        dtype,attrs,entity=declared[name];shape=entity.items[1]
        expected='integer' if i==0 else f'real({kind})'
        if (str(dtype).lower().replace(' ','').replace('kind=','')!=expected
                or attrs!={f"intent({'in' if i<2 else 'out'})"} or any(entity.items[2:])
                or (i!=1 and shape is not None)
                or (i==1 and (not isinstance(shape,F.Assumed_Shape_Spec_List)
                    or len(shape.items)!=1 or str(shape.items[0])!=':'))):
            raise ValueError('paired-output callback declaration disagrees with reviewed signature')


def declaration(signature,function):
    return ['        abstract interface',
            f'            function {signature}(index,n,x,first,second,context) result(status) bind(c)',
            '                import c_int, c_double, c_ptr','                implicit none',
            '                integer(c_int), value, intent(in) :: index !! caller integer input',
            '                integer(c_int), value, intent(in) :: n !! vector length, >=0',
            '                real(c_double), intent(in) :: x(*) !! first n borrowed input values',
            '                real(c_double), intent(out) :: first !! first scalar output',
            '                real(c_double), intent(out) :: second !! second scalar output',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: status','            end function','        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name,function,rule):
    failure=str(rule['error_status'])+'_c_int'
    return [f'        recursive subroutine {name}(cg_index,cg_x,cg_first,cg_second)',
            '            integer, intent(in) :: cg_index !! caller integer input',
            '            real(cg_kind), intent(in) :: cg_x(:) !! input values; unrestricted length',
            '            real(cg_kind), intent(out) :: cg_first !! first scalar output',
            '            real(cg_kind), intent(out) :: cg_second !! second scalar output',
            '            integer(c_int) :: cg_status',
            '            cg_first=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            cg_second=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            if (cg_callback_failure /= 0_c_int) return',
            '            if (size(cg_x,kind=c_size_t) > int(huge(0_c_int),c_size_t) .or. &',
            '                cg_index < -huge(0_c_int)-1 .or. cg_index > huge(0_c_int)) then',
            f'                cg_callback_failure={failure}','                return','            end if',
            f'            cg_status={function}(int(cg_index,c_int),size(cg_x,kind=c_int),cg_x, &',
            f"                cg_first,cg_second,{rule['context']})",
            '            if (cg_status /= 0_c_int) then',
            f'                cg_callback_failure={failure}',
            '                cg_first=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '                cg_second=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            end if',f'        end subroutine {name}']
