# SPDX-License-Identifier: MIT
"""Real scalar/vector inputs and caller-sized vector-output callback transport."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk


def is_output(rule):
    return rule['signature'] in ('real_to_real_vector','real_vector_to_real_vector')


def validate(rule,module,kind):
    if type(rule['error_status']) is not int or not 1<=rule['error_status']<=2147483647:
        raise ValueError('vector-output callbacks need a positive C error_status')
    bodies=[body for block in walk(module,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Subroutine_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('vector-output callback needs a local abstract subroutine')
    body=bodies[0];prefix,_,args,binding=body.content[0].items
    if prefix is not None or binding is not None or args is None or len(args.items)!=2:
        raise ValueError('vector-output callback must be non-pure subroutine(input,output_vector)')
    scalar,output=[str(a).lower() for a in args.items]
    vector_input=rule['signature']=='real_vector_to_real_vector'
    declared={}
    for declaration in walk(body,F.Type_Declaration_Stmt):
        dtype,attributes,entities=declaration.items
        attrs={str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:declared[str(entity.items[0]).lower()]=(dtype,attrs,entity)
    for name,intent in ((scalar,'in'),(output,'out')):
        if name not in declared:raise ValueError('callback arguments need explicit declarations')
        dtype,attrs,entity=declared[name];shape=entity.items[1]
        if (str(dtype).lower().replace(' ','').replace('kind=','')!=f'real({kind})'
                or attrs!={f'intent({intent})'} or any(entity.items[2:])
                or (name==scalar and not vector_input and shape is not None)
                or ((name==output or vector_input) and (not isinstance(shape,F.Assumed_Shape_Spec_List)
                    or len(shape.items)!=1 or str(shape.items[0])!=':'))):
            raise ValueError('vector-output callback declaration disagrees with reviewed signature')


def declaration(signature,function,rule):
    if rule['signature']=='real_vector_to_real_vector':
        return ['        abstract interface',
                f'            function {signature}(nx,x,ny,values,context) result(status) bind(c)',
                '                import c_int, c_double, c_ptr',
                '                implicit none',
                '                integer(c_int), value, intent(in) :: nx !! input length, >=0',
                '                real(c_double), intent(in) :: x(*) !! first nx borrowed input values',
                '                integer(c_int), value, intent(in) :: ny !! output length, >=0',
                '                real(c_double), intent(out) :: values(*) !! first ny entries to fill',
                '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
                '                integer(c_int) :: status',
                '            end function','        end interface',
                f'        procedure({signature}), pointer :: {function}']
    return ['        abstract interface',
            f'            function {signature}(x,count,values,context) result(status) bind(c)',
            '                import c_int, c_double, c_ptr',
            '                implicit none',
            '                real(c_double), value, intent(in) :: x !! scalar input',
            '                integer(c_int), value, intent(in) :: count !! requested output length, >=0',
            '                real(c_double), intent(out) :: values(*) !! first count entries to fill',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: status',
            '            end function','        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name,function,rule):
    failure=str(rule['error_status'])+'_c_int'
    vector_input=rule['signature']=='real_vector_to_real_vector'
    lines = [f'        recursive subroutine {name}(cg_x,cg_values)',
            ('            real(cg_kind), intent(in) :: cg_x(:) !! inputs; unrestricted length' if vector_input else
             '            real(cg_kind), intent(in) :: cg_x !! scalar input'),
            '            real(cg_kind), intent(out) :: cg_values(:) !! outputs; unrestricted length',
            '            integer(c_int) :: cg_status',
            '            cg_values=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            if (cg_callback_failure /= 0_c_int) return',
            '            if (size(cg_values,kind=c_size_t) > int(huge(0_c_int),c_size_t)) then',
            f'                cg_callback_failure={failure}', '                return','            end if',
            *((['            if (size(cg_x,kind=c_size_t) > int(huge(0_c_int),c_size_t)) then',
                f'                cg_callback_failure={failure}', '                return', '            end if'])
              if vector_input else []),
            (f'            cg_status={function}(size(cg_x,kind=c_int),cg_x,size(cg_values,kind=c_int),cg_values, &'
             if vector_input else f'            cg_status={function}(cg_x,size(cg_values,kind=c_int),cg_values, &'),
            f"                {rule['context']})",
            '            if (cg_status /= 0_c_int) then',
            f'                cg_callback_failure={failure}',
            '                cg_values=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            end if',f'        end subroutine {name}']

    return lines
