# SPDX-License-Identifier: MIT
"""Call-scoped borrowed real-vector callback results with independent lengths."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURE = 'real_vector_and_two_reals_to_allocated_vector'


def is_output(rule):
    return rule.get('signature') == SIGNATURE


def validate(rule, module, kind):
    if type(rule['error_status']) is not int or not 0 < rule['error_status'] < 2**31:
        raise ValueError('borrowed-vector callbacks require a positive C error_status')
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Function_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('borrowed-vector callback needs a local abstract function')
    body = bodies[0]
    prefix, _, args, suffix = body.content[0].items
    if (prefix is not None or args is None or len(args.items) != 3 or suffix is None
            or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('borrowed-vector callback requires function(vector,scalar,scalar) result')
    names = [str(a).lower() for a in args.items]
    result = str(suffix.items[0]).lower()
    if len(set(names + [result])) != 4:
        raise ValueError('callback inputs and result must have distinct names')
    declarations = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attrs, entities = declaration.items
        for entity in entities.items:
            name = str(entity.items[0]).lower()
            if name in declarations:
                raise ValueError('duplicate callback declaration')
            declarations[name] = (str(dtype).lower().replace(' ', '').replace('kind=', ''),
                {str(a).lower().replace(' ', '') for a in attrs.items} if attrs else set(), entity)
    if set(declarations) != set(names + [result]):
        raise ValueError('callback requires only its explicit input/result declarations')
    for i, name in enumerate(names + [result]):
        dtype, attrs, entity = declarations[name]
        expected = {'allocatable'} if i == 3 else {'intent(in)'}
        rank = 1 if i in (0, 3) else 0
        shape = entity.items[1]
        if (dtype != 'real('+kind+')' or attrs != expected or any(entity.items[2:])
                or (not rank and shape is not None)
                or (rank and (not isinstance(shape,F.Assumed_Shape_Spec_List)
                              or len(shape.items) != 1 or str(shape.items[0]) != ':'))):
            raise ValueError('borrowed-vector callback types, ranks or ownership disagree')


def c_parameters(rule):
    return 'int, const double *, double, double, int *, const double **, void *'


def declaration(signature, function, rule):
    return ['        abstract interface',
        f'            function {signature}(n,x,first,second,count,values,context) result(status) bind(c)',
        '                import c_int,c_double,c_ptr', '                implicit none',
        '                integer(c_int),value,intent(in) :: n !! input length, >= 0',
        '                real(c_double),intent(in) :: x(*) !! borrowed input elements',
        '                real(c_double),value,intent(in) :: first !! first scalar parameter',
        '                real(c_double),value,intent(in) :: second !! second scalar parameter',
        '                integer(c_int),intent(out) :: count !! result length, >= 0 on success',
        '                type(c_ptr),intent(out) :: values !! borrowed result; nonnull when count > 0',
        '                type(c_ptr),value,intent(in) :: context !! borrowed context, possibly null',
        '                integer(c_int) :: status',
        '            end function', '        end interface',
        f'        procedure({signature}),pointer :: {function}']


def adapter(name, function, rule):
    error = str(rule['error_status'])+'_c_int'
    return [f'        recursive function {name}(cg_x,cg_first,cg_second) result(cg_result)',
        '            real(cg_kind),intent(in) :: cg_x(:) !! input vector; unrestricted length',
        '            real(cg_kind),intent(in) :: cg_first !! first scalar parameter',
        '            real(cg_kind),intent(in) :: cg_second !! second scalar parameter',
        '            real(cg_kind),allocatable :: cg_result(:)',
        '            real(c_double),pointer :: cg_data(:)',
        '            type(c_ptr) :: cg_pointer',
        '            integer(c_int) :: cg_status,cg_count',
        '            integer :: cg_allocation',
        '            allocate(cg_result(0))',
        '            if (cg_callback_failure/=0_c_int) return',
        '            if (size(cg_x,kind=c_size_t)>int(huge(0_c_int),c_size_t)) then',
        f'                cg_callback_failure={error}', '                return', '            end if',
        '            cg_count=0_c_int', '            cg_pointer=c_null_ptr',
        f'            cg_status={function}(size(cg_x,kind=c_int),cg_x,cg_first,cg_second, &',
        f"                cg_count,cg_pointer,{rule['context']})",
        '            if (cg_status/=0_c_int) then',
        f'                cg_callback_failure={error}', '                return', '            end if',
        '            if (cg_count<0_c_int) then',
        f'                cg_callback_failure={error}', '                return', '            end if',
        '            if (cg_count==0_c_int) return',
        '            if (.not.c_associated(cg_pointer)) then',
        f'                cg_callback_failure={error}', '                return', '            end if',
        '            deallocate(cg_result)',
        '            allocate(cg_result(int(cg_count)),stat=cg_allocation)',
        '            if (cg_allocation/=0) then',
        '                allocate(cg_result(0))',
        f'                cg_callback_failure={error}', '                return', '            end if',
        '            call c_f_pointer(cg_pointer,cg_data,[int(cg_count)])',
        '            cg_result=cg_data', f'        end function {name}']
