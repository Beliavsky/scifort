# SPDX-License-Identifier: MIT
"""Non-pure complex scalar function callbacks without a C complex return ABI."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURES = ('complex_to_complex', 'complex_and_integer_to_complex')


def is_complex(rule):
    return rule.get('signature') in SIGNATURES


def has_integer(rule):
    return rule['signature'] == 'complex_and_integer_to_complex'


def validate(rule, module, kind):
    if type(rule['error_status']) is not int or not 1 <= rule['error_status'] <= 2147483647:
        raise ValueError('complex callbacks require positive C error_status')
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Function_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('complex callbacks require a local abstract function interface')
    body = bodies[0]
    prefix, name, arguments, suffix = body.content[0].items
    normalized = lambda value: str(value).lower().replace(' ', '').replace('kind=', '')
    typed = prefix is not None and [normalized(p) for p in prefix.items] == [f'complex({kind})']
    if (prefix is not None and not typed or arguments is None
            or len(arguments.items) != (2 if has_integer(rule) else 1)
            or suffix is not None and suffix.items[1] is not None):
        raise ValueError('complex callbacks require a non-pure scalar complex function')
    inputs = [str(a).lower() for a in arguments.items]
    if len(set(inputs)) != len(inputs):
        raise ValueError('complex callback input names must be distinct')
    result = str(suffix.items[0] if suffix is not None and suffix.items[0] is not None else name).lower()
    if result in inputs:
        raise ValueError('complex callback result must be distinct from inputs')
    declared = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
    if typed and result in declared or not typed and result not in declared:
        raise ValueError('complex callback result type must be declared exactly once')
    for index, argument in enumerate(inputs + ([] if typed else [result])):
        if argument not in declared:
            raise ValueError('complex callback inputs/results need explicit declarations')
        dtype, attrs, entity = declared[argument]
        expected = 'integer' if index == 1 and argument in inputs else f'complex({kind})'
        if (normalized(dtype) != expected
                or attrs != ({'intent(in)'} if argument in inputs else set())
                or any(entity.items[1:])):
            raise ValueError('complex callback declaration disagrees with reviewed signature')


def c_parameters(rule):
    return 'double, double, '+('int, ' if has_integer(rule) else '')+'double *, double *, void *'


def declaration(signature, function, rule):
    order = ['                integer(c_int), value, intent(in) :: order !! native integer input'] if has_integer(rule) else []
    return ['        abstract interface',
            f"            function {signature}(xr,xi,{('order,' if has_integer(rule) else '')}yr,yi,context) &",
            '                result(status) bind(c)',
            '                import c_int, c_double, c_ptr', '                implicit none',
            '                real(c_double), value, intent(in) :: xr !! input real component',
            '                real(c_double), value, intent(in) :: xi !! input imaginary component',
            *order,
            '                real(c_double), intent(out) :: yr !! result real component',
            '                real(c_double), intent(out) :: yi !! result imaginary component',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: status', '            end function',
            '        end interface', f'        procedure({signature}), pointer :: {function}']


def native_inputs(rule, indent):
    return [indent+'complex(cg_kind), intent(in) :: cg_x !! complex input'] + (
        [indent+'integer, intent(in) :: cg_order !! native integer input'] if has_integer(rule) else [])


def nullable_declaration(signature, pointer, rule):
    return ['        abstract interface',
            f"            function {signature}(cg_x{',cg_order' if has_integer(rule) else ''}) result(cg_value)",
            '                import cg_kind', '                implicit none',
            *native_inputs(rule,'                '),
            '                complex(cg_kind) :: cg_value', '            end function',
            '        end interface', f'        procedure({signature}), pointer :: {pointer}']


def adapter(name, function, rule):
    return [f"        recursive function {name}(cg_x{',cg_order' if has_integer(rule) else ''}) result(cg_value)",
            *native_inputs(rule,'            '),
            '            complex(cg_kind) :: cg_value',
            '            real(c_double) :: cg_real,cg_imag', '            integer(c_int) :: cg_status',
            '            cg_real=ieee_value(0.0_c_double,ieee_quiet_nan)',
            '            cg_imag=cg_real', '            cg_value=cmplx(cg_real,cg_imag,kind=cg_kind)',
            '            if (cg_callback_failure /= 0_c_int) return',
            f'            cg_status={function}(real(cg_x,c_double),aimag(cg_x), &',
            f"                {'int(cg_order,c_int),' if has_integer(rule) else ''}cg_real,cg_imag,{rule['context']})",
            '            if (cg_status /= 0_c_int) then',
            f"                cg_callback_failure={rule['error_status']}_c_int",
            '                return', '            end if',
            '            cg_value=cmplx(cg_real,cg_imag,kind=cg_kind)', f'        end function {name}']
