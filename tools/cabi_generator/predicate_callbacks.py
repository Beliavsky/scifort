# SPDX-License-Identifier: MIT
"""Synchronous complex-scalar predicates with portable C integer decisions."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURES = {'complex_to_logical': 1, 'two_complex_to_logical': 2}


def is_predicate(rule):
    signature = rule.get('signature')
    return isinstance(signature,str) and signature in SIGNATURES


def validate(rule, module, kind):
    if type(rule['error_status']) is not int or not 1 <= rule['error_status'] <= 2147483647:
        raise ValueError('predicate callbacks require positive C error_status')
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Function_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('predicate callbacks require a local abstract function interface')
    body = bodies[0]
    prefix, name, arguments, suffix = body.content[0].items
    # Both LOGICAL FUNCTION f(z) and FUNCTION f(z) RESULT(value) are supported.
    typed = prefix is not None and [str(p).lower() for p in prefix.items] == ['logical']
    if (prefix is not None and not typed or arguments is None
            or len(arguments.items) != SIGNATURES[rule['signature']]
            or suffix is not None and suffix.items[1] is not None):
        raise ValueError('predicate callbacks require non-pure complex scalar inputs and logical result')
    inputs = [str(a).lower() for a in arguments.items]
    if len(set(inputs)) != len(inputs):
        raise ValueError('predicate callback input names must be distinct')
    result = str(suffix.items[0] if suffix is not None and suffix.items[0] is not None else name).lower()
    declarations = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declarations[str(entity.items[0]).lower()] = (dtype, attrs, entity)
    if typed and result in declarations:
        raise ValueError('predicate result type must be declared exactly once')
    if not typed and result not in declarations:
        raise ValueError('predicate callback needs an explicit logical result')
    for argument in inputs + ([] if typed else [result]):
        if argument not in declarations:
            raise ValueError('predicate callback inputs need explicit declarations')
        dtype, attrs, entity = declarations[argument]
        expected = f'complex({kind})' if argument in inputs else 'logical'
        if (str(dtype).lower().replace(' ', '').replace('kind=', '') != expected
                or attrs != ({'intent(in)'} if argument in inputs else set())
                or any(entity.items[1:])):
            raise ValueError('predicate callback declaration disagrees with reviewed signature')


def declaration(signature, function, rule):
    arguments = [f'x{i+1}_{part}' for i in range(SIGNATURES[rule['signature']])
                 for part in ('real', 'imag')]
    return ['        abstract interface',
            f"            function {signature}({','.join(arguments)},context) result(value) bind(c)",
            '                import c_int, c_double, c_ptr', '                implicit none',
            *[f'                real(c_double), value, intent(in) :: {a} !! complex input component'
              for a in arguments],
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: value', '            end function',
            '        end interface', f'        procedure({signature}), pointer :: {function}']


def nullable_declaration(signature, pointer, rule):
    arguments = [f'x{i+1}' for i in range(SIGNATURES[rule['signature']])]
    return ['        abstract interface',
            f"            logical function {signature}({','.join(arguments)}) result(cg_value)",
            '                import cg_kind', '                implicit none',
            *[f'                complex(cg_kind), intent(in) :: {a} !! complex value to classify'
              for a in arguments],
            '            end function', '        end interface',
            f'        procedure({signature}), pointer :: {pointer}']


def adapter(name, function, rule):
    arguments = [f'cg_x{i+1}' for i in range(SIGNATURES[rule['signature']])]
    components = [part for arg in arguments for part in (f'real({arg},c_double)', f'aimag({arg})')]
    return [f"        recursive function {name}({','.join(arguments)}) result(cg_value)",
            *[f'            complex(cg_kind), intent(in) :: {a} !! complex value to classify'
              for a in arguments],
            '            logical :: cg_value', '            integer(c_int) :: cg_decision',
            '            cg_value=.false.',
            '            if (cg_callback_failure /= 0_c_int) return',
            f"            cg_decision={function}( &",
            '                '+','.join(components)+', &', f"                {rule['context']})",
            '            if (cg_decision /= 0_c_int .and. cg_decision /= 1_c_int) then',
            f"                cg_callback_failure={rule['error_status']}_c_int",
            '                return', '            end if',
            '            cg_value=cg_decision == 1_c_int', f'        end function {name}']
