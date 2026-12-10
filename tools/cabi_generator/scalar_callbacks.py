# SPDX-License-Identifier: MIT
"""Reviewed synchronous scalar-real callback transport."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk


def is_scalar(rule):
    return rule['signature'] == 'real_to_real'


def validate(rule, module, kind):
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Function_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('scalar callbacks need a local abstract function interface')
    body = bodies[0]
    prefix, _, arguments, suffix = body.content[0].items
    if (prefix is not None or arguments is None or len(arguments.items) != 1
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('real_to_real requires a non-pure scalar function with result(...)')
    argument, result = str(arguments.items[0]).lower(), str(suffix.items[0]).lower()
    declared = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
    for name in (argument, result):
        if name not in declared:
            raise ValueError('scalar callback input/result need explicit declarations')
        dtype, attrs, entity = declared[name]
        if (str(dtype).lower().replace(' ', '') not in (f'real({kind})', f'real(kind={kind})')
                or attrs != ({'intent(in)'} if name == argument else set())
                or any(entity.items[1:])):
            raise ValueError('scalar callback declarations disagree with real_to_real')


def declaration(signature, function):
    return ['        abstract interface',
            f'            function {signature}(x, context) result(value) bind(c)',
            '                import c_double, c_ptr',
            '                implicit none',
            '                real(c_double), value, intent(in) :: x !! scalar callback input',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                real(c_double) :: value',
            '            end function', '        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name, function, rule):
    return [f'        recursive function {name}(cg_x) result(cg_value)',
            '            real(cg_kind), intent(in) :: cg_x !! scalar callback input',
            '            real(cg_kind) :: cg_value',
            f"            cg_value={function}(cg_x,{rule['context']})",
            f'        end function {name}']
