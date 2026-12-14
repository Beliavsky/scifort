# SPDX-License-Identifier: MIT
"""Reviewed synchronous scalar-real callback transport."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk


def is_scalar(rule):
    return rule['signature'] in ('real_to_real', 'real_and_vector_to_real', 'reals_to_real',
                                 'pure_reals_to_real')


def has_vector(rule):
    return rule['signature'] == 'real_and_vector_to_real'


def validate(rule, module, kind):
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Function_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('scalar callbacks need a local abstract function interface')
    body = bodies[0]
    prefix, _, arguments, suffix = body.content[0].items
    multiple=rule['signature'] in ('reals_to_real','pure_reals_to_real')
    pure=rule['signature']=='pure_reals_to_real'
    count = rule.get('arity') if multiple else 2 if has_vector(rule) else 1
    if type(count) is not int or count not in (1,2,3):
        raise ValueError('scalar callbacks support reviewed arities 1, 2 or 3')
    if multiple and count not in (2,3):
        raise ValueError('reals_to_real requires arity 2 or 3')
    prefix_valid=([str(p).lower() for p in prefix.items]==['pure'] if prefix else False) if pure else prefix is None
    if (not prefix_valid or arguments is None or len(arguments.items) != count
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('scalar callbacks require reviewed inputs, purity and result(...)')
    inputs = [str(a).lower() for a in arguments.items]
    result = str(suffix.items[0]).lower()
    vector = inputs[1] if has_vector(rule) else None
    declared = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
    for name in (*inputs, result):
        if name not in declared:
            raise ValueError('scalar callback input/result need explicit declarations')
        dtype, attrs, entity = declared[name]
        if (str(dtype).lower().replace(' ', '') not in (f'real({kind})', f'real(kind={kind})')
                or attrs != ({'intent(in)'} if name in inputs else set())
                or any(entity.items[2:])
                or (name != vector and entity.items[1] is not None)
                or (name == vector and (not isinstance(entity.items[1], F.Assumed_Shape_Spec_List)
                    or len(entity.items[1].items) != 1 or str(entity.items[1].items[0]) != ':'))):
            raise ValueError('scalar callback declarations disagree with the reviewed signature')


def declaration(signature, function, rule):
    if rule['signature'] in ('reals_to_real','pure_reals_to_real'):
        args=[f'x{i+1}' for i in range(rule['arity'])]
        purity='pure ' if rule['signature']=='pure_reals_to_real' else ''
        return ['        abstract interface',
                f"            {purity}function {signature}({', '.join(args)},context) result(value) bind(c)",
                '                import c_double, c_ptr','                implicit none',
                *[f'                real(c_double), value, intent(in) :: {a} !! scalar input {i+1}'
                  for i,a in enumerate(args)],
                '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
                '                real(c_double) :: value','            end function','        end interface',
                f'        procedure({signature}), pointer :: {function}']
    if has_vector(rule):
        return ['        abstract interface',
                f'            function {signature}(x, count, params, context) result(value) bind(c)',
                '                import c_double, c_int, c_ptr',
                '                implicit none',
                '                real(c_double), value, intent(in) :: x !! scalar input',
                '                integer(c_int), value, intent(in) :: count !! parameter count, >= 0',
                '                real(c_double), intent(in) :: params(*) !! borrowed parameters; first count entries',
                '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
                '                real(c_double) :: value',
                '            end function', '        end interface',
                f'        procedure({signature}), pointer :: {function}']
    return ['        abstract interface',
            f'            function {signature}(x, context) result(value) bind(c)',
            '                import c_double, c_ptr',
            '                implicit none',
            '                real(c_double), value, intent(in) :: x !! scalar callback input',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                real(c_double) :: value',
            '            end function', '        end interface',
            f'        procedure({signature}), pointer :: {function}']


def nullable_declaration(signature,pointer,rule):
    pure=rule['signature']=='pure_reals_to_real'
    args=['x'+str(i+1) for i in range(rule['arity'] if pure else 1)]
    return ['        abstract interface',
        '            '+('pure ' if pure else '')+'function '+signature+'('+','.join(args)+') result(value)',
        '                import cg_kind','                implicit none',
        *['                real(cg_kind), intent(in) :: '+a+' !! scalar callback input' for a in args],
        '                real(cg_kind) :: value','            end function','        end interface',
        '        procedure('+signature+'), pointer :: '+pointer]


def adapter(name, function, rule):
    if rule['signature'] in ('reals_to_real','pure_reals_to_real'):
        args=[f'cg_x{i+1}' for i in range(rule['arity'])]
        purity='pure ' if rule['signature']=='pure_reals_to_real' else ''
        return [f"        recursive {purity}function {name}({', '.join(args)}) result(cg_value)",
                *[f'            real(cg_kind), intent(in) :: {a} !! scalar input {i+1}'
                  for i,a in enumerate(args)],
                '            real(cg_kind) :: cg_value',
                f"            cg_value={function}({', '.join(args)}, {rule['context']})",
                f'        end function {name}']
    if has_vector(rule):
        return [f'        recursive function {name}(cg_x, cg_params) result(cg_value)',
                '            real(cg_kind), intent(in) :: cg_x !! scalar input',
                '            real(cg_kind), intent(in) :: cg_params(:) !! parameters; unrestricted length',
                '            real(cg_kind) :: cg_value',
                '            if (size(cg_params,kind=c_size_t) > int(huge(0_c_int),c_size_t)) then',
                '                cg_value=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
                '                return', '            end if',
                f'            cg_value={function}(cg_x,size(cg_params,kind=c_int),cg_params, &',
                f"                {rule['context']})", f'        end function {name}']
    return [f'        recursive function {name}(cg_x) result(cg_value)',
            '            real(cg_kind), intent(in) :: cg_x !! scalar callback input',
            '            real(cg_kind) :: cg_value',
            f"            cg_value={function}(cg_x,{rule['context']})",
            f'        end function {name}']
