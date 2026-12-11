# SPDX-License-Identifier: MIT
"""Scalar plus real array input and real array output, with explicit C extents."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk


SIGNATURE = 'real_and_array_to_real_array'


def is_output(rule):
    return rule.get('signature') == SIGNATURE


def ranks(rule):
    values = rule['input_rank'], rule['output_rank']
    if any(type(rank) is not int or rank not in (1, 2) for rank in values):
        raise ValueError('scalar/array callbacks require input_rank and output_rank 1 or 2')
    return values


def validate(rule, module, kind):
    input_rank, output_rank = ranks(rule)
    if type(rule['error_status']) is not int or not 1 <= rule['error_status'] <= 2147483647:
        raise ValueError('array-output callbacks need a positive C error_status')
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Subroutine_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('array-output callback needs a local abstract subroutine')
    body = bodies[0]
    prefix, _, arguments, binding = body.content[0].items
    if prefix is not None or binding is not None or arguments is None or len(arguments.items) != 3:
        raise ValueError('array-output callback needs non-pure subroutine(scalar, input, output)')
    names = [str(arg).lower() for arg in arguments.items]
    if len(set(names)) != 3:
        raise ValueError('callback argument names must be distinct')
    declared = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declared[str(entity.items[0]).lower()] = dtype, attrs, entity
    for index, (name, rank) in enumerate(zip(names, (0, input_rank, output_rank))):
        if name not in declared:
            raise ValueError('explicit callback declarations required')
        dtype, attrs, entity = declared[name]
        shape = entity.items[1]
        if (str(dtype).lower().replace(' ', '').replace('kind=', '') != f'real({kind})'
                or attrs != {f"intent({'out' if index == 2 else 'in'})"}
                or any(entity.items[2:])
                or (not rank and shape is not None)
                or (rank and (not isinstance(shape, F.Assumed_Shape_Spec_List)
                    or len(shape.items) != rank or any(str(s) != ':' for s in shape.items)))):
            raise ValueError('array-output callback declaration disagrees with reviewed ranks/intents')


def c_parameters(rule):
    input_rank, output_rank = ranks(rule)
    return ', '.join(['double', *(['int'] * input_rank), 'const double *',
                      *(['int'] * output_rank), 'double *', 'void *'])


def declaration(signature, function, rule):
    input_rank, output_rank = ranks(rule)
    inputs = [f'nx{i+1}' for i in range(input_rank)]
    outputs = [f'ny{i+1}' for i in range(output_rank)]
    args = ['scalar', *inputs, 'x', *outputs, 'y', 'context']
    return ['        abstract interface',
            f"            function {signature}({','.join(args)}) result(status) bind(c)",
            '                import c_int, c_double, c_ptr',
            '                implicit none',
            '                real(c_double), value, intent(in) :: scalar !! scalar input',
            *[f'                integer(c_int), value, intent(in) :: {a} !! input extent {i+1}, >=0'
              for i, a in enumerate(inputs)],
            '                real(c_double), intent(in) :: x(*) !! borrowed column-major input elements',
            *[f'                integer(c_int), value, intent(in) :: {a} !! output extent {i+1}, >=0'
              for i, a in enumerate(outputs)],
            '                real(c_double), intent(out) :: y(*) !! borrowed column-major output elements',
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: status',
            '            end function', '        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name, function, rule):
    input_rank, output_rank = ranks(rule)
    failure = str(rule['error_status']) + '_c_int'
    lines = [f'        recursive subroutine {name}(cg_scalar,cg_x,cg_y)',
             '            real(cg_kind), intent(in) :: cg_scalar !! scalar input',
             f"            real(cg_kind), intent(in) :: cg_x({','.join([':']*input_rank)}) "
             '!! input values; unrestricted extents',
             f"            real(cg_kind), intent(out) :: cg_y({','.join([':']*output_rank)}) "
             '!! output values; unrestricted extents',
             '            integer(c_int) :: cg_status',
             '            cg_y=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
             '            if (cg_callback_failure /= 0_c_int) return']
    for arg, rank in (('cg_x', input_rank), ('cg_y', output_rank)):
        # Total counts also bound products in foreign code, including empty arrays
        # with an individually oversized extent. Check before any C-int narrowing.
        sizes = [f'size({arg},kind=c_size_t)']
        sizes += [f'size({arg},dim={i+1},kind=c_size_t)' for i in range(rank)]
        for size in sizes:
            lines += [f'            if ({size} > int(huge(0_c_int),c_size_t)) then',
                      f'                cg_callback_failure={failure}',
                      '                return', '            end if']
    inputs = [f'size(cg_x,dim={i+1},kind=c_int)' for i in range(input_rank)]
    outputs = [f'size(cg_y,dim={i+1},kind=c_int)' for i in range(output_rank)]
    lines += [f"            cg_status={function}(cg_scalar,{','.join(inputs)},cg_x, &",
              f"                {','.join(outputs)},cg_y,{rule['context']})",
              '            if (cg_status /= 0_c_int) then',
              f'                cg_callback_failure={failure}',
              '                cg_y=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
              '            end if', f'        end subroutine {name}']
    return lines
