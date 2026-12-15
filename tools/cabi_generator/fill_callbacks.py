# SPDX-License-Identifier: MIT
"""Reviewed explicit-state, vector-output callback transport."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import vector_output_callbacks
import pair_output_callbacks
import array_output_callbacks
import owned_output_callbacks
import multi_array_callbacks
import predicate_callbacks
import complex_callbacks
import borrowed_vector_callbacks
import nested_operator_callbacks


def is_fill(rule):
    return nested_operator_callbacks.is_output(rule) or borrowed_vector_callbacks.is_output(rule) or complex_callbacks.is_complex(rule) or predicate_callbacks.is_predicate(rule) or multi_array_callbacks.is_output(rule) or owned_output_callbacks.is_output(rule) or array_output_callbacks.is_output(rule) or rule['signature'] in ('state_to_real_vector','real_to_real_vector','real_vector_to_real_vector','integer_and_vector_to_real_pair')


def validate(rule, module, kind, policy):
    if nested_operator_callbacks.is_output(rule):
        return nested_operator_callbacks.validate(rule,module,kind)
    if borrowed_vector_callbacks.is_output(rule):
        return borrowed_vector_callbacks.validate(rule,module,kind)
    if complex_callbacks.is_complex(rule):
        return complex_callbacks.validate(rule,module,kind)
    if predicate_callbacks.is_predicate(rule):
        return predicate_callbacks.validate(rule,module,kind)
    if multi_array_callbacks.is_output(rule):
        return multi_array_callbacks.validate(rule,module,kind)
    if owned_output_callbacks.is_output(rule):
        return owned_output_callbacks.validate(rule,module,kind)
    if array_output_callbacks.is_output(rule):
        return array_output_callbacks.validate(rule,module,kind)
    if pair_output_callbacks.is_pair(rule):
        return pair_output_callbacks.validate(rule,module,kind)
    if vector_output_callbacks.is_output(rule):
        return vector_output_callbacks.validate(rule,module,kind)
    reference = rule['state_codec']
    codec = policy.get('state_codecs', {}).get(reference) if isinstance(reference, str) else None
    if codec is None or type(rule['error_status']) is not int or not 1 <= rule['error_status'] <= 2147483647:
        raise ValueError('stateful callbacks require a main state_codec and positive C error_status')
    bodies = [body for block in walk(module, F.Interface_Block)
              if str(block.content[0]).lower() == 'abstract interface'
              for body in block.content if isinstance(body, F.Subroutine_Body)
              and str(body.content[0].items[1]).lower() == rule['interface']]
    if len(bodies) != 1:
        raise ValueError('stateful callback needs a local abstract subroutine interface')
    body = bodies[0]
    prefix, _, arguments, binding = body.content[0].items
    if prefix is not None or binding is not None or arguments is None or len(arguments.items) != 2:
        raise ValueError('stateful callback must be a non-pure subroutine(state, output)')
    state, output = [str(a).lower() for a in arguments.items]
    declared = {}
    for declaration in walk(body, F.Type_Declaration_Stmt):
        dtype, attributes, entities = declaration.items
        attrs = {str(a).lower() for a in attributes.items} if attributes else set()
        for entity in entities.items:
            declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
    for name, expected_type, intent in ((state, f"type({codec['type']})", 'inout'),
                                        (output, f'real({kind})', 'out')):
        if name not in declared:
            raise ValueError('stateful callback arguments need explicit declarations')
        dtype, attrs, entity = declared[name]
        normalized = str(dtype).lower().replace(' ', '').replace('kind=', '')
        shape = entity.items[1]
        if (normalized != expected_type or attrs != {f'intent({intent})'} or any(entity.items[2:])
                or (name == state and shape is not None)
                or (name == output and (not isinstance(shape, F.Assumed_Shape_Spec_List)
                                        or len(shape.items) != 1 or str(shape.items[0]) != ':'))):
            raise ValueError('stateful callback declaration disagrees with its reviewed codec/output vector')


def declaration(signature, function, rule):
    if nested_operator_callbacks.is_output(rule):
        return nested_operator_callbacks.declaration(signature,function,rule)
    if borrowed_vector_callbacks.is_output(rule):
        return borrowed_vector_callbacks.declaration(signature,function,rule)
    if complex_callbacks.is_complex(rule):
        return complex_callbacks.declaration(signature,function,rule)
    if predicate_callbacks.is_predicate(rule):
        return predicate_callbacks.declaration(signature,function,rule)
    if multi_array_callbacks.is_output(rule):
        return multi_array_callbacks.declaration(signature,function,rule)
    if owned_output_callbacks.is_output(rule):
        return owned_output_callbacks.declaration(signature,function,rule)
    if array_output_callbacks.is_output(rule):
        return array_output_callbacks.declaration(signature,function,rule)
    if pair_output_callbacks.is_pair(rule):
        return pair_output_callbacks.declaration(signature,function)
    if vector_output_callbacks.is_output(rule):
        return vector_output_callbacks.declaration(signature,function,rule)
    return ['        abstract interface',
            f'            function {signature}(count, state, values, context) result(status) bind(c)',
            '                import c_int, c_int64_t, c_double, c_ptr',
            '                implicit none',
            '                integer(c_int), value, intent(in) :: count !! requested output length, >= 0',
            '                integer(c_int64_t), intent(inout) :: state(*) !! serialized codec components',
            '                real(c_double), intent(out) :: values(*) !! requested generated values',
            '                type(c_ptr), value, intent(in) :: context !! borrowed caller context; may be null',
            '                integer(c_int) :: status',
            '            end function', '        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name, function, rule, codec=None, aliases=None):
    if nested_operator_callbacks.is_output(rule):
        return nested_operator_callbacks.adapter(name,function,rule)
    if borrowed_vector_callbacks.is_output(rule):
        return borrowed_vector_callbacks.adapter(name,function,rule)
    if complex_callbacks.is_complex(rule):
        return complex_callbacks.adapter(name,function,rule)
    if predicate_callbacks.is_predicate(rule):
        return predicate_callbacks.adapter(name,function,rule)
    if multi_array_callbacks.is_output(rule):
        return multi_array_callbacks.adapter(name,function,rule)
    if owned_output_callbacks.is_output(rule):
        return owned_output_callbacks.adapter(name,function,rule)
    if array_output_callbacks.is_output(rule):
        return array_output_callbacks.adapter(name,function,rule)
    if pair_output_callbacks.is_pair(rule):
        return pair_output_callbacks.adapter(name,function,rule)
    if vector_output_callbacks.is_output(rule):
        return vector_output_callbacks.adapter(name,function,rule)
    failure = str(rule['error_status'])+'_c_int'
    return [f'        recursive subroutine {name}(cg_state, cg_values)',
            '            !! Output length is unrestricted, including zero; state uses the reviewed codec.',
            f"            type({aliases['type']}), intent(inout) :: cg_state !! explicit caller state",
            '            real(cg_kind), intent(out) :: cg_values(:) !! generated values; unrestricted length',
            f"            integer(c_int64_t) :: cg_serialized({codec['length']})",
            f"            type({aliases['type']}) :: cg_candidate",
            '            integer :: cg_decode_status',
            '            integer(c_int) :: cg_status',
            '            cg_values=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '            if (cg_callback_failure /= 0_c_int) return',
            '            if (size(cg_values,kind=c_size_t) > int(huge(0_c_int),c_size_t)) then',
            f'                cg_callback_failure={failure}',
            '                return', '            end if',
            f"            call {aliases['store']}(cg_state,cg_serialized)",
            f'            cg_status={function}(size(cg_values,kind=c_int),cg_serialized,cg_values, &',
            f"                {rule['context']})",
            '            if (cg_status /= 0_c_int) then',
            f'                cg_callback_failure={failure}',
            '                cg_values=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '                return', '            end if',
            f"            call {aliases['load']}(cg_serialized,cg_candidate,cg_decode_status)",
            '            if (cg_decode_status /= 0) then',
            f'                cg_callback_failure={failure}',
            '                cg_values=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
            '                return', '            end if',
            '            cg_state=cg_candidate',
            f'        end subroutine {name}']
