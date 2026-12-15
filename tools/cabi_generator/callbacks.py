# SPDX-License-Identifier: MIT
"""Reviewed synchronous callback signatures; no project-specific numerical policy."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import fill_callbacks
import scalar_callbacks
import array_output_callbacks
import owned_output_callbacks
import multi_array_callbacks
import predicate_callbacks
import complex_callbacks
import borrowed_vector_callbacks
import nested_operator_callbacks


def prepare(policy, node, native_args, identifier, kind):
    callbacks = policy.get('callbacks', {})
    if (not isinstance(callbacks, dict) or ('callbacks' in policy and not callbacks)
            or set(callbacks) - set(native_args)):
        raise ValueError('callbacks must map native procedure arguments')
    contexts, optional = set(), set()
    for arg, rule in callbacks.items():
        if arg == policy['status_argument'] or any(arg in policy.get(key, {}) for key in (
                'logical_inputs', 'optional_arrays', 'required_optional_scalars', 'optional_outputs', 'character_inputs',
                'optional_scalars',
                'opaque_handles', 'state_codecs', 'integer_kinds', 'allocatable_outputs')):
            raise ValueError(f'{arg}: callback cannot also have another argument policy')
        if not isinstance(rule, dict):
            raise ValueError('callback rules must be objects')
        extra = ({'error_status','native_status_argument'} if nested_operator_callbacks.is_output(rule) else
                 {'error_status'} if predicate_callbacks.is_predicate(rule) or complex_callbacks.is_complex(rule) or borrowed_vector_callbacks.is_output(rule) else
                 ({'arguments','error_status'} | ({'native_status_argument'} if 'native_status_argument' in rule else set()))
                 if multi_array_callbacks.is_output(rule) else
                 {'input_rank','error_status','result_handle'} if owned_output_callbacks.is_output(rule) else
                 {'input_rank','output_rank','error_status'} if array_output_callbacks.is_output(rule) else
                 {'state_codec','error_status'} if rule.get('signature')=='state_to_real_vector' else
                 {'error_status'} if rule.get('signature') in ('real_to_real_vector','real_vector_to_real_vector','integer_and_vector_to_real_pair') else
                 {'arity'} if rule.get('signature') in ('reals_to_real','pure_reals_to_real') else set())
        if (set(rule) != {'interface', 'signature', 'context'} | extra
                or rule['signature'] not in ('real_vector_to_real', 'two_real_vectors_to_real',
                                             'state_to_real_vector', 'real_to_real',
                                             'real_and_vector_to_real', 'real_to_real_vector',
                                             'real_vector_to_real_impure','real_vector_to_real_vector',
                                             'reals_to_real','pure_reals_to_real','integer_and_vector_to_real_pair',
                                             borrowed_vector_callbacks.SIGNATURE,
                                             nested_operator_callbacks.SIGNATURE,
                                             multi_array_callbacks.SIGNATURE,
                                             *array_output_callbacks.SIGNATURES,*owned_output_callbacks.SIGNATURES,
                                             *predicate_callbacks.SIGNATURES,*complex_callbacks.SIGNATURES)):
            raise ValueError('callbacks require interface, context and a reviewed signature')
        interface, context = identifier(rule['interface']), identifier(rule['context'])
        if context in native_args or context in contexts or context.startswith('cg_'):
            raise ValueError('callback contexts must be distinct new argument names')
        contexts.add(context)
        spec = next(n for n in node.content if isinstance(n, F.Specification_Part))
        declarations = [d for d in walk(spec, F.Procedure_Declaration_Stmt)
                        if arg in [str(a).lower() for a in d.items[2].items]]
        if len(declarations) != 1:
            raise ValueError(f'{arg}: callback requires a procedure declaration')
        decl = declarations[0]
        attrs = {str(a).lower().replace(' ', '') for a in decl.items[1].items} if decl.items[1] else set()
        if str(decl.items[0]).lower() != interface or attrs - {'optional', 'intent(in)'}:
            raise ValueError(f'{arg}: callback needs its reviewed interface, without pointer attributes')
        if 'optional' in attrs:
            optional.add(arg)
        module = node
        while module is not None and not isinstance(module, F.Module):
            module = module.parent
        if fill_callbacks.is_fill(rule):
            fill_callbacks.validate(rule, module, kind, policy)
            continue
        if scalar_callbacks.is_scalar(rule):
            scalar_callbacks.validate(rule, module, kind)
            continue
        if borrowed_vector_callbacks.is_output(rule):
            borrowed_vector_callbacks.validate(rule,module,kind)
            continue
        bodies = [body for block in walk(module, F.Interface_Block)
                  if str(block.content[0]).lower() == 'abstract interface'
                  for body in block.content if isinstance(body, F.Function_Body)
                  and str(body.content[0].items[1]).lower() == interface]
        if len(bodies) != 1:
            raise ValueError(f'{arg}: callback interface must be a local abstract function interface')
        body = bodies[0]
        prefix, _, arguments, suffix = body.content[0].items
        impure = rule['signature']=='real_vector_to_real_impure'
        prefix_valid = prefix is None if impure else prefix is not None and [str(p).lower() for p in prefix.items]==['pure']
        if (not prefix_valid
                or arguments is None or len(arguments.items) != vector_count(rule) or suffix is None
                or suffix.items[0] is None or suffix.items[1] is not None):
            raise ValueError(f'{arg}: callback purity/input count/result must match the reviewed signature')
        vectors = [str(a).lower() for a in arguments.items]
        result = str(suffix.items[0]).lower()
        declared = {}
        for declaration in walk(body, F.Type_Declaration_Stmt):
            dtype, attributes, entities = declaration.items
            attrs = {str(a).lower() for a in attributes.items} if attributes else set()
            for entity in entities.items:
                declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
        for name in (*vectors, result):
            if name not in declared:
                raise ValueError(f'{arg}: explicit callback input and result declarations required')
            dtype, attrs, entity = declared[name]
            shape = entity.items[1]
            if (str(dtype).lower().replace(' ', '') not in (f'real({kind})', f'real(kind={kind})')
                    or attrs != ({'intent(in)'} if name in vectors else set())
                    or any(entity.items[2:])
                    or (name in vectors and (not isinstance(shape, F.Assumed_Shape_Spec_List)
                                            or len(shape.items) != 1 or str(shape.items[0]) != ':'))
                    or (name == result and shape is not None)):
                raise ValueError(f"{arg}: callback signature disagrees with {rule['signature']}")
    nullable = policy.get('nullable_callbacks', [])
    if (not isinstance(nullable,list) or any(not isinstance(a,str) for a in nullable)
            or len(set(nullable)) != len(nullable) or set(nullable)-optional
            or 'nullable_callbacks' in policy and not nullable):
        raise ValueError('nullable_callbacks must select distinct native optional callbacks')
    if any(not (nested_operator_callbacks.is_output(callbacks[a]) or predicate_callbacks.is_predicate(callbacks[a]) or complex_callbacks.is_complex(callbacks[a]) or multi_array_callbacks.is_output(callbacks[a]) or callbacks[a]['signature'] in ('real_to_real','pure_reals_to_real'))
           for a in nullable):
        raise ValueError('nullable callbacks need a reviewed predicate, scalar or multiple-array signature')
    return callbacks, optional


def vector_count(rule):
    if fill_callbacks.is_fill(rule) or scalar_callbacks.is_scalar(rule):
        return 0
    return 1 if rule['signature'] in ('real_vector_to_real','real_vector_to_real_impure') else 2


def c_parameters(rule):
    if nested_operator_callbacks.is_output(rule):
        return nested_operator_callbacks.c_parameters(rule)
    if borrowed_vector_callbacks.is_output(rule):
        return borrowed_vector_callbacks.c_parameters(rule)
    if complex_callbacks.is_complex(rule):
        return complex_callbacks.c_parameters(rule)
    if predicate_callbacks.is_predicate(rule):
        return ', '.join(['double']*(2*predicate_callbacks.SIGNATURES[rule['signature']])+['void *'])
    if multi_array_callbacks.is_output(rule):
        return multi_array_callbacks.c_parameters(rule)
    if owned_output_callbacks.is_output(rule):
        return owned_output_callbacks.c_parameters(rule)
    if array_output_callbacks.is_output(rule):
        return array_output_callbacks.c_parameters(rule)
    if rule['signature'] in ('reals_to_real','pure_reals_to_real'):
        return ', '.join(['double']*rule['arity']+['void *'])
    if rule['signature']=='integer_and_vector_to_real_pair':
        return 'int, int, const double *, double *, double *, void *'
    if scalar_callbacks.is_scalar(rule):
        return 'double, int, const double *, void *' if scalar_callbacks.has_vector(rule) else 'double, void *'
    if rule['signature']=='real_vector_to_real_vector':
        return 'int, const double *, int, double *, void *'
    if fill_callbacks.is_fill(rule):
        return ('double, int, double *, void *' if rule['signature']=='real_to_real_vector' else
                'int, int64_t *, double *, void *')
    return ', '.join(['int', 'const double *']*vector_count(rule)+['void *'])


def local_name(callbacks, arg, role):
    """Reserve short internal names independently of native identifier lengths."""
    # Some compilers compare C-binding procedure-pointer names across host scopes.
    # Distinguish C signatures even when callback ordinals coincide in a module.
    if nested_operator_callbacks.is_output(callbacks[arg]):
        return f'cg_{role}_nested_operators_{list(callbacks).index(arg)}'
    if borrowed_vector_callbacks.is_output(callbacks[arg]):
        return f'cg_{role}_borrowed_vector_{list(callbacks).index(arg)}'
    if complex_callbacks.is_complex(callbacks[arg]):
        return f"cg_{role}_complex{int(complex_callbacks.has_integer(callbacks[arg]))}_{list(callbacks).index(arg)}"
    if predicate_callbacks.is_predicate(callbacks[arg]):
        return f"cg_{role}_predicate{predicate_callbacks.SIGNATURES[callbacks[arg]['signature']]}_{list(callbacks).index(arg)}"
    if multi_array_callbacks.is_output(callbacks[arg]):
        return f'cg_{role}_{multi_array_callbacks.tag(callbacks[arg])}_{list(callbacks).index(arg)}'
    if owned_output_callbacks.is_output(callbacks[arg]):
        rule=callbacks[arg]
        tag='owner'+owned_output_callbacks.SIGNATURES[rule['signature']][0]+str(rule['input_rank'])
        return f'cg_{role}_{tag}_{list(callbacks).index(arg)}'
    if array_output_callbacks.is_output(callbacks[arg]):
        categories=array_output_callbacks.SIGNATURES[callbacks[arg]['signature']]
        tag = ('array'+('' if categories == ('real','real') else ''.join(c[0] for c in categories))
               +str(callbacks[arg]['input_rank'])+str(callbacks[arg]['output_rank']))
        return f'cg_{role}_{tag}_{list(callbacks).index(arg)}'
    tag = ('pure_reals' if callbacks[arg]['signature']=='pure_reals_to_real' else 'reals')+str(callbacks[arg]['arity']) if callbacks[arg]['signature'] in ('reals_to_real','pure_reals_to_real') else {'real_vector_to_real': 'one', 'two_real_vectors_to_real': 'two',
           'state_to_real_vector': 'fill', 'real_to_real': 'scalar',
           'real_and_vector_to_real': 'scalar_vector', 'real_to_real_vector': 'scalar_output',
           'real_vector_to_real_impure':'impure_one','real_vector_to_real_vector':'vector_output','integer_and_vector_to_real_pair':'pair_output'}[callbacks[arg]['signature']]
    return f'cg_{role}_{tag}_{list(callbacks).index(arg)}'


def declarations(callbacks):
    lines = []
    for arg in callbacks:
        signature = local_name(callbacks, arg, 'signature')
        function = local_name(callbacks, arg, 'function')
        if fill_callbacks.is_fill(callbacks[arg]):
            lines += fill_callbacks.declaration(signature, function, callbacks[arg])
            continue
        if scalar_callbacks.is_scalar(callbacks[arg]):
            lines += scalar_callbacks.declaration(signature, function, callbacks[arg])
            continue
        if vector_count(callbacks[arg]) == 2:
            lines += ['        abstract interface',
                      f'            pure function {signature}(nx, x, ny, y, context) result(value) bind(c)',
                      '                import c_int, c_double, c_ptr',
                      '                implicit none',
                      '                integer(c_int), value, intent(in) :: nx !! first vector length, >= 0',
                      '                real(c_double), intent(in) :: x(*) !! borrowed first vector; first nx entries',
                      '                integer(c_int), value, intent(in) :: ny !! second vector length, >= 0',
                      '                real(c_double), intent(in) :: y(*) !! borrowed second vector; first ny entries',
                      '                type(c_ptr), value, intent(in) :: context !! caller context; may be null',
                      '                real(c_double) :: value',
                      '            end function', '        end interface',
                      f'        procedure({signature}), pointer :: {function}']
            continue
        purity = '' if callbacks[arg]['signature']=='real_vector_to_real_impure' else 'pure '
        lines += ['        abstract interface',
                  f'            {purity}function {signature}(count, values, context) &',
                  '                    result(value) bind(c)',
                  '                import c_int, c_double, c_ptr',
                  '                implicit none',
                  '                integer(c_int), value, intent(in) :: count !! vector length, >= 0',
                  '                real(c_double), intent(in) :: values(*) !! borrowed vector; first count entries',
                  '                type(c_ptr), value, intent(in) :: context !! caller context; may be null',
                  '                real(c_double) :: value',
                  '            end function', '        end interface',
                  f'        procedure({signature}), pointer :: {function}']
    return lines


def nullable_declaration(callbacks,arg):
    if nested_operator_callbacks.is_output(callbacks[arg]):
        return nested_operator_callbacks.nullable_declaration(local_name(callbacks,arg,'native_signature'),
            local_name(callbacks,arg,'nullable'),callbacks[arg])
    if callbacks[arg]['signature'] in ('real_to_real','pure_reals_to_real'):
        return scalar_callbacks.nullable_declaration(local_name(callbacks,arg,'native_signature'),
            local_name(callbacks,arg,'nullable'),callbacks[arg])
    support = (multi_array_callbacks if multi_array_callbacks.is_output(callbacks[arg]) else
               complex_callbacks if complex_callbacks.is_complex(callbacks[arg]) else predicate_callbacks)
    return support.nullable_declaration(local_name(callbacks,arg,'native_signature'),
                                        local_name(callbacks,arg,'nullable'),callbacks[arg])


def adapters(callbacks, entry=None):
    lines = ['    contains'] if callbacks else []
    self_guarded_lines = set()
    for arg, rule in callbacks.items():
        adapter = local_name(callbacks, arg, 'callback')
        function = local_name(callbacks, arg, 'function')
        if predicate_callbacks.is_predicate(rule) or complex_callbacks.is_complex(rule):
            support = complex_callbacks if complex_callbacks.is_complex(rule) else predicate_callbacks
            block = support.adapter(adapter,function,rule)
            self_guarded_lines.update(range(len(lines),len(lines)+len(block)))
            lines += block
            continue
        if nested_operator_callbacks.is_output(rule) or borrowed_vector_callbacks.is_output(rule) or multi_array_callbacks.is_output(rule) or owned_output_callbacks.is_output(rule) or array_output_callbacks.is_output(rule) or rule['signature'] in ('real_to_real_vector','real_vector_to_real_vector','integer_and_vector_to_real_pair'):
            lines += fill_callbacks.adapter(adapter,function,rule)
            continue
        if fill_callbacks.is_fill(rule):
            reference = rule['state_codec']
            lines += fill_callbacks.adapter(adapter, function, rule, entry['state_codecs'][reference],
                                            entry['state_import_aliases'][reference])
            continue
        if scalar_callbacks.is_scalar(rule):
            lines += scalar_callbacks.adapter(adapter, function, rule)
            continue
        if vector_count(rule) == 2:
            lines += [f'        recursive pure function {adapter}(cg_x, cg_y) result(cg_value)',
                      '            !! Vectors are independent, may be empty, and are borrowed only for this call.',
                      '            real(cg_kind), intent(in) :: cg_x(:) !! first vector; unrestricted length',
                      '            real(cg_kind), intent(in) :: cg_y(:) !! second vector; unrestricted length',
                      '            real(cg_kind) :: cg_value',
                      f'            cg_value={function}(size(cg_x,kind=c_int), cg_x, &',
                      f"                size(cg_y,kind=c_int), cg_y, {rule['context']})",
                      f'        end function {adapter}']
            continue
        purity = '' if rule['signature']=='real_vector_to_real_impure' else 'pure '
        lines += [f'        recursive {purity}function {adapter}(cg_values) result(cg_value)',
                  '            !! The vector may be empty; storage is borrowed for this call only.',
                  '            real(cg_kind), intent(in) :: cg_values(:) !! values to summarize; unrestricted length',
                  '            real(cg_kind) :: cg_value']
        if not purity:
            lines += ['            if (size(cg_values,kind=c_size_t) > int(huge(0_c_int),c_size_t)) then',
                      '                cg_value=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
                      '                return', '            end if']
        lines += [f'            cg_value={function}(size(cg_values,kind=c_int), cg_values, &',
                  f"                {rule['context']})",
                  f'        end function {adapter}']
    if any(fill_callbacks.is_fill(r) for r in callbacks.values()):
        # Pure statistic adapters may read the containing call's failure flag.
        for index in range(len(lines)-1, -1, -1):
            if index not in self_guarded_lines and lines[index].startswith('            cg_value='):
                lines[index:index] = ['            if (cg_callback_failure /= 0_c_int) then',
                                      '                cg_value=ieee_value(0.0_cg_kind,ieee_quiet_nan)',
                                      '                return', '            end if']
    return lines
