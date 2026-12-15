# SPDX-License-Identifier: MIT
"""Validated output/status adapters for native array and scalar procedures."""
import re

import shape_contracts
import callbacks as callback_support
import callback_handles
import entry_docs
import optional_outputs as optional_output_support
import logical_outputs as logical_output_support
import character_inputs as character_input_support
import text_inputs as text_input_support
import optional_scalars as optional_scalar_support
import explicit_input_shapes
import input_presence
import complex_scalars
import borrowed_handles
import opaque_releases
import conditional_dimensions

from fparser.two import Fortran2003 as F


def prepare(config, api, identifier, source_lines, root=None):
    entries = []
    policies = dict(config.get("subroutines", {}), **config.get("array_functions", {}))
    for name, policy in sorted(policies.items()):
        identifier(name)
        fields = {"symbol", "dimensions", "shapes", "status_argument", "invalid_status", "description"}
        is_function = name in config.get('array_functions', {})
        if is_function:
            fields |= {'result_argument', 'optional_policy'}
        optional_fields = {'logical_inputs', 'logical_outputs', 'shape_contract', 'length_choices',
                           'integer_limits', 'integer_sums', 'dimension_maxima', 'conditional_dimension_maxima', 'synthetic_status', 'optional_arrays',
                           'state_codecs', 'optional_status', 'required_optional_scalars', 'scalar_only',
                           'opaque_handles', 'integer_kinds', 'allocatable_outputs',
                           'output_error_status', 'dimension_inputs', 'callbacks', 'argument_docs',
                           'optional_outputs', 'character_inputs', 'text_inputs', 'optional_scalars', 'recursive_adapter',
                           'nullable_callbacks', 'borrowed_handle_arrays','callback_input_handles',
                           'explicit_input_shapes', 'required_optional_outputs', 'native_array_attributes'}
        if not isinstance(policy, dict) or set(policy) - optional_fields != fields:
            raise ValueError(f"{name}: subroutine policy requires {sorted(fields)}")
        if 'recursive_adapter' in policy and type(policy['recursive_adapter']) is not bool:
            raise ValueError(f'{name}: recursive_adapter must be a boolean')
        allocated_outputs = policy.get('allocatable_outputs', [])
        if (not isinstance(allocated_outputs, list) or any(not isinstance(a, str) for a in allocated_outputs)
                or len(set(allocated_outputs)) != len(allocated_outputs)
                or ('allocatable_outputs' in policy and not allocated_outputs)):
            raise ValueError(f'{name}: allocatable_outputs needs distinct argument names')
        if allocated_outputs or policy.get('optional_outputs') or logical_output_support.has_arrays(policy):
            if is_function or type(policy.get('output_error_status')) is not int or not (
                    1 <= policy['output_error_status'] <= 2147483647):
                raise ValueError(f'{name}: allocatable outputs need a positive output_error_status')
        elif 'output_error_status' in policy:
            raise ValueError(f'{name}: output_error_status requires allocated, optional or logical array outputs')
        integer_kinds = policy.get('integer_kinds', {})
        if not isinstance(integer_kinds, dict):
            raise ValueError(f'{name}: integer_kinds must be an object')
        for arg, rule in integer_kinds.items():
            identifier(arg)
            if (not isinstance(rule, dict) or set(rule) != {'module', 'kind', 'bits'}
                    or type(rule['bits']) is not int or rule['bits'] not in (32, 64)):
                raise ValueError(f'{name}: integer_kinds needs module, kind and bits=32 or 64')
            identifier(rule['module'])
            identifier(rule['kind'])
        scalar_only = policy.get('scalar_only', False)
        if 'scalar_only' in policy and scalar_only is not True:
            raise ValueError(f'{name}: scalar_only must be true when specified')
        synthetic_status = policy.get('synthetic_status', False)
        if type(synthetic_status) is not bool or (is_function and 'synthetic_status' in policy):
            raise ValueError(f'{name}: synthetic_status must be boolean and subroutine-only')
        optional_status = policy.get('optional_status', False)
        if ('optional_status' in policy and (optional_status is not True or is_function or synthetic_status)):
            raise ValueError(f'{name}: optional_status must be true for a native subroutine status')
        codecs = policy.get('state_codecs', {})
        if (not isinstance(codecs, dict) or ('state_codecs' in policy and not codecs)):
            raise ValueError(f'{name}: state_codecs must be a nonempty policy')
        for arg, codec in codecs.items():
            identifier(arg)
            if (not isinstance(codec, dict) or set(codec) - {'promote_optional'} !=
                    {'module', 'type_module', 'type', 'load', 'store', 'length', 'invalid_status'}):
                raise ValueError(f'{name}: state codec needs module/type/load/store/length/status')
            if 'promote_optional' in codec and codec['promote_optional'] is not True:
                raise ValueError(f'{name}: promote_optional must be true when specified')
            for field in ('module', 'type_module', 'type', 'load', 'store'):
                identifier(codec[field])
            if (type(codec['length']) is not int or not 1 <= codec['length'] <= 2147483647
                    or type(codec['invalid_status']) is not int
                    or not 1 <= codec['invalid_status'] <= 2147483647):
                raise ValueError(f'{name}: state length and invalid status must be positive C ints')
        identifier(policy["symbol"])
        node = api[name]
        if is_function:
            if not isinstance(node, F.Function_Subprogram):
                raise ValueError(f'{name}: expected a directly defined function')
            prefix, _, _, suffix = node.content[0].items
            if (suffix is None or suffix.items[0] is None or suffix.items[1] is not None
                    or any(str(p).lower() == 'impure' for p in (prefix.items if prefix else ()))):
                raise ValueError(f'{name}: needs result(...), no bind(c) or impure prefix')
            native_result = identifier(str(suffix.items[0]).lower())
            if policy['optional_policy'] != 'required':
                raise ValueError(f'{name}: optional_policy must be required')
        elif not isinstance(node, F.Subroutine_Subprogram) or node.content[0].items[3] is not None:
            raise ValueError(f"{name}: expected a directly defined non-bind(c) subroutine")
        args = [identifier(str(a).lower()) for a in node.content[0].items[2].items]
        native_args = args[:]
        fixed_inputs=explicit_input_shapes.prepare(policy,native_args,identifier)
        character_inputs = character_input_support.prepare(policy,native_args,identifier)
        text_inputs = text_input_support.prepare(policy,native_args,identifier)
        optional_scalars = optional_scalar_support.prepare(policy,native_args,identifier)
        callbacks, optional_callbacks = callback_support.prepare(
            policy, node, native_args, identifier, config['kind_name'])
        if callbacks and is_function:
            raise ValueError('callbacks currently require subroutines')
        handles = policy.get('opaque_handles', {})
        if (not isinstance(handles, dict) or ('opaque_handles' in policy and not handles)
                or set(handles) - set(native_args) or is_function and handles):
            raise ValueError(f'{name}: opaque_handles needs native subroutine arguments')
        for arg, handle in handles.items():
            if not isinstance(handle, dict) or set(handle) != {'type', 'release_symbol'}:
                raise ValueError(f'{name}: opaque handles need type and release_symbol')
            for field in ('type', 'release_symbol'):
                identifier(handle[field])
            if arg in codecs:
                raise ValueError(f'{name}: opaque handle cannot also be a state codec')
        callback_inputs=policy.get('callback_input_handles',[])
        borrowed_rules=policy.get('borrowed_handle_arrays',{})
        borrowed_names=set(borrowed_rules) if isinstance(borrowed_rules,dict) else set()
        if (not isinstance(callback_inputs,list) or any(not isinstance(a,str) for a in callback_inputs)
                or len(set(callback_inputs))!=len(callback_inputs)
                or set(callback_inputs)-(set(handles)|borrowed_names)
                or 'callback_input_handles' in policy and (not callbacks or not callback_inputs)):
            raise ValueError('callback_input_handles requires distinct reviewed callback handle inputs')
        borrowed=borrowed_handles.prepare(policy,native_args,identifier,handles,codecs,
                                         callbacks,is_function)
        if set(codecs) - set(native_args):
            raise ValueError(f'{name}: state codecs must name native arguments')
        optional_arrays = policy.get('optional_arrays', {})
        optional_outputs = optional_output_support.prepare(policy,native_args,identifier)
        if (not isinstance(optional_arrays, dict)
                or ('optional_arrays' in policy and not optional_arrays)
                or set(optional_arrays) - set(native_args)):
            raise ValueError(f'{name}: optional_arrays must map native array inputs to presence flags')
        promoted = policy.get('required_optional_scalars', [])
        promoted_outputs=policy.get('required_optional_outputs',[])
        if (not isinstance(promoted_outputs,list)
                or ('required_optional_outputs' in policy and not promoted_outputs)
                or any(not isinstance(a,str) or a not in native_args for a in promoted_outputs)
                or len(set(promoted_outputs))!=len(promoted_outputs)
                or is_function and promoted_outputs):
            raise ValueError('required_optional_outputs needs distinct native output arguments')
        if (not isinstance(promoted, list) or ('required_optional_scalars' in policy and not promoted)
                or any(not isinstance(a, str) or a not in native_args for a in promoted)
                or len(set(promoted)) != len(promoted) or is_function and promoted):
            raise ValueError(f'{name}: required_optional_scalars needs distinct native subroutine inputs')
        flags = []
        presence_arrays = dict(optional_arrays,**optional_outputs,**optional_scalars)
        for arg, flag in presence_arrays.items():
            identifier(flag)
            if flag in args or flag in flags or flag.startswith('cg_'):
                raise ValueError(f'{name}: optional presence flags must be distinct new argument names')
            flags.append(flag)
        args = [item for arg in args for item in
                ([presence_arrays[arg], arg] if arg in presence_arrays else [arg])]
        contexts = {r['context'] for r in callbacks.values()}
        if contexts & set(args + flags):
            raise ValueError('callback contexts conflict with presence flags')
        args = [item for arg in args for item in
                ([arg, callbacks[arg]['context']] if arg in callbacks else [arg])]
        if synthetic_status:
            status = identifier(policy['status_argument'])
            if status in args:
                raise ValueError(f'{name}: synthetic status must not name a native argument')
            args.append(status)
        if is_function:
            result = identifier(policy['result_argument'])
            status = identifier(policy['status_argument'])
            if result == status or result in args or status in args:
                raise ValueError(f'{name}: synthetic result/status must be distinct from native arguments')
            args += [result, status]
        dimensions = {}
        if (not isinstance(policy["dimensions"], list)
                or not policy["dimensions"] and not scalar_only):
            raise ValueError(f"{name}: dimensions must be an ordered list of name/minimum objects")
        if scalar_only and policy['dimensions']:
            raise ValueError(f'{name}: scalar_only requires empty dimensions and shapes')
        for item in policy["dimensions"]:
            if not isinstance(item, dict) or set(item) != {"name", "minimum"}:
                raise ValueError(f"{name}: each dimension needs name and minimum")
            dim = identifier(item["name"])
            if dim in dimensions:
                raise ValueError(f"{name}: repeated dimension name")
            dimensions[dim] = item["minimum"]
        for dim, minimum in dimensions.items():
            identifier(dim)
            if dim in args or dim.startswith("cg_"):
                raise ValueError(f"{name}: dimension name conflicts with an argument or reserved cg_ prefix")
            if type(minimum) is not int or minimum < 0 or minimum > 2147483647:
                raise ValueError(f"{name}: minimum extents must be nonnegative C int values")
        maxima=policy.get('dimension_maxima',{})
        if (not isinstance(maxima,dict) or ('dimension_maxima' in policy and not maxima)
                or set(maxima)-set(dimensions)
                or any(type(value) is not int or not dimensions[dim]<=value<=2147483647
                       for dim,value in maxima.items())):
            raise ValueError(f'{name}: dimension maxima must name declared extents and fit their C integer range')
        if any(arg.startswith("cg_") for arg in args):
            raise ValueError(f"{name}: cg_ argument names are reserved")
        invalid = policy["invalid_status"]
        if type(invalid) is not int or not 1 <= invalid <= 2147483647:
            raise ValueError(f"{name}: invalid_status must be a positive C int value")
        description = policy["description"]
        if not isinstance(description, str) or not description or not description.isascii() or "\n" in description:
            raise ValueError(f"{name}: description must be one nonempty ASCII line")
        spec = next(n for n in node.content if isinstance(n, F.Specification_Part))
        declared = {}
        declarations = {}
        for decl in spec.content:
            if isinstance(decl, F.Type_Declaration_Stmt):
                dtype, attributes, entities = decl.items
                attrs = {str(a).lower() for a in attributes.items} if attributes else set()
                for entity in entities.items:
                    declared[str(entity.items[0]).lower()] = (dtype, attrs, entity)
                    declarations[str(entity.items[0]).lower()] = decl
        logical_inputs = policy.get("logical_inputs", {})
        source_attrs=policy.get('native_array_attributes',{})
        if (not isinstance(source_attrs,dict) or ('native_array_attributes' in policy and not source_attrs)
                or set(source_attrs)-set(native_args)):
            raise ValueError('native_array_attributes must name native array inputs/outputs')
        for arg,chosen in source_attrs.items():
            if (not isinstance(chosen,list) or not chosen
                    or any(a not in ('target','contiguous') for a in chosen)
                    or len(set(chosen))!=len(chosen)):
                raise ValueError('native array attributes may only review target and contiguous')
            if arg not in declared:raise ValueError('native array attributes need explicit declarations')
            dtype,attrs,entity=declared[arg]
            logical_output=(str(dtype).lower()=='logical'
                and isinstance(policy.get('logical_outputs'),dict) and arg in policy['logical_outputs'])
            if (not isinstance(entity.items[1],F.Assumed_Shape_Spec_List)
                    or not set(chosen)<=attrs or not (str(dtype).lower().startswith(('real','complex','integer')) or logical_output)):
                raise ValueError('native array attributes require matching numeric assumed-shape declarations')
        logical_outputs = logical_output_support.prepare(policy,native_args)
        if not isinstance(logical_inputs, dict) or set(logical_inputs) - set(native_args):
            raise ValueError(f"{name}: logical_inputs must name native arguments")
        for arg, mapping in logical_inputs.items():
            if (not isinstance(mapping, dict) or set(mapping) != {"false", "true"}
                    or any(type(v) is not int or not -2147483647 <= v <= 2147483647
                           for v in mapping.values()) or mapping['false'] == mapping['true']):
                raise ValueError(f"{name}: logical mapping needs distinct C int false/true values")
        metadata = {}
        for arg in callbacks:
            metadata[arg] = dict(intent='in', rank=0, category='callback')
            if arg in optional_callbacks:
                metadata[arg]['optional'] = True
            if arg in policy.get('nullable_callbacks',[]):
                metadata[arg]['nullable'] = True
        for context in contexts:
            metadata[context] = dict(intent='in', rank=0, category='callback_context')
        for flag in flags:
            metadata[flag] = dict(intent='in', rank=0, category='integer')
        status = policy["status_argument"]
        if status in codecs:
            raise ValueError(f'{name}: a status output cannot be a state codec')
        if status in logical_inputs:
            raise ValueError(f"{name}: status cannot be a logical mapping")
        if status not in args:
            raise ValueError(f"{name}: status_argument must name a native argument")
        if is_function:
            kind = config['kind_name']
            if native_result not in declared:
                prefix=node.content[0].items[0]
                types=[t for t in prefix.items if isinstance(t,F.Intrinsic_Type_Spec)] if prefix else []
                if len(types)!=1:
                    raise ValueError(f'{name}: result needs an explicit declaration or intrinsic prefix type')
                declared[native_result]=(types[0],set(),F.Entity_Decl(native_result))
            dtype, attrs, entity = declared[native_result]
            result_shape = entity.items[1]
            result_type=str(dtype).lower().replace(' ','')
            if (result_type not in (f'real({kind})', f'real(kind={kind})',
                                    f'complex({kind})',f'complex(kind={kind})')
                    or attrs or any(entity.items[2:])
                    or (result_shape and (not isinstance(result_shape, F.Explicit_Shape_Spec_List)
                                          or len(result_shape.items) > 2))):
                raise ValueError(f'{name}: only scalar or explicit rank-one/two real/complex results are supported')
            metadata[result] = dict(intent='out', rank=len(result_shape.items) if result_shape else 0,
                                    category='complex' if result_type.startswith('complex') else 'real')
            if native_result in declarations:
                declarations[result] = declarations[native_result]
        for arg in args:
            if arg in flags or arg in callbacks or arg in contexts:
                continue
            if (is_function and arg in (result, status)) or (synthetic_status and arg == status):
                continue
            if arg not in declared:
                raise ValueError(f"{name}: {arg} needs an explicit declaration")
            dtype, attrs, entity = declared[arg]
            if arg in borrowed:
                borrowed_handles.validate_native(dtype,attrs,entity)
                if arg==status or arg in logical_inputs or arg in promoted or arg in presence_arrays:
                    raise ValueError('borrowed handles cannot be optional, logical or status arguments')
                metadata[arg]=dict(intent='in',rank=1,category='handle_array')
                continue
            if arg in handles:
                intent = next((v for v in ('in', 'out', 'inout') if f'intent({v})' in attrs), None)
                if (str(dtype).lower().replace(' ', '') != 'type(c_ptr)' or intent is None
                        or attrs != {f'intent({intent})'} or any(entity.items[1:])
                        or arg == status or arg in logical_inputs or arg in promoted
                        or arg in optional_arrays):
                    raise ValueError(f'{name}: opaque handles require scalar type(c_ptr) and intent only')
                metadata[arg] = dict(intent=intent, rank=0, category='handle')
                if callbacks and intent!='out' and (intent!='in' or arg not in callback_inputs):
                    raise ValueError('callback handle inputs require an explicit stable-input policy')
                if arg in callback_inputs and intent!='in':
                    raise ValueError('callback_input_handles requires intent(in) handles')
                continue
            if arg == status:
                expected_attrs = {'intent(out)', 'optional'} if optional_status else {'intent(out)'}
                if str(dtype).lower() != "integer" or attrs != expected_attrs or any(entity.items[1:]):
                    raise ValueError(f"{name}: status must be a default-integer scalar intent(out)")
                continue
            if arg in codecs:
                codec = codecs[arg]
                codec_attrs = ({'intent(inout)', 'optional'} if codec.get('promote_optional')
                               else {'intent(inout)'})
                if (str(dtype).lower().replace(' ', '') != f"type({codec['type']})"
                        or attrs != codec_attrs or any(entity.items[1:])
                        or arg in optional_arrays or arg in logical_inputs):
                    raise ValueError(f'{name}: state codec requires a matching scalar derived-type intent(inout) policy')
                metadata[arg] = dict(intent='inout', rank=0, category='state')
                if codec.get('promote_optional'):
                    metadata[arg]['optional'] = True
                continue
            intent = next((value for value in ("in", "out", "inout") if f"intent({value})" in attrs), None)
            optional_policy = (arg in logical_inputs or arg in character_inputs or is_function or arg in presence_arrays
                               or arg in promoted_outputs
                               or arg in promoted)
            base_attrs = attrs - {"optional"} if optional_policy else attrs
            base_attrs = base_attrs-set(source_attrs.get(arg,[]))
            expected_attrs = {f"intent({intent})"}
            if arg in allocated_outputs:
                expected_attrs.add('allocatable')
            if intent is None or base_attrs != expected_attrs:
                raise ValueError(f"{name}: {arg} requires intent and no unconfigured optional attributes")
            if is_function and intent != 'in':
                raise ValueError(f'{name}: array functions require intent(in) inputs')
            if arg in text_inputs:
                text_input_support.validate_native(dtype,intent,entity,text_inputs[arg])
                metadata[arg]=dict(intent='in',rank=1,category='text')
                continue
            if arg in character_inputs:
                character_input_support.validate_native(dtype,intent,entity,character_inputs[arg])
                metadata[arg]=dict(intent='in',rank=0,category='integer',optional='optional' in attrs)
                continue
            if str(dtype).lower() == "logical":
                if arg in logical_outputs:
                    shape=entity.items[1]
                    if (intent!='out' or any(entity.items[2:]) or (shape and (
                            not isinstance(shape,F.Assumed_Shape_Spec_List)
                            or not 1<=len(shape.items)<=15
                            or any(str(item)!=':' for item in shape.items)))):
                        raise ValueError('logical outputs require default logical intent(out), scalar or assumed-shape rank 1..15')
                    metadata[arg]=dict(intent='out',rank=len(shape.items) if shape else 0,
                                       category='integer',optional='optional' in attrs)
                    continue
                if (arg not in logical_inputs or intent != "in" or any(entity.items[1:])):
                    raise ValueError(f"{name}: logical inputs need an explicit scalar mapping")
                metadata[arg] = dict(intent=intent, rank=0, category='logical',
                                     optional='optional' in attrs)
                continue
            if arg in logical_inputs:
                raise ValueError(f"{name}: logical_inputs must map logical arguments")
            if arg in logical_outputs:
                raise ValueError('logical_outputs must map default logical arguments')
            category = ('integer' if str(dtype).lower().startswith('integer') else
                        'complex' if str(dtype).lower().startswith('complex') else 'real')
            kind = config["kind_name"]
            if category != 'integer' and str(dtype).lower().replace(" ", "") not in (
                    f"{category}({kind})", f"{category}(kind={kind})"):
                raise ValueError(f"{name}: {arg} must be real/complex({kind}) or default integer")
            if arg in integer_kinds:
                rule = integer_kinds[arg]
                expected = (f"integer({rule['kind']})", f"integer(kind={rule['kind']})")
                if category != 'integer' or str(dtype).lower().replace(' ', '') not in expected:
                    raise ValueError(f'{name}: {arg} does not match its configured integer kind')
            elif category == 'integer' and str(dtype).lower() != 'integer':
                raise ValueError(f'{name}: explicit integer kinds require integer_kinds policy')
            shape = entity.items[1]
            fixed=explicit_input_shapes.validate_native(fixed_inputs,arg,intent,shape)
            if any(entity.items[2:]) or (shape and not fixed and (not isinstance(shape, (F.Assumed_Shape_Spec_List, F.Deferred_Shape_Spec_List))
                                                  or any(str(item) != ":" for item in shape.items))):
                raise ValueError(f"{name}: {arg} must be scalar or assumed-shape with ':' bounds")
            rank = len(shape.items) if shape else 0
            if rank > 2 and not (3 <= rank <= 15 and category in ('real', 'integer', 'complex')
                                 and intent in ('in', 'out')):
                raise ValueError(f"{name}: ranks three through fifteen require numeric intent(in/out); higher ranks are unsupported")
            if category == 'complex' and intent == 'inout':
                raise ValueError(f'{name}: complex arguments require intent(in/out)')
            if arg in allocated_outputs and (intent != 'out' or not 1 <= rank <= 15
                                             or 'optional' in attrs):
                raise ValueError(f'{name}: allocatable outputs require nonoptional rank-one through rank-fifteen intent(out)')
            if category == 'integer' and intent == 'inout':
                raise ValueError(f'{name}: integer intent(inout) arguments are unsupported')
            if arg in promoted and (rank or intent != 'in' or 'optional' not in attrs):
                raise ValueError(f'{name}: promoted optional inputs must be real/integer scalars')
            if arg in optional_arrays and (category not in ('real','integer','complex') or not 1 <= rank <= 15 or intent != 'in'
                                          or 'optional' not in attrs):
                raise ValueError(f'{name}: optional arrays must be numeric rank-one through fifteen optional intent(in)')
            metadata[arg] = dict(intent=intent, rank=rank, category=category)
            if arg in integer_kinds:
                metadata[arg]['integer_bits'] = integer_kinds[arg]['bits']
            if (is_function or arg in presence_arrays or arg in promoted or arg in promoted_outputs) and 'optional' in attrs:
                metadata[arg]['optional'] = True
        if set(allocated_outputs) - {a for a, info in metadata.items()
                                     if info.get('intent') == 'out' and info.get('rank')}:
            raise ValueError(f'{name}: allocatable_outputs must name numeric array outputs')
        dimension_inputs = policy.get('dimension_inputs', {})
        if not isinstance(dimension_inputs, dict) or ('dimension_inputs' in policy and not dimension_inputs):
            raise ValueError(f'{name}: dimension_inputs must be a nonempty object')
        for dim, rule in dimension_inputs.items():
            if isinstance(rule, str):
                arg, offset = rule, 0
            elif (isinstance(rule, dict) and {'argument', 'offset'} <= set(rule)
                  and set(rule) <= {'argument', 'offset', 'multiplier'}):
                arg, offset = rule['argument'], rule['offset']
                multiplier = rule.get('multiplier', 1)
                if type(multiplier) is not int or not 1 <= multiplier <= 2147483647:
                    raise ValueError(f'{name}: dimension input multiplier must be a positive C int')
                if (not isinstance(arg, str) or type(offset) is not int
                        or not 0 <= offset <= 2147483647):
                    raise ValueError(f'{name}: dimension input offsets require an argument and nonnegative C int')
            else:
                raise ValueError(f'{name}: dimension inputs require an argument or argument/offset object')
            info = metadata.get(arg, {})
            if (dim not in dimensions or arg not in native_args or arg == status
                    or info.get('category') != 'integer' or info.get('rank') != 0
                    or info.get('intent') != 'in' or info.get('optional')):
                raise ValueError(f'{name}: dimension_inputs must map dimensions to required integer scalar inputs')
            if dimensions[dim] < offset:
                raise ValueError(f'{name}: dimension minimum must be at least its nonnegative input offset')
        if set(integer_kinds) - {a for a, info in metadata.items()
                                 if info.get('integer_bits')}:
            raise ValueError(f'{name}: integer_kinds must name configured numeric integer arguments')
        for arg in promoted:
            info = metadata.get(arg, {})
            if (info.get('category') not in ('real', 'integer','complex') or info.get('rank') != 0
                    or info.get('intent') != 'in' or not info.get('optional')):
                raise ValueError(f'{name}: promoted optional inputs must be numeric scalars')
        for arg in optional_arrays:
            info = metadata.get(arg, {})
            if (info.get('category') not in ('real','integer','complex') or not info.get('rank')
                    or info.get('intent') != 'in' or not info.get('optional')):
                raise ValueError(f'{name}: optional arrays must be numeric rank-one through fifteen optional intent(in)')
        for arg in promoted_outputs:
            info=metadata.get(arg,{})
            if (info.get('category') not in ('real','integer','complex') or info.get('intent')!='out'
                    or not info.get('optional') or arg in optional_outputs or arg==status):
                raise ValueError('required_optional_outputs requires native optional numeric intent(out)')
        for arg,extents in fixed_inputs.items():
            info=metadata.get(arg,{})
            if (info.get('category') not in ('real','integer','complex') or info.get('intent')!='in'
                    or info.get('rank')!=len(extents)):
                raise ValueError('explicit_input_shapes requires native numeric array inputs')
        optional_output_support.validate(optional_outputs,metadata)
        optional_scalar_support.validate(optional_scalars,metadata)
        shapes = policy["shapes"]
        array_names = {a for a, value in metadata.items() if value["rank"]}
        if scalar_only and (array_names or shapes):
            raise ValueError(f'{name}: scalar_only requires empty dimensions and shapes and no arrays')
        if not isinstance(shapes, dict) or set(shapes) != array_names or not (array_names or scalar_only):
            raise ValueError(f"{name}: shapes must account for every native array")
        used = set()
        for arg, shape in shapes.items():
            if not isinstance(shape, list) or len(shape) != metadata[arg]["rank"]:
                raise ValueError(f"{name}: shape rank mismatch for {arg}")
            if not all(isinstance(dim, str) and dim in dimensions for dim in shape):
                raise ValueError(f"{name}: shapes must reference declared dimension names")
            used.update(shape)
        if used != set(dimensions):
            raise ValueError(f"{name}: unused dimension names")
        choices = shape_contracts.length_choices(policy, dimensions)
        conditional_maxima=conditional_dimensions.prepare(policy,metadata,dimensions)
        for key in ('integer_limits', 'integer_sums'):
            rules = policy.get(key, {})
            if not isinstance(rules, dict):
                raise ValueError(f'{name}: {key} must be an object')
            for arg, rule in rules.items():
                info = metadata.get(arg, {})
                if info.get('category') != 'integer' or info.get('intent') != 'in':
                    raise ValueError(f'{name}: {key} must name integer inputs')
                if key == 'integer_limits':
                    if (not isinstance(rule, dict) or set(rule) != {'minimum','maximum'}
                            or any(type(v) is not int or not -(2**(info.get('integer_bits',32)-1)) <= v
                                   <= 2**(info.get('integer_bits',32)-1)-1 for v in rule.values())
                            or rule['minimum'] > rule['maximum']):
                        raise ValueError(f'{name}: integer limits need ordered bounds fitting the declared C integer')
                elif (info.get('integer_bits',32) != 32 or info['rank'] != 1
                      or type(rule) is not int or not 0 <= rule <= 2147483647):
                    raise ValueError(f'{name}: integer sums need rank-one inputs and nonnegative C int absolute-sum limits')
        result_extents = []
        if is_function and metadata[result]['rank']:
            for dim, extent in zip(shapes[result], result_shape.items):
                lower, upper = extent.items
                text = str(upper).lower().replace(' ', '')
                match = re.fullmatch(r'size\(([a-z]\w*)(?:,([12]))?\)', text)
                if lower is not None or not match:
                    raise ValueError(f'{name}: result extents must be size(input[,axis]) with default lower bounds')
                source, axis = match[1], int(match[2]) if match[2] else None
                info = metadata.get(source, {})
                if (info.get('intent') != 'in' or not info.get('rank')
                        or (axis is None and info['rank'] != 1) or (axis and axis > info['rank'])
                        or shapes[source][(axis or 1)-1] != dim):
                    raise ValueError(f'{name}: native result extent disagrees with reviewed result shape')
                result_extents.append(text)
        entry_docs.validate(config, policy, [*dimensions, *args], name)
        review = []
        for arg, expected in shapes.items():
            if arg in fixed_inputs:continue  # Literal native declarations already state the exact shape.
            declaration = declarations[arg]
            start, end = declaration.item.span
            # Read only comments on this AST-identified declaration, never executable code.
            comments = [line.split('!!', 1)[1].strip() for line in source_lines[start-1:end]
                        if '!!' in line]
            # A folded declaration can continue an explicitly started readable
            # shape over adjacent FORD lines. Never import a following argument's
            # prose or promote structured assertions from this location.
            started=' '.join(comments).strip()
            if re.match(r'^(?:shape\s*(?:\(|$)|\()',started,re.I) and ')' not in started:
                for line in source_lines[end:]:
                    text=line.strip()
                    if not text.startswith('!!') or text.startswith('!! @'):break
                    comments.append(text[2:].strip())
                    if ')' in text:break
            match = re.match(r"(?:shape\s*)?\(\s*([a-z]\w*(?:\s*,\s*[a-z]\w*)*)\s*\)(?:\s|[;:]|$)",
                             ' '.join(comments), re.I)
            documented = [v.strip().lower() for v in match[1].split(',')] if match else None
            if documented != expected:
                review.append(dict(argument=arg, required_shape=expected, documented_shape=documented,
                                   reason='missing or unsupported trailing shape comment' if documented is None
                                   else 'documented shape differs from wrapper policy'))
        entry = dict(name=name, policy=policy, args=args, metadata=metadata,
                     dimensions=dimensions, documentation_review=review)
        if conditional_maxima:entry['conditional_dimension_maxima']=conditional_maxima
        if fixed_inputs:
            entry['explicit_input_shapes']=fixed_inputs
            entry['fixed_dimensions']=explicit_input_shapes.dimensions(fixed_inputs,shapes,dimensions)
        if maxima:
            if any(value>maxima.get(dim,2147483647)
                   for dim,value in entry.get('fixed_dimensions',{}).items()):
                raise ValueError(f'{name}: dimension maximum excludes a fixed native extent')
            entry['dimension_maxima']=maxima
        if promoted_outputs:entry['required_optional_outputs']=promoted_outputs
        if callbacks:
            if any(m['intent'] == 'inout' and m['category'] != 'state' for m in metadata.values()):
                raise ValueError('callbacks currently exclude native inout arguments')
            entry.update(callbacks=callbacks, native_args=native_args)
        if allocated_outputs:
            entry['allocatable_outputs'] = allocated_outputs
        if dimension_inputs:
            entry['dimension_inputs'] = dimension_inputs
        if codecs:
            entry['state_codecs'] = codecs
        if handles:
            entry['opaque_handles'] = handles
        if borrowed:
            entry['borrowed_handle_arrays']=borrowed
        if synthetic_status:
            entry.update(native_args=native_args, synthetic_status=True)
        if optional_arrays:
            entry.update(native_args=native_args, optional_arrays=optional_arrays)
        if optional_outputs:
            entry.update(native_args=native_args, optional_outputs=optional_outputs)
        if text_inputs:entry['text_inputs']=text_inputs
        if character_inputs:
            entry['character_inputs']=character_inputs
        if optional_scalars:
            entry.update(native_args=native_args,optional_scalars=optional_scalars)
        if is_function:
            entry.update(native_args=native_args, result_argument=result)
            if result_extents:
                entry['result_extents'] = result_extents
        if choices:
            entry['length_choices'] = choices
        if 'shape_contract' in policy:
            if type(policy['shape_contract']) is not bool or not policy['shape_contract']:
                raise ValueError(f'{name}: shape_contract must be true when specified')
            entry['shape_contract'] = shape_contracts.prepare(node, source_lines, entry)
        entries.append(entry)
    # The release signature is deliberately narrow so ownership cleanup is portable.
    symbols = {e['policy']['symbol']: e for e in entries}
    external,external_owners,release_manifests=opaque_releases.entries(config,root)
    if symbols.keys() & external.keys():
        raise ValueError('external release symbols must not duplicate local C symbols')
    used_releases=set()
    for entry in entries:
        handles=list(entry.get('opaque_handles', {}).values())
        handles+=list(entry.get('borrowed_handle_arrays',{}).values())
        handles += [rule['result_handle'] for rule in entry.get('callbacks',{}).values()
                    if callback_support.owned_output_callbacks.is_output(rule)]
        for handle in handles:
            symbol=handle['release_symbol']
            release = symbols.get(symbol,external.get(symbol))
            if release is None:
                raise ValueError('opaque release_symbol must be selected locally or in a reviewed release manifest')
            if symbol in external_owners:used_releases.add(external_owners[symbol])
            payload = [a for a in release['args'] if a != release['policy']['status_argument']]
            if (release['dimensions'] or len(payload) != 1
                    or release['args'] != [payload[0], release['policy']['status_argument']]
                    or release['metadata'][payload[0]] != dict(intent='inout', rank=0, category='handle')
                    or release.get('opaque_handles', {}).get(payload[0]) != handle
                    or release.get('synthetic_status') or release.get('optional_status')):
                raise ValueError('opaque release needs one matching inout handle and required native status')
    if used_releases!=release_manifests:
        raise ValueError('every external release manifest must supply a used release signature')
    return entries


def module_imports(entries, reserved=()):
    """Share codec imports through host association, separating distinct bindings."""
    bindings, aliases, modules = {}, set(reserved), {}
    aliases.update(arg for entry in entries for arg in entry['args'])
    for entry in entries:
        entry['integer_import_aliases'] = {}
        for arg, rule in entry['policy'].get('integer_kinds', {}).items():
            key = ('integer_kind', rule['module'], rule['kind'])
            if key not in bindings:
                base = 'cg_integer_kind'
                alias, number = base, 1
                while alias in aliases:
                    number += 1
                    alias = f'{base}_{number}'
                aliases.add(alias)
                bindings[key] = alias
                modules.setdefault(rule['module'], []).append(f"{alias} => {rule['kind']}")
            entry['integer_import_aliases'][arg] = bindings[key]
        entry['state_import_aliases'] = {}
        for arg, codec in entry.get('state_codecs', {}).items():
            names = {}
            for role, module, remote in (('type', codec['type_module'], codec['type']),
                                         ('load', codec['module'], codec['load']),
                                         ('store', codec['module'], codec['store'])):
                key = (role, module, remote)
                if key not in bindings:
                    base = f'cg_{role}_{arg}'
                    alias, number = base, 1
                    while alias in aliases:
                        number += 1
                        suffix = f'_{number}'
                        alias = base[:63-len(suffix)] + suffix
                    aliases.add(alias)
                    bindings[key] = alias
                    modules.setdefault(module, []).append(f'{alias} => {remote}')
                names[role] = bindings[key]
            entry['state_import_aliases'][arg] = names
    lines = []
    for module, names in modules.items():
        line = f'    use {module}, only : '
        for i, name in enumerate(names):
            term = name + (', ' if i < len(names)-1 else '')
            if len(line) + len(term) > 100 and not line.endswith('only : '):
                lines.append(line.rstrip() + ' &')
                line = '        '
            line += term
        lines.append(line.rstrip())
    return lines


def emit(entry, index, config):
    name, policy, args, metadata = (entry[key] for key in ("name", "policy", "args", "metadata"))
    docs = entry_docs.merged(config, policy)
    symbol, status = policy["symbol"], policy["status_argument"]
    dimensions, shapes = entry["dimensions"], policy["shapes"]
    formal = "        " + ", ".join([*dimensions, *args]) + ") &"
    formal_lines = [formal]
    if len(formal) > 132:
        formal_lines, line = [], "        "
        names = [*dimensions, *args]
        for i, arg in enumerate(names):
            term = arg + (", " if i < len(names)-1 else ") &")
            if len(line) + len(term) > 120 and line.strip():
                formal_lines.append(line.rstrip() + " &")
                line = "        "
            line += term
        formal_lines.append(line)
    prefix = "recursive " if (entry.get("callbacks") or entry.get("opaque_handles")
                             or entry.get('borrowed_handle_arrays')
                             or policy.get('recursive_adapter')) else ""
    lines = [f"    {prefix}subroutine {symbol}( &", *formal_lines,
             f'        bind(c, name="{symbol}")', f"        !! {policy['description']}"]
    state_aliases = entry.get('state_import_aliases', {})
    cargs = []
    for dim in dimensions:
        lines.append(f"        integer(c_int), value, intent(in) :: {dim} !! {docs[dim]}")
        cargs.append(f"int arg_{dim}")
    for arg in args:
        if arg == status:
            declaration = "integer(c_int), intent(out)"
            cargs.append(f"int *arg_{arg}")
        else:
            info = metadata[arg]
            # Preserve output on adapter validation errors; native calls retain native intent.
            intent = "in" if info["intent"] == "in" else "inout"
            value = ", value" if info["rank"] == 0 and intent == "in" and info['category']!='complex' else ""
            if info['category'] == 'callback':
                declaration = 'type(c_funptr), value, intent(in)'
                return_type = 'int' if callback_support.fill_callbacks.is_fill(entry['callbacks'][arg]) else 'double'
                cargs.append(f"{return_type} (*arg_{arg})({callback_support.c_parameters(entry['callbacks'][arg])})")
                ctype = None
            elif info['category'] == 'callback_context':
                declaration = 'type(c_ptr), value, intent(in)'
                ctype = 'void *'
            elif info['category'] == 'state':
                declaration = 'integer(c_int64_t), intent(inout)'
                ctype = 'int64_t *'
            elif info['category'] == 'handle':
                declaration = f'type(c_ptr){value}, intent({intent})'
                ctype = 'void *' if value else 'void **'
            elif info['category']=='handle_array':
                declaration='type(c_ptr), intent(in)'
                ctype='void *const *'
            elif info['category'] == 'text':
                declaration='character(kind=c_char), intent(in)'
                ctype='const char *'
            elif info['category'] == 'logical':
                declaration = "integer(c_int), value, intent(in)"
                ctype = "int"
            elif info['category'] == 'integer':
                bits = info.get('integer_bits')
                ckind = f'c_int{bits}_t' if bits else 'c_int'
                cname = f'int{bits}_t' if bits else 'int'
                declaration = f"integer({ckind}){value}, intent({intent})"
                ctype = cname if value else (f'const {cname} *' if intent == 'in' else f'{cname} *')
            else:
                declaration = f"real(c_double){value}, intent({intent})"
                ctype = "double" if value else ("const double *" if intent == "in" else "double *")
            if ctype is not None:
                cargs.append(f"{ctype} arg_{arg}")
        shape = "(" + ",".join(shapes[arg]) + ")" if arg in shapes else ""
        if metadata.get(arg, {}).get('category') == 'complex':
            shape = ('(2)' if not metadata[arg]['rank'] else '(*)' if metadata[arg]['rank'] == 15 else
                     '(2,' + ','.join(shapes[arg]) + ')')
        if arg in entry.get('state_codecs', {}):
            shape = f"({entry['state_codecs'][arg]['length']})"
        doc = docs[arg]
        # Explicit extents already document the shape; retain the argument's meaning.
        match = re.match(r"(?:shape\s*)?(\([^()]+\))\s*;\s*(.+)", doc, re.I) if shape else None
        if match and re.sub(r"\s+", "", match[1]).lower() == shape.lower():
            doc = match[2]
        line = f"        {declaration} :: {arg}{shape} !! {doc}"
        if len(line) > 132:
            lines += [f"        {declaration} :: &", f"            {arg}{shape} !! {doc}"]
        else:
            lines.append(line)
    has_fill = any(callback_support.fill_callbacks.is_fill(r) for r in entry.get('callbacks', {}).values())
    lines += callback_support.declarations(entry.get('callbacks', {}))
    for arg in policy.get('nullable_callbacks',[]):
        lines += callback_support.nullable_declaration(entry['callbacks'],arg)
    if has_fill:
        lines.append('        integer(c_int) :: cg_callback_failure')
    lines += callback_handles.declarations(entry,has_fill)
    allocated_outputs = entry.get('allocatable_outputs', [])
    staged_outputs = [a for a in args if has_fill and a != status
                      and metadata.get(a, {}).get('intent') == 'out'
                      and a not in allocated_outputs and a not in entry.get('optional_outputs',{})
                      and a not in policy.get('logical_outputs',{})
                      and metadata[a]['category'] in ('real', 'integer')]
    for arg in staged_outputs:
        info = metadata[arg]
        bits = info.get('integer_bits')
        declaration = ('real(cg_kind)' if info['category'] == 'real' else
                       f'integer(c_int{bits}_t)' if bits else 'integer')
        if info['rank']:
            shape = ','.join([':']*info['rank'])
            lines.append(f'        {declaration}, allocatable :: cg_staged_{arg}({shape})')
        else:
            lines.append(f'        {declaration} :: cg_staged_{arg}')
    for arg in allocated_outputs:
        info = metadata[arg]
        if info['category'] == 'integer':
            bits = info.get('integer_bits')
            declaration = f'integer(c_int{bits}_t)' if bits else 'integer'
        else:
            declaration = f"{info['category']}(cg_kind)"
        shape = ','.join([':']*info['rank'])
        lines.append(f'        {declaration}, allocatable :: cg_allocated_{arg}({shape})')
    complex_args = [a for a in args if metadata.get(a, {}).get('category') == 'complex'
                    and metadata[a]['rank']]
    counts={arg:optional_output_support.count(entry,arg) for arg in complex_args}
    for arg in complex_args:
        if metadata[arg]['rank'] == 15:
            lines.append(f'        integer :: {counts[arg]}')
        if arg in allocated_outputs or arg in entry.get('optional_outputs',{}):
            continue
        rank = ','.join([':']*metadata[arg]['rank'])
        lines.append(f'        complex(cg_kind), allocatable :: cg_complex_{arg}({rank})')
    for arg in policy.get('logical_inputs', {}):
        lines.append(f"        logical :: cg_logical_{arg}")
    if entry.get('state_codecs'):
        lines.append('        integer :: cg_state_status')
        for arg in entry['state_codecs']:
            lines.append(f"        type({state_aliases[arg]['type']}) :: cg_state_{arg}")
    lines += input_presence.declarations(entry)
    lines += optional_output_support.declarations(entry)
    lines += logical_output_support.declarations(entry)
    lines += character_input_support.declarations(entry)
    lines += text_input_support.declarations(entry)
    lines += optional_scalar_support.declarations(entry)
    lines += complex_scalars.declarations(entry)
    lines += ["        ! Direct array association requires matching native and C kinds.",
              "        integer, parameter :: cg_real_kind_check=1/merge(1,0,cg_kind == c_double)",
              "        integer, parameter :: cg_int_kind_check=1/merge(1,0,"+
              ("cg_default_integer_kind" if 'kind' in args else "kind(0)")+" == c_int)", "",
              "        ! Reject invalid extents before calling the native procedure."]
    for number, (arg, alias) in enumerate(entry.get('integer_import_aliases', {}).items()):
        bits = metadata[arg]['integer_bits']
        # Insert declarations before executable validation code.
        marker = lines.index('        ! Reject invalid extents before calling the native procedure.')
        lines[marker:marker] = [f'        integer, parameter :: cg_fixed_kind_{number}= &',
                               f'            1/merge(1,0,{alias} == c_int{bits}_t)']
    if has_fill:
        lines.append('        cg_callback_failure=0_c_int')
    lines += callback_handles.initialize(entry)
    for arg in entry.get('callbacks', {}):
        function = callback_support.local_name(entry['callbacks'], arg, 'function')
        if arg in policy.get('nullable_callbacks',[]):
            pointer = callback_support.local_name(entry['callbacks'],arg,'nullable')
            adapter = callback_support.local_name(entry['callbacks'],arg,'callback')
            lines += [f'        nullify({pointer})',f'        if (c_associated({arg})) then',
                      f'            call c_f_procpointer({arg},{function})',
                      f'            {pointer} => {adapter}','        end if']
            continue
        lines += [f'        if (.not. c_associated({arg})) then',
                  f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if',
                  f'        call c_f_procpointer({arg},{function})']
    for dim, minimum in dimensions.items():
        lines += [f"        if ({dim} < {minimum}_c_int) then",
                  f"            {status}={policy['invalid_status']}_c_int", "            return", "        end if"]
    for dim,maximum in entry.get('dimension_maxima',{}).items():
        lines += [f'        if ({dim} > {maximum}_c_int) then',
                  f"            {status}={policy['invalid_status']}_c_int",'            return','        end if']
    lines+=conditional_dimensions.emit(entry.get('conditional_dimension_maxima',[]),status,policy['invalid_status'])
    for dim,value in entry.get('fixed_dimensions',{}).items():
        lines += [f'        if ({dim} /= {value}_c_int) then',
                  f"            {status}={policy['invalid_status']}_c_int",'            return','        end if']
    for dim, rule in entry.get('dimension_inputs', {}).items():
        arg = rule if isinstance(rule, str) else rule['argument']
        offset = 0 if isinstance(rule, str) else rule['offset']
        extent = f'{dim} - {offset}_c_int' if offset else dim
        multiplier = 1 if isinstance(rule, str) else rule.get('multiplier', 1)
        if multiplier != 1:
            lines += [f'        if (mod({extent}, {multiplier}_c_int) /= 0_c_int) then',
                      f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
            extent = f'({extent}) / {multiplier}_c_int'
        lines += [f'        if ({extent} /= {arg}) then',
                  f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
    for dim, rule in entry.get('length_choices', {}).items():
        terms = [f"{dim} /= {rule['dimension']}" + (f" - {-offset}_c_int" if offset else '')
                 for offset in rule['offsets']]
        lines += ['        if ( &']
        lines += ['            ' + term + (' .and. &' if i < len(terms)-1 else ') then')
                  for i, term in enumerate(terms)]
        lines += [f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
    for arg, mapping in policy.get('logical_inputs', {}).items():
        logical_lines = [f"        if ({arg} /= {mapping['false']}_c_int .and. &",
                  f"                {arg} /= {mapping['true']}_c_int) then",
                  f"            {status}={policy['invalid_status']}_c_int", "            return", "        end if",
                  f"        cg_logical_{arg}=({arg} == {mapping['true']}_c_int)"]
        if arg in entry.get('optional_scalars',{}):
            lines += [f"        if ({entry['optional_scalars'][arg]} == 1_c_int) then"]
            lines += ['    '+line for line in logical_lines]+['        end if']
        else:lines += logical_lines
    for arg, rule in policy.get('integer_limits', {}).items():
        array = metadata[arg]['rank'] > 0
        checks = [f"{arg} < {integer_literal(rule['minimum'])}",
                  f"{arg} > {integer_literal(rule['maximum'])}"]
        if array:
            checks = [f'any({check})' for check in checks]
        lines += [f'        if ({checks[0]} .or. &', f'                {checks[1]}) then',
                  f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
    for arg, ceiling in policy.get('integer_sums', {}).items():
        lines += [f'        if (sum(abs(int({arg},c_int64_t))) > {ceiling}_c_int64_t) then',
                  f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
    for flag in (list(entry.get('optional_arrays', {}).values())+list(entry.get('optional_outputs',{}).values())
                 +list(entry.get('optional_scalars',{}).values())):
        check=f'        if ({flag} /= 0_c_int .and. {flag} /= 1_c_int) then'
        lines += ([check] if len(check)<=120 else [f'        if ({flag} /= 0_c_int .and. &',
                                                  f'            {flag} /= 1_c_int) then'])
        lines += [
                  f"            {status}={policy['invalid_status']}_c_int", '            return', '        end if']
    lines += character_input_support.decode(entry)
    lines += text_input_support.validate(entry)
    lines += complex_scalars.decode(entry)
    for arg, codec in entry.get('state_codecs', {}).items():
        lines += [f"        call {state_aliases[arg]['load']}({arg},cg_state_{arg},cg_state_status)",
                  '        if (cg_state_status /= 0) then',
                  f"            {status}={codec['invalid_status']}_c_int", '            return', '        end if']
    # Rank fifteen cannot acquire a sixteenth component axis. Keep the same
    # interleaved C bytes, using assumed-size transport and checked flat indexing.
    for arg in complex_args:
        if metadata[arg]['rank'] != 15:
            continue
        count = counts[arg]
        extents = shapes[arg]
        lines += [f'        {count}=0',
                  '        if (all([' + ','.join(extents) + '] > 0)) then',
                  f'            {count}=1']
        for extent in extents:
            lines += [f'            if ({count} > huge(0)/2/{extent}) then',
                      f"                {status}={policy['invalid_status']}_c_int",
                      '                return', '            end if',
                      f'            {count}={count}*{extent}']
        lines.append('        end if')
    for arg in complex_args:
        if arg in allocated_outputs or arg in entry.get('optional_outputs',{}):
            continue
        extents = ','.join(shapes[arg])
        section = ','.join([':']*metadata[arg]['rank'])
        if arg in entry.get('optional_arrays',{}):
            lines.append(f"        if ({entry['optional_arrays'][arg]} == 1_c_int) then")
        lines.append(f'        allocate(cg_complex_{arg}({extents}))')
        if metadata[arg]['intent'] == 'in':
            if metadata[arg]['rank'] == 15:
                lines += [f'        cg_complex_{arg}=reshape(cmplx( &',
                          f'            {arg}(1:2*{counts[arg]}:2), {arg}(2:2*{counts[arg]}:2), &',
                          f'            kind=cg_kind), shape(cg_complex_{arg}))']
            else:
                lines.append(f'        cg_complex_{arg}=cmplx({arg}(1,{section}), {arg}(2,{section}), kind=cg_kind)')
        if arg in entry.get('optional_arrays',{}):lines.append('        end if')
    lines += input_presence.allocate(entry)
    lines += logical_output_support.allocate(entry)
    lines += optional_output_support.allocate(entry)
    lines += optional_scalar_support.allocate(entry)
    native_args = entry.get('native_args', args)
    for arg in staged_outputs:
        if metadata[arg]['rank']:
            lines.append(f"        allocate(cg_staged_{arg}({','.join(shapes[arg])}))")
    result_name=entry.get('result_argument')
    if result_name and metadata[result_name]['category']=='complex':
        result_name=(f'cg_complex_{result_name}' if metadata[result_name]['rank'] else
                     complex_scalars.local(entry,result_name))
    call = (f"{result_name}=cg_native_{index}" if 'result_argument' in entry
            else f'call cg_native_{index}')
    lines += [("        ! Call the native procedure through its module interface."
               if policy.get('scalar_only') else
               "        ! The compiler supplies assumed-shape descriptors inside Fortran."),
              f"        {call}( &"]
    for i, arg in enumerate(native_args):
        actual = f"cg_logical_{arg}" if arg in policy.get('logical_inputs', {}) else arg
        if arg in policy.get('logical_outputs',{}):
            actual=logical_output_support.local(entry,arg)
        if arg in entry.get('state_codecs', {}):
            actual = f'cg_state_{arg}'
        if arg in complex_args:
            actual = f'cg_complex_{arg}'
        if arg in complex_scalars.arguments(entry):
            actual=complex_scalars.local(entry,arg)
        if arg in entry.get('optional_arrays', {}):
            actual=input_presence.local(entry,arg)
        if arg in allocated_outputs:
            actual = f'cg_allocated_{arg}'
        if arg in staged_outputs:
            actual = f'cg_staged_{arg}'
        if arg in callback_handles.outputs(entry):
            actual = f'cg_owned_{arg}'
        if arg in entry.get('optional_outputs',{}):
            actual = optional_output_support.local(entry,arg)
        if arg in entry.get('character_inputs',{}):
            actual = character_input_support.local(entry,arg)
        if arg in entry.get('optional_scalars',{}):
            actual = optional_scalar_support.local(entry,arg)
        if arg in entry.get('callbacks', {}):
            actual = callback_support.local_name(entry['callbacks'], arg,
                'nullable' if arg in policy.get('nullable_callbacks',[]) else 'callback')
        lines.append(f"            {arg}={actual}" + (", &" if i < len(native_args)-1 else ")"))
    if has_fill:
        lines += ['        if (cg_callback_failure /= 0_c_int) then']
        lines += callback_handles.cleanup(entry)
        lines += [
                  f'            {status}=cg_callback_failure', '            return', '        end if']
    lines += callback_handles.publish(entry)
    for arg in staged_outputs:
        lines.append(f'        {arg}=cg_staged_{arg}')
    for arg in entry.get('state_codecs', {}):
        lines.append(f"        call {state_aliases[arg]['store']}(cg_state_{arg},{arg})")
    if 'result_argument' in entry or entry.get('synthetic_status'):
        lines.append(f'        {status}=0_c_int')
    lines += logical_output_support.publish(entry)
    if allocated_outputs:
        lines += [f'        if ({status} /= 0_c_int) return',
                  '        ! Validate every allocated result before publishing any result buffer.']
        for arg in allocated_outputs:
            lines += [f'        if (.not. allocated(cg_allocated_{arg})) then',
                      f"            {status}={policy['output_error_status']}_c_int", '            return', '        end if']
            sizes = ','.join(shapes[arg])
            lines += [f'        if (any(shape(cg_allocated_{arg}) /= [{sizes}])) then',
                      f"            {status}={policy['output_error_status']}_c_int", '            return', '        end if']
        for arg in allocated_outputs:
            if metadata[arg]['category'] == 'complex':
                section = ','.join([':']*metadata[arg]['rank'])
                if metadata[arg]['rank'] == 15:
                    lines += [f'        {arg}(1:2*{counts[arg]}:2)= &',
                              f'            reshape(real(cg_allocated_{arg},c_double),[{counts[arg]}])',
                              f'        {arg}(2:2*{counts[arg]}:2)= &',
                              f'            reshape(aimag(cg_allocated_{arg}),[{counts[arg]}])']
                else:
                    lines += [f'        {arg}(1,{section})=real(cg_allocated_{arg},c_double)',
                              f'        {arg}(2,{section})=aimag(cg_allocated_{arg})']
            else:
                lines.append(f'        {arg}=cg_allocated_{arg}')
    complex_outputs = [a for a in complex_args if metadata[a]['intent'] == 'out'
                       and a not in allocated_outputs and a not in entry.get('optional_outputs',{})]
    if complex_outputs:
        # Native intent(out) buffers can be undefined/partial on failure: publish only success.
        lines.append(f'        if ({status} == 0_c_int) then')
        for arg in complex_outputs:
            section = ','.join([':']*metadata[arg]['rank'])
            if metadata[arg]['rank'] == 15:
                lines += [f'            {arg}(1:2*{counts[arg]}:2)= &',
                          f'                reshape(real(cg_complex_{arg},c_double),[{counts[arg]}])',
                          f'            {arg}(2:2*{counts[arg]}:2)= &',
                          f'                reshape(aimag(cg_complex_{arg}),[{counts[arg]}])']
            else:
                lines += [f'            {arg}(1,{section})=real(cg_complex_{arg},c_double)',
                          f'            {arg}(2,{section})=aimag(cg_complex_{arg})']
        lines.append('        end if')
    lines += optional_output_support.publish(entry)
    lines += complex_scalars.publish(entry)
    lines += callback_support.adapters(entry.get('callbacks', {}), entry)
    lines += [f"    end subroutine {symbol}", ""]
    header = [f"/* {policy['description']}",
              " * Explicit-shape arrays: contiguous column-major storage; no overlap.",
              " * All array pointers must be valid and non-NULL, including empty arrays.",
              " * All scalar output pointers must also be valid and non-NULL.",
              f" * Invalid extents return status {policy['invalid_status']} without changing output.",
              " * Other status/output behavior is inherited from the native procedure. */",
              f"void {symbol}(" + ", ".join(cargs) + ");", ""]
    if complex_scalars.arguments(entry):
        header[-3:-3]=[' * Complex scalar buffers contain real then imaginary doubles; pointers must be valid/non-NULL.',
                        ' * Complex scalar outputs publish only on status 0; failure preserves caller buffers.']
    if allocated_outputs:
        header[-3:-3] = [' * Native allocations remain inside Fortran; caller buffers are copied only after success.',
                        f" * Missing/wrong-size native results return status {policy['output_error_status']} and preserve allocated-result buffers."]
    for dim, rule in entry.get('dimension_inputs', {}).items():
        arg = rule if isinstance(rule, str) else rule['argument']
        offset = 0 if isinstance(rule, str) else rule['offset']
        expression = shape_contracts.dimension_input_expression(rule)
        header[-3:-3] = [f' * Required exact output/input extent: {dim} == {expression}; mismatch preserves outputs.']
    if complex_args:
        record_complex = {a: 'interleaved_f64' for a in complex_args}
        header[-3:-3] = [' * Complex arrays use pairs of doubles: real first, imaginary second.',
                         ' * Complex outputs are published only on status 0; otherwise their buffers are unchanged.']
        if any(metadata[a]['rank'] == 15 for a in complex_args):
            header[-3:-3] = [
                ' * Rank-fifteen complex arrays use flat assumed-size component buffers.',
                ' * Twice each nonempty complex element count must fit the default Fortran integer.',
                ' * Oversized complex element counts return invalid status before complex-buffer access.']
    if policy.get('logical_inputs'):
        header[-3:-3] = [f" * {arg}: false={mapping['false']}, true={mapping['true']}; required, no default."
                         for arg, mapping in policy['logical_inputs'].items()]
        header[-3:-3] = [" * Other flag values return invalid status with all outputs unchanged."]
    record = dict(procedure=name, state="generated", symbols=[symbol], interface="explicit_shape_subroutine",
                  dimensions=dimensions, dimension_order=list(dimensions), shapes=shapes, status_argument=status,
                  optional_promoted_to_required=[a for a in args if metadata.get(a, {}).get('optional')
                                                and a not in entry.get('optional_arrays', {})
                                                and a not in entry.get('optional_outputs', {})
                                                and a not in policy.get('nullable_callbacks', [])
                                                and a not in entry.get('optional_scalars', {})],
                  arguments=args,
                  native_shape_documentation_review=entry["documentation_review"])
    if entry.get('callbacks'):
        record['callbacks'] = entry['callbacks']
        header[-3:-3] = [
            ' * Callbacks are required, synchronous, and never retained; NULL returns invalid status.',
            ' * Callback ABI: double callback(int count, const double *values, void *context).',
            ' * Values are borrowed/read-only for count entries (count may be zero); never retain the pointer.',
            ' * Context may be NULL; its lifetime covers the call. Do not unwind exceptions through Fortran.',
            ' * Pure callback contract: no mutation of inputs, context, or external/global state.']
        if any(callback_support.vector_count(r) != 1 for r in entry['callbacks'].values()):
            header = [h for h in header if 'Callback ABI:' not in h]
            header[-3:-3] = [f" * {a} ABI: {'int' if callback_support.fill_callbacks.is_fill(r) else 'double'} callback({callback_support.c_parameters(r)})."
                             for a, r in entry['callbacks'].items()]
        if policy.get('nullable_callbacks'):
            header = [h.replace('Callbacks are required, synchronous, and never retained; NULL returns invalid status.',
                                'Callbacks are synchronous and never retained; required callbacks reject NULL.')
                      for h in header]
            header[-3:-3] = [' * Nullable callbacks: '+', '.join(policy['nullable_callbacks'])+'.',
                            ' * NULL preserves native optional absence; Python None selects absence.']
    if any(callback_support.nested_operator_callbacks.is_output(r) for r in entry.get('callbacks',{}).values()):
        header[-3:-3]=[
            ' * Borrowed operators and contexts are valid only until the solver callback returns.',
            ' * Never retain, forge or dereference operator contexts; their native layout is private.',
            ' * Operator ABI: int apply(int n,const double*x,int m,double*y,int*ok,void*context).',
            ' * n and m must equal the enclosing RHS length; all buffers and ok must be non-NULL.',
            ' * Operator input/output buffers and the outcome slot must not overlap.',
            ' * Operator/solver ok flags are 0 false or 1 true; numerical false is not transport failure.',
            ' * Serialize operator uses and finish worker calls before returning from a C callback.',
            ' * Invalid operator calls latch transport failure and preserve caller output buffers.']
    if any(callback_support.predicate_callbacks.is_predicate(r) for r in entry.get('callbacks',{}).values()):
        if all(callback_support.predicate_callbacks.is_predicate(r) for r in entry['callbacks'].values()):
            header = [h for h in header if 'Pure callback contract:' not in h
                      and 'Values are borrowed/read-only' not in h]
        header[-3:-3] = [
            ' * Complex predicates receive real/imaginary components by value, in native argument order.',
            ' * Return C int 0 for false or 1 for true; other decisions return the configured error status.',
            ' * Invalid decisions preserve all outputs and suppress subsequent callback invocations.',
            ' * Predicate callbacks are non-pure; context changes are permitted.']
    if any(callback_support.complex_callbacks.is_complex(r) for r in entry.get('callbacks',{}).values()):
        if all(callback_support.complex_callbacks.is_complex(r) or callback_support.predicate_callbacks.is_predicate(r)
               for r in entry['callbacks'].values()):
            header = [h for h in header if 'Pure callback contract:' not in h
                      and 'Values are borrowed/read-only' not in h]
        header[-3:-3] = [
            ' * Complex-function callbacks receive real/imaginary components and optional integer input by value.',
            ' * Write result real/imaginary components through the supplied output pointers; return 0 on success.',
            ' * Nonzero callback status preserves all outputs and returns the configured call error status.',
            ' * These callbacks are non-pure; context changes are permitted.']
    if has_fill:
        header = [h.replace('Pure callback contract:', 'Pure scalar callback contract:') for h in header]
        header = [h.replace('Values are borrowed/read-only', 'Scalar-statistic inputs are borrowed/read-only')
                  for h in header]
        if any(r['signature']=='state_to_real_vector' for r in entry.get('callbacks',{}).values()):
            header[-3:-3] = [
                ' * State/output callbacks may update serialized state and generated values; return 0 on success.',
                ' * Nonzero callback status or invalid returned state preserves caller state and all outputs.']
    if any(r['signature'] in ('real_to_real_vector','real_vector_to_real_vector') for r in entry.get('callbacks',{}).values()):
        has_state_callback=any(r['signature']=='state_to_real_vector'
                               for r in entry.get('callbacks',{}).values())
        header=[h for h in header if 'Pure scalar callback contract:' not in h
                and (has_state_callback or ('State/output callbacks' not in h and 'invalid returned state' not in h))]
        header[-3:-3]=[
            ' * Vector-output callbacks fill the requested writable doubles and return 0 on success.',
            ' * Output storage is borrowed for the callback only; never retain its pointer.',
            ' * Nonzero callback status preserves caller output buffers and returns configured error status.']
    if any(r['signature'] in ('real_vector_to_real_impure','real_vector_to_real_vector')
           for r in entry.get('callbacks',{}).values()):
        header=[h for h in header if 'Pure callback contract:' not in h
                and 'Pure scalar callback contract:' not in h]
        header[-3:-3]=[' * Non-pure vector callbacks may update caller context; input vectors remain read-only.',
                       ' * Input vectors are borrowed for the callback only; never retain their pointers.']
    if any(callback_support.array_output_callbacks.is_output(r) or
           callback_support.multi_array_callbacks.is_output(r)
           for r in entry.get('callbacks',{}).values()):
        header=[h for h in header if 'Pure scalar callback contract:' not in h
                and 'Scalar-statistic inputs are borrowed/read-only' not in h]
        header[-3:-3]=[
            ' * Scalar/array callbacks use explicit per-axis extents and column-major array storage.',
            ' * Input arrays are borrowed/read-only; fill every requested output element and return 0.',
            ' * Nonzero callback status preserves ordinary caller outputs and skips later foreign callbacks.',
            ' * Never retain array pointers; context side effects cannot be rolled back.']
    if any(callback_support.borrowed_vector_callbacks.is_output(rule)
           for rule in entry.get('callbacks',{}).values()):
        header=[h for h in header if 'Pure scalar callback contract:' not in h
                and 'Scalar-statistic inputs are borrowed/read-only' not in h]
        header[-3:-3] = [
            ' * Allocated-vector callbacks return a borrowed contiguous real buffer and count.',
            ' * Input vectors are borrowed/read-only; callback context may be mutated and is not rolled back.',
            ' * A nonempty result needs a valid pointer; empty results may use NULL.',
            ' * Keep result storage alive through the outer call; the adapter copies it and never frees it.',
              ' * Nonzero callback status, negative counts and nonempty NULL results fail the call.']
        for name, rule in entry.get('callbacks', {}).items():
            if rule['signature'] in ('real_vector_to_real', 'two_real_vectors_to_real'):
                header[-3:-3] = [
                    f' * Callback {name} is pure: do not mutate inputs, context or external/global state.']
    if any(callback_support.owned_output_callbacks.is_output(rule)
           for rule in entry.get('callbacks',{}).values()):
        header=[h for h in header if 'Pure scalar callback contract:' not in h
                and 'Scalar-statistic inputs are borrowed/read-only' not in h]
        header[-3:-3]=[
            ' * Owned-result callbacks borrow read-only inputs; complex inputs use real/imaginary pairs.',
            ' * Return 0 with a new independent non-NULL owner; ownership transfers to the native consumer.',
            ' * Native consumers must release or publish each received owner, including on later errors.',
            ' * Failed/null callback results are rejected; returned owners are released on callback failure.']
    if any(r['signature']=='integer_and_vector_to_real_pair' for r in entry.get('callbacks',{}).values()):
        header=[h for h in header if 'Pure scalar callback contract:' not in h]
        header[-3:-3]=[
            ' * Integer/vector callbacks borrow read-only inputs and write two real scalar outputs.',
            ' * Return 0 on success; nonzero status preserves caller outputs and returns configured error status.',
            ' * Neither input nor output pointers may be retained; context side effects are not rolled back.']
    if any(callback_support.scalar_callbacks.is_scalar(r) for r in entry.get('callbacks', {}).values()):
        header = [h.replace('Values are borrowed/read-only', 'Vector inputs are borrowed/read-only')
                  .replace('Pure callback contract:', 'Pure vector callback contract:') for h in header]
        if not any(callback_support.vector_count(r) for r in entry['callbacks'].values()):
            header = [h for h in header if 'Vector inputs are borrowed/read-only' not in h
                      and 'Pure vector callback contract:' not in h]
        pure_scalar=any(r['signature']=='pure_reals_to_real' for r in entry['callbacks'].values())
        if pure_scalar:
            header[-3:-3] = [
                ' * Pure scalar callback inputs are passed by value.',
                ' * Pure scalar callbacks must not mutate inputs, context, or external/global state.']
        if any(callback_support.scalar_callbacks.is_scalar(r) and r['signature']!='pure_reals_to_real'
               for r in entry['callbacks'].values()):
            header[-3:-3] = [
                (' * Other scalar' if pure_scalar else ' * Scalar')+
                ' callback inputs are passed by value; context changes follow the native non-pure contract.',
                ' * Callback side effects outside result buffers are not rolled back.']
        if any(callback_support.scalar_callbacks.has_vector(r) for r in entry['callbacks'].values()):
            header[-3:-3] = [
                ' * Scalar/vector callbacks borrow read-only parameter arrays; count may be zero.',
                ' * Native parameter counts exceeding C int range return NaN without invoking the callback.']
    if complex_args:
        record['complex_arrays'] = record_complex
    if entry.get('opaque_handles'):
        record['opaque_handles'] = entry['opaque_handles']
        header[-3:-3] = [' * Opaque inputs must be live handles of the reviewed type, or NULL where documented.',
                        ' * Do not dereference/copy ownership; destruction invalidates all aliases.',
                        ' * Handle outputs are owning; release exactly once with the configured destructor.']
        if entry.get('callbacks'):
            header[-3:-3] = [
                ' * Newly owned handles are staged; C callback failure releases them before returning.',
                ' * Existing caller handle slots remain unchanged on callback failure.',
                ' * Native destructors must be infallible for valid newly owned objects.']
    if entry.get('borrowed_handle_arrays'):
        record['borrowed_handle_arrays']=entry['borrowed_handle_arrays']
        header[-3:-3]=[
            ' * Pointer arrays borrow live handles of the reviewed type for the duration of the call.',
            ' * Repeated input handles are permitted; no ownership is transferred.',
            ' * Keep every referenced object alive and exclude concurrent destruction or mutation.']
    if entry.get('optional_arrays'):
        record['optional_arrays'] = entry['optional_arrays']
        header[-3:-3] = [' * Optional-array flags: 0 absent, 1 present; other values preserve outputs and return invalid status.',
                        ' * Buffers remain required and fully sized when absent, but are not read.']
    if entry.get('optional_outputs'):
        record['optional_outputs'] = entry['optional_outputs']
        header[-3:-3] = [
            ' * Optional-output flags: 0 absent, 1 present; other values return invalid status unchanged.',
            ' * Output buffers remain valid/full-sized when absent and are never accessed in that case.',
            ' * Optional outputs publish only on native success; absence and failure preserve caller buffers.']
    if entry.get('text_inputs'):
        record['text_inputs']=entry['text_inputs']
        header[-3:-3] = [
            ' * Text inputs use printable ASCII bytes with explicit lengths; exclude the NUL terminator.',
            ' * Invalid text lengths or bytes return invalid status without native execution or output writes.']
    if entry.get('character_inputs'):
        record['character_inputs']=entry['character_inputs']
        enum_note = (' * Enum character inputs use reviewed integer codes; text inputs use separate byte buffers.'
                     if entry.get('text_inputs') else
                     ' * Character inputs use reviewed integer enums; no character buffers cross the ABI.')
        header[-3:-3] = [enum_note,
                        ' * Unknown enum values return invalid status without native execution or output writes.']
    if entry.get('optional_scalars'):
        record['optional_scalars']=entry['optional_scalars']
        scalar_transport=(' * Complex scalar placeholders use double-pair buffers; other scalars are passed by value.'
                          if any(metadata[a]['category']=='complex' for a in entry['optional_scalars']) else
                          ' * Scalar values are passed by value and ignored when absent; native defaults remain authoritative.')
        header[-3:-3] = [' * Optional scalar inputs: 0 absent, 1 present; other flag values return invalid status unchanged.',
                        scalar_transport]
    if complex_scalars.arguments(entry):
        record['complex_scalars']={a:'interleaved_f64' for a in complex_scalars.arguments(entry)}
    if entry.get('state_codecs'):
        record['state_codecs'] = entry['state_codecs']
        for arg, codec in entry['state_codecs'].items():
            header[-3:-3] = [f" * {arg}: caller-owned int64_t[{codec['length']}]; invalid state returns {codec['invalid_status']} unchanged.",
                            ' * State is validated even for empty calls and exported after native numerical errors.']
    if policy.get('optional_status'):
        record['optional_status_promoted_to_required'] = True
    if policy.get('logical_inputs'):
        record['logical_inputs'] = policy['logical_inputs']
    if policy.get('logical_outputs'):
        record['logical_outputs']=policy['logical_outputs']
        for arg,mapping in policy['logical_outputs'].items():
            header[-3:-3]=[f" * {arg}: C int output, false={mapping['false']}, true={mapping['true']}."]
            if not mapping.get('publish_on_error',True):
                header[-3:-3]=[f' * {arg}: publishes only on status 0; failure preserves the caller buffer.']
        if any(not m.get('publish_on_error',True) for m in policy['logical_outputs'].values()):
            header[-3:-3]=[' * Other required logical outputs retain native failure metadata; optional outputs publish only on success.']
        else:
            header[-3:-3]=[' * Required logical outputs retain native failure metadata; optional outputs publish only on success.']
        logical_arrays=[a for a in policy['logical_outputs'] if metadata[a]['rank']]
        if logical_arrays:
            record['logical_array_outputs']=logical_arrays
            header[-3:-3]=[
                ' * Logical arrays use C int element buffers, not native logical or C bool storage.',
                ' * Nonempty logical-array element counts must fit the default/C integer; overflow returns invalid status.',
                f" * Logical stage allocation failure returns status {policy['output_error_status']} before native execution."]
    if entry.get('shape_contract'):
        record['shape_contract'] = entry['shape_contract']
    if entry.get('length_choices'):
        record['length_choices'] = entry['length_choices']
        header[-3:-3] = [f" * Required: {dim} in ({shape_contracts.choice_text(rule)}); invalid status preserves output."
                         for dim, rule in entry['length_choices'].items()]
    for key in ('integer_limits', 'integer_sums', 'integer_kinds', 'allocatable_outputs',
                'output_error_status', 'dimension_inputs', 'explicit_input_shapes', 'required_optional_outputs',
                'nullable_callbacks', 'native_array_attributes'):
        if policy.get(key):
            record[key] = policy[key]
    if entry.get('dimension_maxima'):
        record['dimension_maxima']=entry['dimension_maxima']
        header[-3:-3]=[f' * Required C extent range: {entry["dimensions"][dim]} <= {dim} <= {maximum}; invalid status preserves outputs.'
                       for dim,maximum in entry['dimension_maxima'].items()]
    if entry.get('conditional_dimension_maxima'):
        record['conditional_dimension_maxima']=entry['conditional_dimension_maxima']
        header[-3:-3]=conditional_dimensions.header(entry['conditional_dimension_maxima'])
    if entry.get('fixed_dimensions'):
        record['fixed_dimensions']=entry['fixed_dimensions']
        header[-3:-3]=[f' * Fixed native input extent: {dim} == {value}; mismatch preserves outputs.'
                       for dim,value in entry['fixed_dimensions'].items()]
    if promoted_outputs := entry.get('required_optional_outputs'):
        header[-3:-3]=[' * Required native optional outputs: '+', '.join(promoted_outputs)+'.',
                        ' * These are present on every call and follow ordinary adapter output-publication rules.']
    if policy.get('integer_limits') or policy.get('integer_sums'):
        header[-3:-3] = [f" * Required integer range: {r['minimum']} <= {a} <= {r['maximum']}."
                         for a, r in policy.get('integer_limits', {}).items()]
        header[-3:-3] = [f" * Required widened bound: sum(abs({a})) <= {ceiling}."
                         for a, ceiling in policy.get('integer_sums', {}).items()]
        header[-3:-3] = [f" * Rejected integer guards return status {policy['invalid_status']} with output unchanged."]
    if 'result_argument' in entry:
        record.update(interface='explicit_shape_function', result_argument=entry['result_argument'])
        if entry.get('result_extents'):
            record['native_result_extents'] = entry['result_extents']
    if policy.get('scalar_only'):
        record['interface'] = 'scalar_function' if 'result_argument' in entry else 'scalar_subroutine'
        header = [line for line in header if not any(text in line for text in
                  ('Explicit-shape arrays:', 'All array pointers', 'Invalid extents'))]
    if entry.get('synthetic_status'):
        record['synthetic_status'] = True
    if 'result_argument' in entry or entry.get('synthetic_status'):
        header[-3:-3] = [' * Status 0 means the call was valid; native numerical NaN/infinity is retained.']
        header = [line.replace(' * Other status/output behavior is inherited from the native procedure. */',
                               ' * Numerical parameter errors use native values, not call-level statuses. */')
                  for line in header]
    return lines, header, record


def integer_literal(value):
    """Spell the signed minimum without an out-of-range positive literal."""
    if value == -(2**63):
        return '(-9223372036854775807_c_int64_t-1_c_int64_t)'
    return f'{value}_c_int64_t'
