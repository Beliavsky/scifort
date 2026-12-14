# SPDX-License-Identifier: MIT
"""Transactional native function values assigned to reviewed opaque boxes."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import forward_methods
import forward_completion_functions


def readonly_method(method, label, config, root, types):
    """Resolve a concrete public function with only one read-only receiver."""
    method = generate.identifier(method)
    policy = types[label]['policy']
    parsed, _ = audit_parser.parse((root/policy['source']).read_text(encoding='utf-8'))
    module, typ = forward_methods.type_node(parsed, policy['module'], policy['type'])
    bindings = [b for b in walk(typ, F.Specific_Binding) if str(b.items[3]).lower() == method]
    if len(bindings) != 1:
        raise ValueError('owned result completion needs a concrete public status method')
    implementation = str(bindings[0].items[4] or bindings[0].items[3]).lower()
    nodes = [n for n in walk(module, F.Function_Subprogram)
             if str(n.content[0].items[1]).lower() == implementation]
    if len(nodes) != 1:
        raise ValueError('owned result status method must be a local function')
    args = audit_parser.arguments(nodes[0], discover.arguments)
    if (len(args) != 1 or args[0]['rank'] or args[0]['optional']
            or set(args[0]['attributes']) != {'intent(in)'}
            or args[0]['type'].replace(' ', '') not in
            ('type('+policy['type']+')', 'class('+policy['type']+')')):
        raise ValueError('owned result status method requires only a read-only scalar receiver')
    receiver = args[0]['name']
    local_config = dict(config, source=policy['source'], native_module=policy['module'])
    entry = dict(target=method, method_receiver=receiver,
                 owned_arguments={receiver:dict(type=label, access='read')})
    node, _ = forward_methods.resolve(local_config, entry, parsed,
        (root/policy['source']).resolve(), root, types)
    return node, method


def ordinary_result(node, name):
    """Reject separate attributes omitted by the declaration-only inventory."""
    for statement in walk(node):
        if type(statement).__name__ in ('Pointer_Stmt', 'Allocatable_Stmt',
                'Dimension_Stmt', 'Target_Stmt', 'Save_Stmt', 'External_Stmt'):
            if re.search(r'\b'+re.escape(name)+r'\b', str(statement).lower()):
                raise ValueError('reviewed method result must be an ordinary scalar')


def completion_lines(completion, label, tree, config, root, types, actual='fb_result',
                     *, imports=None):
    """Validate a status component/method or an explicitly mapped logical predicate."""
    if not isinstance(completion, dict) or set(completion) not in (
            {'component'}, {'method'}, {'method', 'success', 'failure_status'},
            {'function', 'success', 'failure_status'}):
        raise ValueError('owned result completion requires a reviewed component, method or pure function')
    predicate = 'success' in completion
    if predicate:
        if (type(completion['success']) is not bool
                or type(completion['failure_status']) is not int
                or not 0 < completion['failure_status'] < 2**31):
            raise ValueError('logical completion needs boolean success and positive C integer failure_status')
    if 'function' in completion:
        alias = forward_completion_functions.prepare(completion['function'], label, config,
                                                      root, types, imports)
        expected = '.true.' if completion['success'] else '.false.'
        return ['        '+config['status_argument']+'=merge(0,'+str(completion['failure_status'])+','
                +alias+'('+actual+') .eqv. '+expected+')']
    if 'component' in completion:
        return forward_methods.status_lines(
            dict(argument='value', component=completion['component']),
            dict(owned_arguments=dict(value=dict(type=label))), tree, config, root, types,
            dict(actuals=dict(value=actual)))
    node, method = readonly_method(completion['method'], label, config, root, types)
    suffix = node.content[0].items[3]
    if suffix is None or suffix.items[0] is None or suffix.items[1] is not None:
        raise ValueError('owned result status method needs an explicit result')
    ordinary_result(node, str(suffix.items[0]).lower())
    result = discover.declarations(node).get(str(suffix.items[0]).lower())
    if result is None:
        prefix = node.content[0].items[0]
        specs = [p for p in (prefix.items if prefix else ()) if isinstance(p,F.Intrinsic_Type_Spec)]
        if len(specs) != 1:
            raise ValueError('owned result status method needs a declared integer result')
        result = dict(type=str(specs[0]).lower(), rank=0, attributes=[])
    if predicate:
        if result['type'] != 'logical' or result['rank'] or result['attributes']:
            raise ValueError('logical completion method must return a plain default logical scalar')
        expected = '.true.' if completion['success'] else '.false.'
        return ['        '+config['status_argument']+'=merge(0,'+str(completion['failure_status'])+','
                +actual+'%'+method+'() .eqv. '+expected+')']
    if result['type'] != 'integer' or result['rank'] or result['attributes']:
        raise ValueError('owned result status method must return a plain default integer scalar')
    return ['        '+config['status_argument']+'='+actual+'%'+method+'()']


def preconditions(entry, tree, config, root, types, objects):
    """Review object completion before evaluating a potentially unsafe native result.

    An evaluated precondition is a read-only, no-extra-argument method returning
    the same ordinary native type. Its temporary stays invocation-local and is
    never committed to the caller's box.
    """
    output = dict(declarations=[], lines=[])
    if 'object_preconditions' not in entry:
        return output
    rules = entry['object_preconditions']
    mapping = entry.get('owned_arguments', {})
    if not isinstance(rules, dict) or not rules or set(rules)-set(mapping):
        raise ValueError('object_preconditions must review known native owned arguments')
    for argument, completion in rules.items():
        label = mapping[argument]['type']
        actual = objects['actuals'][argument]
        if isinstance(completion, dict) and set(completion) == {'evaluate'}:
            evaluation = completion['evaluate']
            if not isinstance(evaluation, dict) or set(evaluation) != {'method', 'completion'}:
                raise ValueError('evaluated precondition requires method and completion')
            node, method = readonly_method(evaluation['method'], label, config, root, types)
            suffix = node.content[0].items[3]
            if suffix is None or suffix.items[0] is None or suffix.items[1] is not None:
                raise ValueError('precondition method needs an explicit ordinary native result')
            ordinary_result(node, str(suffix.items[0]).lower())
            result = discover.declarations(node).get(str(suffix.items[0]).lower())
            policy = types[label]['policy']
            if (result is None or result['rank'] or result['attributes']
                    or result['type'].replace(' ', '') != 'type('+policy['type']+')'):
                raise ValueError('precondition method must return the same ordinary native type')
            temporary = 'fb_precondition_'+argument
            output['declarations'].append('        type('+types[label]['alias']+') :: '+temporary)
            output['lines'].append('        '+temporary+'='+actual+'%'+method+'()')
            actual = temporary
            completion = evaluation['completion']
        output['lines'] += completion_lines(completion, label, tree, config, root, types,
            actual=actual, imports=objects.setdefault('completion_imports', {}))
        output['lines'].append('        if ('+config['status_argument']+'/=0) return')
    return output


def output_completions(entry, node, tree, config, root, types, objects):
    """Validate staged subroutine object outputs before capacities or commits."""
    outputs=objects.get('output_completions',{})
    if not outputs:return []
    if (not isinstance(node,F.Subroutine_Subprogram)
            or any(k in entry for k in ('owned_result','owned_array_output','result_record',
                'output_record','result_argument','result_capacity','object_status'))
            or set(outputs)&set(entry.get('object_preconditions',{}))):
        raise ValueError('owned outputs require a subroutine without competing result protocols or output preconditions')
    lines=['        if ('+config['status_argument']+'/=0) return']
    for name,rule in outputs.items():
        lines+=completion_lines(rule['completion'],rule['type'],tree,config,root,types,
            actual=objects['actuals'][name],imports=objects.setdefault('completion_imports',{}))
        lines.append('        if ('+config['status_argument']+'/=0) return')
    return lines


def prepare(policy, result, args, node, tree, config, root, types, objects):
    """Add one stable destination box; commit only after native completion."""
    if (not isinstance(policy, dict) or set(policy)-{'commit_inputs','side_outputs'} != {'argument','type','completion'}
            or not isinstance(policy['type'], str) or policy['type'] not in types):
        raise ValueError('owned_result requires argument/type/completion and a reviewed owned type')
    name = generate.identifier(policy['argument']); label = policy['type']
    if name.startswith('fb_') or name == config['status_argument'] or name in {a['name'] for a in args}:
        raise ValueError('owned result destination must name a new nonreserved argument')
    spec = types[label]; owner = spec['policy']
    match = re.fullmatch(r'type\s*\(\s*([a-z][a-z0-9_]*)\s*\)', result['type'])
    if not match or result['rank'] or result['attributes']:
        raise ValueError('owned result must be an ordinary scalar native value')
    module = next(m for m in walk(tree,F.Module)
                  if str(m.content[0].items[1]).lower() == config['native_module'])
    imports = dict(discover.imports(module), **discover.imports(node))
    if imports.get(match[1], (config['native_module'],match[1])) != (owner['module'],owner['type']):
        raise ValueError('owned result identity disagrees with its reviewed type provider')
    commit_inputs=policy.get('commit_inputs',False)
    if ('commit_inputs' in policy and (commit_inputs is not True or not objects['mutable'])):
        raise ValueError('commit_inputs must explicitly select transactional native inputs')
    if (objects['mutable'] and not commit_inputs) or any(a['intent'] != 'in' and a['name'] != config['status_argument']
                                 and not a.get('_owned_side_output')
                                 and not a.get('_capacity_output')
                                 and not a.get('_native_completion_output')
                                 and not a.get('_value_transactional')
                                 for a in args):
        raise ValueError('owned result functions currently require read-only native inputs')
    if policy['completion'] is None:
        # Explicitly reviewed pure value construction has no native failure channel.
        # Inspect original dummies: promoted/omitted outputs must not bypass review.
        prefix = str(node.content[0].items[0] or '').lower()
        native = audit_parser.arguments(node, discover.arguments)
        if (not re.search(r'\b(?:pure|elemental)\b', prefix)
                or re.search(r'\bimpure\b', prefix)
                or any('intent(in)' not in a['attributes'] for a in native)
                or objects['mutable'] or 'side_outputs' in policy or commit_inputs):
            raise ValueError('unconditional owned values require a pure function with only read-only inputs')
        finish = ['        '+config['status_argument']+'=0']
    else:
        finish = completion_lines(policy['completion'],label,tree,config,root,types,
                                  imports=objects.setdefault('completion_imports', {}))
    pointer = 'fb_result_destination'
    objects['declarations'] += ['        type('+spec['box']+'), pointer :: '+pointer,
        '        type('+spec['alias']+'), allocatable :: fb_result',
        '        integer :: fb_result_allocation']
    objects['prepare'] += ['        '+config['status_argument']+'='+str(config['invalid_status']),
        '        if (.not.c_associated('+name+')) return']
    arrays = dict(objects.get('array_handles', []))
    for other in objects['actuals']:
        if other in arrays:
            index = arrays[other]
            objects['prepare'] += ['        do '+index+'=1,size('+other+')',
                '            if (c_associated('+name+','+other+'('+index+'))) return',
                '        end do']
            continue
        objects['prepare'] += ['        if (c_associated('+name+','+other+')) return']
    objects['prepare'] += ['        call c_f_pointer('+name+','+pointer+')',
        '        if (.not.allocated('+pointer+'%value)) return',
        '        '+config['status_argument']+'='+str(owner['allocation_status']),
        '        allocate(fb_result,stat=fb_result_allocation)',
        '        if (fb_result_allocation/=0) return']
    objects['used'].add(label)
    objects['commit'] += ['        call move_alloc(fb_result,'+pointer+'%value)']
    args.append(dict(name=name,type='type(c_ptr)',intent='in',rank=0,shape='',
                     attributes=['intent(in)'],optional=False,_owned=True))
    return finish


def side_outputs(policy, args, node, config, shapes=None):
    """Review ordinary outputs separately from the transactional native value.

    Required outputs are passed directly and may be overwritten on native error.
    Omission is permitted only for optional native outputs. Assumed-shape buffers
    require the distinct required_array action and an explicit shape review.
    """
    if not isinstance(policy, dict) or 'side_outputs' not in policy:
        return args
    rules = policy['side_outputs']
    native = {a['name']: a for a in args}
    if (not isinstance(node, F.Function_Subprogram) or not isinstance(rules, dict)
            or not rules or set(rules)-set(native)
            or config['status_argument'] in rules):
        raise ValueError('owned result side_outputs must review known function outputs')
    kind = re.escape(config['kind_name'])
    for name, action in rules.items():
        arg = native[name]
        ordinary_result(node, name)
        allowed = {'intent(out)', 'optional'} if arg['optional'] else {'intent(out)'}
        reviewed_array = (action == 'required_array' and 1 <= arg['rank'] <= 15
            and arg['shape'].replace(' ','') == ','.join(':' for _ in range(arg['rank']))
            and isinstance(shapes,dict) and isinstance(shapes.get(name),list)
            and len(shapes[name]) == arg['rank'])
        if reviewed_array:
            for dimension in shapes[name]:
                generate.identifier(dimension)
        if (action not in ('required', 'omit', 'required_array') or set(arg['attributes']) != allowed
                or arg.get('assumed_rank')
                or not re.fullmatch(r'integer|(?:real|complex)\((?:kind=)?'+kind+r'\)',
                                    arg['type'].replace(' ', ''))
                or action == 'required_array' and not reviewed_array
                or arg['rank'] and not reviewed_array and not re.fullmatch(r'[1-9][0-9]*(?:,[1-9][0-9]*)*',
                                                    arg['shape'].replace(' ', ''))
                or action == 'omit' and not arg['optional']):
            raise ValueError('owned side outputs require ordinary numeric scalars or explicitly reviewed arrays')
        if action in ('required', 'required_array'):
            arg.update(optional=False, attributes=['intent(out)'], _owned_side_output=True)
    return [a for a in args if rules.get(a['name']) != 'omit']
