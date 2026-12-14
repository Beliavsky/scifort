# SPDX-License-Identifier: MIT
"""Construct reviewed public numeric records in an existing owning box."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import forward_methods
import forward_owned_results
import fortran_lines
import generate
import forward_integer_kinds


def prepare(entry, config, tree, root, types, comment, dtype, *, completion_imports=None,
            integer_imports=None):
    required = {'name', 'type', 'destination', 'components', 'completion',
                'description', 'argument_docs'}
    if not isinstance(entry, dict) or set(entry)-{'integer_kinds'} != required:
        raise ValueError('value constructor requires reviewed components and completion')
    for key in ('name', 'type', 'destination'):
        generate.identifier(entry[key])
    label = entry['type']
    if label not in types:
        raise ValueError('value constructor requires a reviewed owning type')
    policy = types[label]['policy']
    path = (root/policy['source']).resolve()
    if path != (root/config['source']).resolve():
        tree, _ = audit_parser.parse(path.read_text(encoding='utf-8'))
    _, typ = forward_methods.type_node(tree, policy['module'], policy['type'])
    attributes = typ.content[0].items[0]
    if (typ.content[0].items[2] is not None
            or attributes and any(str(a).lower() != 'public' for a in attributes.items)
            or any(isinstance(n, F.Private_Components_Stmt) for n in walk(typ))):
        raise ValueError('value constructors require an entirely public numeric record')
    components = entry['components']
    if not isinstance(components, dict) or not components:
        raise ValueError('value constructor components must be a nonempty shape mapping')
    declared = {}
    kinds=entry.get('integer_kinds',{})
    if (not isinstance(kinds,dict) or 'integer_kinds' in entry and not kinds
            or set(kinds)-set(components)):
        raise ValueError('constructor integer_kinds must review known integer components')
    kind = re.escape(config['kind_name'])
    for declaration in walk(typ, F.Data_Component_Def_Stmt):
        native_type, attributes, entities = declaration.items
        attrs = {str(a).lower().replace(' ', '') for a in attributes.items} if attributes else set()
        for entity in entities.items:
            name = str(entity.items[0]).lower()
            shape = entity.items[1]
            if (name in declared or name not in components or entity.items[2] is not None
                    or attrs-{'public', 'allocatable'}
                    or not re.fullmatch(r'integer(?:\((?:kind=)?[a-z][a-z0-9_]*\))?|logical|'
                                        r'(?:real|complex)\((?:kind=)?'+kind+r'\)',
                                        str(native_type).lower().replace(' ', ''))):
                raise ValueError('value constructors require all public numeric value components')
            rank = len(shape.items) if shape else 0
            if (not 0 <= rank <= 15 or (rank and ('allocatable' not in attrs
                    or str(shape).replace(' ', '') != ','.join(':' for _ in range(rank))))
                    or not rank and 'allocatable' in attrs):
                raise ValueError('record components must be scalars or deferred-shape allocated arrays')
            if str(native_type).lower().strip()=='logical' and rank:
                raise ValueError('logical record components currently require scalars')
            dimensions = components[name]
            if not isinstance(dimensions, list) or len(dimensions) != rank:
                raise ValueError('constructor shape review must match each component rank')
            native_type=str(native_type).lower().replace(' ','')
            result_type=(forward_integer_kinds.prepare_component(kinds[name],native_type,
                         tree,policy['module'],integer_imports) if name in kinds
                         else dtype(dict(type=native_type),config['kind_name']))
            declared[name] = (result_type, dimensions)
    if set(declared) != set(components):
        raise ValueError('constructor components must exactly cover the native record')
    status, destination = config['status_argument'], entry['destination']
    names = [*components, destination, status]
    if {rule['kind'] for rule in kinds.values()} & set(names):
        raise ValueError('constructor arguments must not shadow their integer kinds')
    reserved = {'size', 'allocated', 'move_alloc', 'c_associated', 'c_f_pointer',
                config['kind_name'], entry['name']}
    if len(names) != len(set(names)):
        raise ValueError('constructor argument names must be distinct')
    for name in names:
        generate.identifier(name)
        if name.startswith('fb_') or name in reserved:
            raise ValueError('constructor arguments collide with generated names')
    docs = entry['argument_docs']
    if not isinstance(docs, dict) or set(docs) != set(names):
        raise ValueError('constructor argument_docs must describe every argument')
    origins, checks = {}, []
    for name, (_, dimensions) in declared.items():
        for axis, dimension in enumerate(dimensions, 1):
            generate.identifier(dimension)
            if dimension in names or dimension.startswith('fb_'):
                raise ValueError('constructor dimension names must be distinct from arguments')
            expression = 'size('+name+','+str(axis)+')'
            if dimension in origins:
                checks.append('        if ('+expression+'/='+origins[dimension]+') return')
            else:
                origins[dimension] = expression
    body = ['    recursive subroutine '+entry['name']+'('+','.join(names)+')',
            '        !! '+comment(entry['description'])]
    for dimension, expression in origins.items():
        body += ['        !! @dimension '+dimension+' = '+expression,
                 '        !! @require '+dimension+' >= 0']
    for name in components:
        datatype, dimensions = declared[name]
        shape = '('+','.join(':' for _ in dimensions)+')' if dimensions else ''
        shape_doc = 'shape ('+','.join(dimensions)+'); ' if dimensions else ''
        body += ['        '+datatype+', intent(in) :: '+name+shape+' !! '+shape_doc+comment(docs[name])]
    body += ['        type(c_ptr), intent(in) :: '+destination+' !! '+comment(docs[destination]),
             '        integer, intent(out) :: '+status+' !! '+comment(docs[status]),
             '        type('+types[label]['box']+'), pointer :: fb_destination',
             '        type('+types[label]['alias']+'), allocatable :: fb_value',
             '        integer :: fb_allocation',
             '        '+status+'='+str(config['invalid_status']), *checks,
             '        if (.not.c_associated('+destination+')) return',
             '        call c_f_pointer('+destination+',fb_destination)',
             '        if (.not.allocated(fb_destination%value)) return',
             '        '+status+'='+str(policy['allocation_status']),
             '        allocate(fb_value,stat=fb_allocation)',
             '        if (fb_allocation/=0) return']
    for name in components:
        _, dimensions = declared[name]
        if dimensions:
            extents = ','.join('size('+name+','+str(i)+')' for i in range(1, len(dimensions)+1))
            body += ['        allocate(fb_value%'+name+'('+extents+'),stat=fb_allocation)',
                     '        if (fb_allocation/=0) return']
        body += ['        fb_value%'+name+'='+name]
    if entry['completion'] is None:
        # This is a reviewed data copy, not a numerical constructor. Native
        # consumers remain responsible for interpreting/validating the record.
        body += ['        '+status+'=0']
    else:
        body += forward_owned_results.completion_lines(entry['completion'], label, tree,
            config, root, types, actual='fb_value', imports=completion_imports)
    body += ['        if ('+status+'/=0) return',
             '        call move_alloc(fb_value,fb_destination%value)',
             '    end subroutine '+entry['name']]
    return fortran_lines.fold(body), label
