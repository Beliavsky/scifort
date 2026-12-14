# SPDX-License-Identifier: MIT
"""Review allocated native array arguments stored in an owned value component."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate


def numeric_identity(native_type, imports, module):
    """Compare categories and exact named-kind providers, without evaluating kinds."""
    match = re.fullmatch(r'(real|complex|integer|logical)(?:\((?:kind=)?([a-z][a-z0-9_]*)\))?',
                         (native_type or '').lower().replace(' ', ''))
    if not match:
        raise ValueError('owned components require numeric or logical array values')
    kind = match[2]
    return match[1], imports.get(kind, (module, kind)) if kind else None


def review(component, info, access, node, tree, config, owner, root):
    """Return a public field name after checking its allocation, rank and kind."""
    if not isinstance(component, str):
        raise ValueError('owned component must name a public array field')
    generate.identifier(component)
    if root is None:
        raise ValueError('owned component review requires the source root')
    if access not in ('read', 'snapshot', 'transactional'):
        raise ValueError('owned components require read, snapshot or transactional access')
    expected = 'intent(inout)' if access == 'transactional' else 'intent(in)'
    attrs = set(info['attributes'])
    rank = info['rank']
    if (type(rank) is not int or not 1 <= rank <= 15 or info.get('assumed_rank')
            or attrs != {'allocatable', expected}|({'optional'} if info['optional'] else set())
            or (info.get('shape') or '').replace(' ', '') != ','.join(':' for _ in range(rank))):
        raise ValueError('owned components require allocatable deferred-shape native input/inout arrays')
    native_module = next(m for m in walk(tree, F.Module)
                         if str(m.content[0].items[1]).lower() == config['native_module'])
    imports = dict(discover.imports(native_module), **discover.imports(node))
    kind = re.fullmatch(r'(?:real|complex|integer|logical)\((?:kind=)?([a-z][a-z0-9_]*)\)',
                        (info['type'] or '').replace(' ', ''))
    if kind and kind[1] in discover.declarations(node):
        raise ValueError('owned component arguments cannot use a procedure-local kind declaration')
    native_identity = numeric_identity(info['type'], imports, config['native_module'])
    policy = owner['policy']
    path = (root/policy['source']).resolve()
    provider_tree = tree if path == (root/config['source']).resolve() else audit_parser.parse(
        path.read_text(encoding='utf-8'))[0]
    provider = next(m for m in walk(provider_tree, F.Module)
                    if str(m.content[0].items[1]).lower() == policy['module'])
    typ = next(t for t in walk(provider, F.Derived_Type_Def)
               if str(t.content[0].items[1]).lower() == policy['type'])
    private = any(isinstance(n, F.Private_Components_Stmt) for n in walk(typ))
    found = []
    for declaration in walk(typ, F.Data_Component_Def_Stmt):
        native_type, attributes, entities = declaration.items
        field_attrs = {str(a).lower().replace(' ', '') for a in attributes.items} if attributes else set()
        for entity in entities.items:
            if str(entity.items[0]).lower() != component:
                continue
            shape = entity.items[1]
            if shape is None and attributes:
                dimensions = [a for a in attributes.items if str(a).lower().startswith('dimension')]
                if dimensions:
                    shape = dimensions[0].items[1]
            found.append((str(native_type), field_attrs, entity, shape))
    if len(found) != 1:
        raise ValueError('owned component must name one declared public array field')
    native_type, field_attrs, entity, shape = found[0]
    if ('private' in field_attrs or private and 'public' not in field_attrs
            or 'allocatable' not in field_attrs or entity.items[2] is not None
            or any(a not in ('allocatable', 'public', 'private') and not a.startswith('dimension(')
                   for a in field_attrs)
            or shape is None or len(shape.items) != rank
            or str(shape).replace(' ', '') != ','.join(':' for _ in range(rank))):
        raise ValueError('owned component must be a public deferred-shape allocatable array of matching rank')
    identity = numeric_identity(native_type, discover.imports(provider), policy['module'])
    if identity != native_identity:
        raise ValueError('owned component category/kind disagrees with the native array provider')
    return component
