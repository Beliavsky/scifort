# SPDX-License-Identifier: MIT
"""Review pure public logical predicates for native value-object completion."""
import hashlib
import os
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def ordinary_scalar(node, name):
    for statement in walk(node):
        category = type(statement).__name__
        if 'Coarray' in category or 'Codimension' in category:
            raise ValueError('completion functions do not support coarrays')
        if category in ('Pointer_Stmt', 'Allocatable_Stmt', 'Dimension_Stmt',
                        'Target_Stmt', 'Save_Stmt', 'External_Stmt', 'Value_Stmt',
                        'Volatile_Stmt', 'Asynchronous_Stmt', 'Contiguous_Stmt',
                        'Optional_Stmt'):
            if re.search(r'\b'+re.escape(name)+r'\b', str(statement).lower()):
                raise ValueError('completion function values must be ordinary scalars')


def prepare(descriptor, label, config, root, types, imports):
    if (not isinstance(descriptor, dict)
            or set(descriptor) != {'source', 'module', 'procedure'}
            or not isinstance(descriptor['source'], str) or not descriptor['source']):
        raise ValueError('completion function requires exact source/module/procedure')
    module = generate.identifier(descriptor['module'])
    procedure = generate.identifier(descriptor['procedure'])
    path = (root/descriptor['source']).resolve()
    if module == config['module'] or path == (root/config['output']).resolve():
        raise ValueError('completion provider must differ from the generated module/output')
    text = path.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):
        raise ValueError('completion provider requires tracked plain Fortran')
    try:
        tree, _ = audit_parser.parse(text)
    except (AssertionError, generate.FortranSyntaxError) as error:
        raise ValueError('completion provider cannot be inspected as supported Fortran') from error
    modules = [n for n in walk(tree, F.Module) if str(n.content[0].items[1]).lower() == module]
    if len(modules) != 1:
        raise ValueError('completion provider must define exactly one reviewed module')
    provider = modules[0]
    if procedure not in generate.public_api(path, module, tree=tree):
        raise ValueError('completion function must be public in its reviewed provider')
    parts = [n for n in provider.content if isinstance(n, F.Module_Subprogram_Part)]
    candidates = [n for part in parts for n in part.content
                  if isinstance(n, F.Function_Subprogram)
                  and str(n.content[0].items[1]).lower() == procedure]
    if len(candidates) != 1:
        raise ValueError('completion requires one concrete local module function')
    node = candidates[0]
    prefix = str(node.content[0].items[0] or '').lower()
    if (not re.search(r'\b(?:pure|elemental)\b', prefix)
            or re.search(r'\bimpure\b', prefix)):
        raise ValueError('completion function must be pure')
    arguments = audit_parser.arguments(node, discover.arguments)
    if (len(arguments) != 1 or arguments[0]['rank'] or arguments[0].get('assumed_rank')
            or arguments[0]['optional'] or set(arguments[0]['attributes']) != {'intent(in)'}):
        raise ValueError('completion function needs one ordinary read-only scalar object')
    match = re.fullmatch(r'(?:type|class)\(([a-z][a-z0-9_]*)\)',
                         (arguments[0]['type'] or '').replace(' ', ''))
    ordinary_scalar(node, arguments[0]['name'])
    owner = types[label]['policy']
    native_imports = dict(discover.imports(provider), **discover.imports(node))
    if (not match or native_imports.get(match[1], (module, match[1]))
            != (owner['module'], owner['type'])):
        raise ValueError('completion object identity disagrees with its reviewed owner')
    suffix = node.content[0].items[3]
    if suffix is None or suffix.items[0] is None or suffix.items[1] is not None:
        raise ValueError('completion function needs an explicit ordinary result')
    result_name = str(suffix.items[0]).lower()
    ordinary_scalar(node, result_name)
    result = discover.declarations(node).get(result_name)
    if result is None:
        specs = [p for p in node.content[0].items[0].items if isinstance(p, F.Intrinsic_Type_Spec)]
        if len(specs) != 1:
            raise ValueError('completion function needs a default logical result')
        result = dict(type=str(specs[0]).lower(), rank=0, attributes=[])
    if result['type'] != 'logical' or result['rank'] or result['attributes']:
        raise ValueError('completion function must return an ordinary default logical scalar')
    if imports is None:
        raise ValueError('completion function requires module-level import collection')
    identity = (module, procedure, os.path.normcase(str(path)))
    alias = 'fb_completion_'+hashlib.sha256((module+'\0'+procedure).encode('ascii')).hexdigest()[:20]
    if alias in imports and imports[alias] != identity:
        raise ValueError('completion function import aliases collide')
    imports[alias] = identity
    return alias
