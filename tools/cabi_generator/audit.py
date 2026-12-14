#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Report public procedure candidates without configured or observed C reachability."""
from __future__ import annotations
import argparse
from collections import defaultdict, deque
import hashlib
import json
import os
from pathlib import Path
import sys

from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import discover
import generate
import generation_cache
import audit_parser
import time


def public_exports(module):
    """Inventory AST declarations without imposing the generator's private-default policy."""
    spec = next((n for n in module.content if isinstance(n, F.Specification_Part)), None)
    body = next((n for n in module.content if isinstance(n, F.Module_Subprogram_Part)), None)
    procs = {str(n.content[0].items[1]).lower(): n for n in (body.content if body else ())
             if isinstance(n, (F.Function_Subprogram, F.Subroutine_Subprogram))}
    declared = set(procs) | set(discover.declarations(module)) | set(discover.imports(module))
    default, access = 'public', {}
    for node in (spec.content if spec else ()):
        if isinstance(node, F.Access_Stmt):
            mode, names = node.items
            if names is None:
                default = str(mode).lower()
            else:
                access.update((str(n).lower(), str(mode).lower()) for n in names.items)
        elif isinstance(node, F.Type_Declaration_Stmt) and node.items[1]:
            attrs = {str(a).lower() for a in node.items[1].items}
            for mode in ('private', 'public'):
                if mode in attrs:
                    access.update((str(e.items[0]).lower(), mode) for e in node.items[2].items)
        elif isinstance(node, F.Derived_Type_Def):
            attrs, name, _ = node.content[0].items
            name = str(name).lower()
            declared.add(name)
            for mode in ('private', 'public'):
                if attrs and mode in {str(a).lower() for a in attrs.items}:
                    access[name] = mode
        elif isinstance(node, F.Interface_Block) and isinstance(node.content[0].items[0], F.Name):
            declared.add(str(node.content[0].items[0]).lower())
    names = {n for n in declared if access.get(n, default) == 'public'}
    names.update(n for n, mode in access.items() if mode == 'public')
    return {n: procs.get(n) for n in sorted(names)}


def source_summary(path, root):
    """Persist declarations and call summaries, never parser objects or guessed contracts."""
    path, root = path.resolve(), root.resolve()
    text = path.read_text(encoding='utf-8')
    def inspect():
        if not generation_cache.cacheable_source(text):
            return dict(modules=[], error='INCLUDE/preprocessing inputs need explicit audit tracking')
        scan_text, omitted = audit_parser.literal_tables(text)
        projections = ['integer_literal_values_omitted'] if omitted else []
        try:
            tree = (audit_parser.parse_standard(scan_text) if omitted else
                    generation_cache.parse_source(path, retain=False))
        except generate.FortranSyntaxError:
            try:
                tree, compatibility = audit_parser.parse(scan_text)
                projections += compatibility
            except (generate.FortranSyntaxError, ValueError) as error:
                return dict(modules=[], error=str(error).replace(str(root), '.'))
        except OSError as error:
            return dict(modules=[], error=str(error).replace(str(root), '.'))
        modules = []
        for module in walk(tree, F.Module):
            name = str(module.content[0].items[1]).lower()
            try:
                api = public_exports(module)
            except ValueError as error:
                modules.append(dict(module=name, error=str(error)))
                continue
            body = next((n for n in module.content if isinstance(n, F.Module_Subprogram_Part)), None)
            procs = {str(n.content[0].items[1]).lower(): n for n in (body.content if body else ())
                     if isinstance(n, (F.Function_Subprogram, F.Subroutine_Subprogram))}
            spec = next((n for n in module.content if isinstance(n, F.Specification_Part)), None)
            generics = {}
            for block in (spec.content if spec else ()):
                if isinstance(block, F.Interface_Block) and isinstance(block.content[0].items[0], F.Name):
                    members = []
                    for statement in block.content[1:-1]:
                        if isinstance(statement, F.Procedure_Stmt) and str(statement.items[1]).lower() == 'module':
                            members.extend(str(n).lower() for n in statement.items[0].items)
                    generics[str(block.content[0].items[0]).lower()] = members
            common = discover.imports(module)
            graph, bindings, public = {}, {}, []
            for proc, node in procs.items():
                imported = dict(common, **discover.imports(node))
                declared = discover.declarations(node)
                calls = set()
                for cls in (F.Part_Ref, F.Function_Reference, F.Structure_Constructor, F.Call_Stmt):
                    for call in walk(node, cls):
                        local = str(call.items[0]).lower()
                        if local == audit_parser.ATAN_MARKER:
                            local = 'atan'
                        if local in declared or associated_name(call, local):
                            continue
                        if local in imported:
                            calls.add(tuple(imported[local]))
                        elif local in procs or local in generics:
                            calls.add((name, local))
                graph[proc] = [list(c) for c in sorted(calls)]
                symbol = discover.binding(node)
                if symbol:
                    bindings[proc] = symbol
            for generic, members in generics.items():
                graph[generic] = [[name, member] for member in members]
            for proc, node in api.items():
                if isinstance(node, (F.Function_Subprogram, F.Subroutine_Subprogram)):
                    public.append(dict(procedure=proc, kind='function' if isinstance(node, F.Function_Subprogram)
                                       else 'subroutine', arguments=audit_parser.arguments(node, discover.arguments)))
                elif proc in generics:
                    public.append(dict(procedure=proc, kind='generic', arguments=[], members=generics[proc]))
                else:
                    public.append(dict(procedure=proc, kind='unresolved_export', arguments=[]))
            modules.append(dict(module=name, procedures=public, calls=graph, bindings=bindings))
        return dict(modules=modules, syntax_projections=projections)
    eligible = generation_cache.cacheable_source(text)
    result = generation_cache.memo('audit-source', dict(path=str(path), root=str(root), text=text), inspect) if eligible else inspect()
    return dict(source=discover.relative(path, root), sha256=hashlib.sha256(text.encode()).hexdigest(), **result)


def associated_name(node, name):
    """Recognize lexically scoped array aliases before resolving imported calls."""
    parent = getattr(node, 'parent', None)
    while parent is not None:
        if isinstance(parent, F.Associate_Construct):
            associations = parent.content[0].items[1].items
            if any(str(item.items[0]).lower() == name for item in associations):
                return True
        parent = getattr(parent, 'parent', None)
    return False


def report(sources, abi_sources, root, policies=None, *, progress=False):
    root = root.resolve()
    native = set(discover.files(sources))
    paths = sorted(native | set(discover.files(abi_sources)))
    summaries = []
    for index, path in enumerate(paths, 1):
        if progress:
            print(f'Inspecting {index}/{len(paths)}: {discover.relative(path, root)}', file=sys.stderr, flush=True)
        summaries.append(source_summary(path, root))
    graph, seeds, records, errors, providers = {}, [], [], [], {}
    for summary in summaries:
        if 'error' in summary:
            errors.append(dict(source=summary['source'], reason=summary['error']))
        for module in summary['modules']:
            if 'error' in module:
                errors.append(dict(source=summary['source'], module=module['module'], reason=module['error']))
                continue
            name = module['module']
            if name in providers:
                raise ValueError(f'duplicate module provider: {name}')
            providers[name] = summary['source']
            for procedure, calls in module['calls'].items():
                key = (name, procedure)
                if key in graph:
                    raise ValueError(f'duplicate module/procedure provider: {name}.{procedure}')
                graph[key] = [tuple(c) for c in calls]
            seeds.extend(((name, procedure), symbol) for procedure, symbol in module['bindings'].items())
            if (root/summary['source']).resolve() in native:
                records.extend(dict(module=name, source=summary['source'], **row) for row in module['procedures'])
    reachable = defaultdict(set)
    for origin, symbol in seeds:
        queue, seen = deque([origin]), set()
        while queue:
            key = queue.popleft()
            if key in seen:
                continue
            seen.add(key)
            reachable[key].add(symbol)
            queue.extend(graph.get(key, ()))
    policies = policies or {}
    for row in records:
        key = (row['module'], row['procedure'])
        row['configured'] = policies.get(key, {})
        row['observed_c_symbols'] = sorted(reachable[key])
        row['classification'] = ('unresolved_export' if row['kind'] == 'unresolved_export' else
            'configured' if row['configured'] else 'reachable_from_c' if row['observed_c_symbols'] else 'candidate')
    records.sort(key=lambda r: (r['module'], r['procedure']))
    counts = {key: sum(r['classification'] == key for r in records)
              for key in ('configured', 'reachable_from_c', 'candidate', 'unresolved_export')}
    counts.update(source_errors=len(errors), public_exports=len(records))
    return dict(schema_version=1, scope='Explicit module-level public exports in the requested native sources only.',
                incomplete=bool(errors), counts=counts, procedures=records, errors=errors,
                source_sha256={s['source']: s['sha256'] for s in summaries},
                syntax_projections={s['source']: s['syntax_projections'] for s in summaries
                                    if s.get('syntax_projections')}, limitations=[
                    'C reachability is an observed call path, not a reviewed native-to-C argument contract.',
                    'Same-module calls and explicit ONLY imports/renames are followed conservatively; generic overloads are not selected.',
                    'Wildcard imports, external procedures, procedure pointers and type-bound calls are not resolved.',
                    'Unresolved exports (including public types/constants/reexports) and unparsed files are not declared missing APIs.',
                    'Array declarations are reported; mathematical shape constraints require a separate manual review.',
                    'Audit-only projections may omit long literal integer table values; declarations and original source hashes are retained.',
                    'Audit-only syntax projections preserve assumed-rank metadata and visit all SELECT RANK branches; they never feed wrapper generation.',
                    'Default-public modules expose known local/ONLY declarations; wildcard reexports remain unresolved.'])


def markdown(value, root, directory):
    cell = lambda s: str(s).replace('|', '\\|').replace('\n', ' ')
    lines = ['# Public API coverage candidates', '', value['scope'], '',
             f"Incomplete: {str(value['incomplete']).lower()}", '', '| Classification | Count |', '| --- | ---: |']
    lines += [f'| {k} | {v} |' for k, v in value['counts'].items()]
    lines += ['', '## Interpretation', ''] + ['- '+s for s in value['limitations']]
    lines += ['', '## Candidates without configured or observed C reachability', '',
              '| Source | Module | Export | Kind | Declared arrays (shape review required) |',
              '| --- | --- | --- | --- | --- |']
    for row in value['procedures']:
        if row['classification'] != 'candidate':
            continue
        target = Path(os.path.relpath(root/row['source'], directory)).as_posix()
        arrays = ', '.join(a['name']+': '+str(a['shape']) for a in row['arguments'] if a['rank'] or a.get('assumed_rank'))
        lines.append('| ['+cell(row['source'])+']('+target+') | '+ ' | '.join(cell(v) for v in
            (row['module'], row['procedure'], row['kind'], arrays))+' |')
    lines += ['', '## Audit-only syntax projections', '']
    lines += ['- `'+path+'`: '+', '.join(features) for path, features in value.get('syntax_projections', {}).items()] or ['None.']
    lines += ['', '## Inspection errors', '']
    lines += ['- `'+e['source']+'`: '+cell(e['reason']) for e in value['errors']] or ['None.']
    lines += ['', 'The JSON companion contains every inspected export, observed symbols and source hashes.', '']
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sources', nargs='+', type=Path)
    parser.add_argument('--abi-source', action='append', type=Path, default=[])
    parser.add_argument('--root', type=Path, default=Path.cwd())
    parser.add_argument('--manifest-batch', type=Path)
    parser.add_argument('--python-policy', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cache-dir', type=Path)
    parser.add_argument('--no-cache', action='store_true')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--progress', action='store_true', help='print each inspected source')
    parser.add_argument('--timing', action='store_true', help='print elapsed seconds and cache statistics')
    args = parser.parse_args()
    try:
        root = args.root.resolve()
        started = time.perf_counter()
        with generation_cache.GenerationCache(None if args.no_cache else args.cache_dir or root/'build/cabi-generator-cache', readonly=args.check) as cache:
            policies = discover.configured(root, args.manifest_batch, args.python_policy)
            value = report(args.sources, args.abi_source, root, policies, progress=args.progress)
            outputs = {args.output.resolve(): json.dumps(value, indent=2, sort_keys=True)+'\n',
                       args.output.with_suffix('.md').resolve(): markdown(value, root, args.output.resolve().parent)}
            if args.output.suffix.lower() != '.json' or len(outputs) != 2:
                raise ValueError('output must use a JSON (.json) suffix')
            protected = set(discover.files(args.sources)+discover.files(args.abi_source))
            protected.update(p.resolve() for p in (args.manifest_batch, args.python_policy) if p)
            if args.manifest_batch:
                protected.update((args.manifest_batch.parent/p).resolve() for p in json.loads(args.manifest_batch.read_text()))
            if args.python_policy:
                policy = json.loads(args.python_policy.read_text(encoding='utf-8'))
                protected.update((root/v['manifest']).resolve() for v in policy['groups'].values())
                protected.update((root/m).resolve() for v in policy.get('array_groups', {}).values()
                                 for m in v['manifests'])
            if outputs.keys() & protected or any(p.suffix.lower() in ('.f90', '.py', '.h') for p in outputs):
                raise ValueError('audit outputs must not overwrite source or policy inputs')
            if args.check:
                if any(not p.exists() or p.read_text(encoding='utf-8') != text for p, text in outputs.items()):
                    raise ValueError('missing or stale API coverage report')
            else:
                for path, text in outputs.items():
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(text, encoding='utf-8', newline='\n')
        print(json.dumps(value['counts'], sort_keys=True))
        if args.timing:
            print(f'Elapsed: {time.perf_counter()-started:.3f}s; cache: '+
                  ', '.join(f'{k}={v}' for k, v in cache.stats.items()))
        return 1 if value['incomplete'] else 0
    except (ValueError, OSError, generate.FortranSyntaxError) as error:
        print(f'cabi_generator audit: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
