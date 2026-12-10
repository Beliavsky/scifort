#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Inventory SciFort's full native source tree against existing C reachability.

This consuming-project driver selects SciFort paths. The reusable parser/auditor
stays in tools/cabi_generator. Observed reachability is not a reviewed C/Python
contract, and unresolved types/generics/callbacks require further manual review.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

GENERATOR = Path(__file__).resolve().with_name('cabi_generator')
sys.path.insert(0, str(GENERATOR))
import audit
import discover
import generation_cache


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('docs/cabi_full_api_candidates.json'))
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--progress', action='store_true')
    parser.add_argument('--timing', action='store_true')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    destination = (root/args.output).resolve()
    if destination.suffix.lower() != '.json':
        parser.error('--output must name a JSON file')
    if not any(folder in destination.parents for folder in (root/'docs', root/'build')):
        parser.error('--output must be inside the project docs or build directory')
    native_root = root/'src'
    abi_root = native_root/'c_api'
    native = sorted(p for p in native_root.rglob('*.f90') if abi_root not in p.parents)
    started = time.perf_counter()
    with generation_cache.GenerationCache(root/'build/cabi-generator-cache', readonly=args.check) as cache:
        policies = discover.configured(root, root/'bindings/cabi_config/manifests.json',
                                       root/'bindings/cabi_config/python.json')
        result = audit.report(native, [abi_root], root, policies, progress=args.progress)
        result['scope'] = ('All module-level public exports inventoried from native src/**/*.f90, '
                           'excluding src/c_api; src/c_api supplies observed C entry points/call paths.')
        result['limitations'].extend([
            'Python availability is not inferred from C reachability; generated and ergonomic Python paths need separate verification.',
            'Type-bound methods, callbacks, external procedures and unresolved exports remain separate completion requirements.',
            'Configured and reachable counts do not prove full argument/option/overload coverage or numerical correctness.',
        ])
        markdown = audit.markdown(result, root, destination.parent)
        markdown = '\n'.join(line.rstrip() for line in markdown.splitlines())+'\n'
        payloads = {destination: json.dumps(result, indent=2, sort_keys=True)+'\n',
                    destination.with_suffix('.md'): markdown}
        if args.check:
            if any(not p.exists() or p.read_text(encoding='utf-8') != text for p, text in payloads.items()):
                print('Full-tree C ABI candidate report is missing or stale.', file=sys.stderr)
                return 1
        else:
            for path, text in payloads.items():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding='utf-8', newline='\n')
        print(json.dumps(result['counts'], sort_keys=True))
        if args.timing:
            print(f'Elapsed: {time.perf_counter()-started:.3f}s; cache: '+
                  ', '.join(f'{name}={value}' for name, value in cache.stats.items()))
        return 1 if result['incomplete'] else 0


if __name__ == '__main__':
    raise SystemExit(main())
