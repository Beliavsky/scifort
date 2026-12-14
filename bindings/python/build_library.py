#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Build the reviewed development shared library, without FPM or parser dependencies."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
PLAN_PATH = Path(__file__).with_name('build_sources.json')
try:
    PLAN = json.loads(PLAN_PATH.read_text(encoding='utf-8'))
except (OSError, ValueError) as error:
    raise RuntimeError('Missing/invalid generated build plan; regenerate the reviewed interface pipeline') from error
if (not isinstance(PLAN, dict) or PLAN.get('schema_version') != 1 or not isinstance(PLAN.get('sources'), list)
        or not isinstance(PLAN.get('families'), list)
        or set(PLAN.get('source_sha256', {})) != set(PLAN['sources'])):
    raise RuntimeError('Invalid generated build plan; regenerate the reviewed interface pipeline')
FAMILIES = tuple(PLAN['families'])
SOURCES = tuple(PLAN['sources'])


def run_compiler(compiler, arguments, *, cwd, staging):
    """Use a GCC response file so large source closures fit Windows limits."""
    response = Path(staging) / 'compiler.rsp'
    # GCC response files treat both backslashes and quotes as escapes.
    quoted = ['"' + str(arg).replace('\\', '\\\\').replace('"', '\\"') + '"'
              for arg in arguments]
    response.write_text('\n'.join(quoted) + '\n', encoding='utf-8')
    subprocess.run([compiler, '@' + str(response)], cwd=cwd, check=True)


def build(compiler='gfortran', checked=False, directory=None):
    compiler = shutil.which(compiler)
    if not compiler:
        raise RuntimeError('Fortran compiler not found')
    version = subprocess.check_output([compiler, '--version'], text=True).strip()
    flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
    # Independent foreign calls require recursive storage, including elemental helpers.
    flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
              '-frecursive', '-shared', '-fPIC']
    digest = hashlib.sha256((compiler + version + repr(flags)).encode())
    digest.update(b'link-with-final-library-basename-v2')
    digest.update(PLAN_PATH.read_bytes())
    for source in SOURCES:
        path = ROOT / source
        if not path.is_file():
            raise RuntimeError(f'{source} missing; run build_library.py --prepare-dependencies before building')
        normalized = path.read_text(encoding='utf-8').encode('utf-8')
        if hashlib.sha256(normalized).hexdigest() != PLAN['source_sha256'][source]:
            raise RuntimeError(f'{source} changed; regenerate the reviewed interface pipeline before building')
        digest.update(path.read_bytes())
    for name, expected in PLAN.get('extra_input_sha256', {}).items():
        path=ROOT/name
        if not path.is_file():
            raise RuntimeError(f'{name} missing; prepare declared external dependencies first')
        normalized=path.read_text(encoding='utf-8').encode('utf-8')
        if hashlib.sha256(normalized).hexdigest()!=expected:
            raise RuntimeError(f'{name} changed; external dependency input hash mismatch')
        digest.update(normalized)
    directory = Path(directory) if directory else ROOT / 'build/python-bindings' / digest.hexdigest()[:16]
    directory = directory.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    suffix = '.dll' if os.name == 'nt' else ('.dylib' if sys.platform == 'darwin' else '.so')
    library = directory / ('scifort' + suffix)
    metadata = dict(compiler=version, compiler_path=compiler, flags=flags,
                    source_sha256=digest.hexdigest(), library=str(library),
                    dll_directories=[str(Path(compiler).parent)] if os.name == 'nt' else [])
    cache = directory / 'build.json'
    if not library.exists() or not cache.exists() or json.loads(cache.read_text()) != metadata:
        # Keep the final basename in the DLL import table while publishing atomically.
        with tempfile.TemporaryDirectory(prefix='link-', dir=directory) as staging:
            temporary = Path(staging) / library.name
            prebuilt=set()
            def visit(source):
                if source in prebuilt:return
                prebuilt.add(source)
                for dependency in PLAN['dependencies'][source]:visit(dependency)
            for source in PLAN.get('source_flags',{}):visit(source)
            objects=[]
            compile_flags=[f for f in flags if f!='-shared']
            for source in SOURCES:
                if source not in prebuilt:continue
                obj=Path(staging)/(hashlib.sha256(source.encode()).hexdigest()[:16]+'.o')
                run_compiler(compiler,[*compile_flags,*PLAN.get('source_flags',{}).get(source,[]),
                    '-J',str(directory),'-I',str(directory),'-c',str(ROOT/source),'-o',str(obj)],
                    cwd=directory,staging=staging)
                objects.append(str(obj))
            run_compiler(compiler, [*flags, '-J', str(directory), '-I', str(directory),
                                   *objects,*[str(ROOT / p) for p in SOURCES if p not in prebuilt],
                                   '-o', str(temporary)], cwd=directory, staging=staging)
            temporary.replace(library)
            cache.write_text(json.dumps(metadata, indent=2)+'\n', encoding='utf-8')
    return library, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compiler', default=os.environ.get('FC', 'gfortran'))
    parser.add_argument('--checked', action='store_true')
    parser.add_argument('--prepare-dependencies', action='store_true')
    parser.add_argument('--directory', type=Path)
    args = parser.parse_args()
    if args.prepare_dependencies:
        import importlib.util
        spec=importlib.util.spec_from_file_location('cabi_external_sources',
            ROOT/'tools/cabi_generator/external_sources.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        module.prepare(ROOT/'bindings/cabi_config/external_sources.json',ROOT)
    library, _ = build(args.compiler, args.checked, args.directory)
    print(library)


if __name__ == '__main__':
    main()
