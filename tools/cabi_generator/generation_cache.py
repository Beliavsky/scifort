# SPDX-License-Identifier: MIT
"""Optional, scoped generation caching; cache data never contains executable objects."""
from __future__ import annotations
from contextvars import ContextVar
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

import fparser
from fparser.common.readfortran import FortranFileReader
from fparser.common.readfortran import FortranStringReader
from fparser.two import Fortran2003 as F
from fparser.two.parser import ParserFactory
from fparser.two.utils import NoMatchError

_ACTIVE = ContextVar('cabi_generation_cache', default=None)
SCHEMA = 1


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'),
                                     ensure_ascii=True).encode('utf-8')).hexdigest()


def tool_fingerprint():
    folder = Path(__file__).resolve().parent
    files = [*folder.glob('*.py'), folder/'requirements.txt']
    return digest(dict(schema=SCHEMA, python=list(sys.version_info[:3]),
                       fparser=fparser.__version__,
                       tools={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}))


class GenerationCache:
    """Share current-run parses and optionally reuse content-addressed JSON results.

    A successful context commits pending cache entries atomically. Readonly
    contexts never create directories or files, including during --check.
    This is a local build cache, not a trust boundary; --no-cache rebuilds from source.
    """
    def __init__(self, directory=None, *, readonly=False, max_trees=16):
        if max_trees is not None and (type(max_trees) is not int or max_trees < 0):
            raise ValueError('max_trees must be a nonnegative integer or None')
        self.directory = Path(directory).resolve() if directory is not None else None
        self.readonly = readonly
        self.max_trees = max_trees
        self.fingerprint = tool_fingerprint()
        self.values, self.trees, self.pending = {}, {}, {}
        self.stats = dict(disk_hits=0, memory_hits=0, misses=0, parses=0)

    def remember_tree(self, key, tree):
        """Retain a bounded least-recently-used set; parser objects never reach disk."""
        if self.max_trees == 0:
            return
        self.trees.pop(key, None)
        self.trees[key] = tree
        if self.max_trees is not None:
            while len(self.trees) > self.max_trees:
                del self.trees[next(iter(self.trees))]

    def __enter__(self):
        self.token = _ACTIVE.set(self)
        return self

    def __exit__(self, kind, value, traceback):
        _ACTIVE.reset(self.token)
        if kind is None and not self.readonly and self.directory is not None:
            for key, result in self.pending.items():
                self._write(key, result)

    def _write(self, key, result):
        self.directory.mkdir(parents=True, exist_ok=True)
        record = dict(schema=SCHEMA, key=key, result=result, checksum=digest(result))
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='\n',
                    dir=self.directory, prefix=key+'.', suffix='.tmp', delete=False) as stream:
                temporary = Path(stream.name)
                json.dump(record, stream, sort_keys=True)
                stream.write('\n')
            os.replace(temporary, self.directory/(key+'.json'))
        finally:
            if temporary is not None and temporary.exists():
                temporary.unlink()

    def memo(self, namespace, inputs, compute):
        key = digest([self.fingerprint, namespace, inputs])
        if key in self.values:
            self.stats['memory_hits'] += 1
            return json.loads(self.values[key])
        if self.directory is not None:
            try:
                record = json.loads((self.directory/(key+'.json')).read_text(encoding='utf-8'))
                if (record.get('schema') == SCHEMA and record.get('key') == key
                        and record.get('checksum') == digest(record['result'])):
                    self.stats['disk_hits'] += 1
                    self.values[key] = json.dumps(record['result'])
                    return json.loads(self.values[key])
            except (OSError, ValueError, TypeError, KeyError, AttributeError, RecursionError):
                pass  # Missing, truncated or malformed cache data is a miss.
        self.stats['misses'] += 1
        result = compute()
        encoded = json.dumps(result)
        self.values[key] = encoded
        if not self.readonly:
            self.pending[key] = json.loads(encoded)
        return json.loads(encoded)


def memo(namespace, inputs, compute):
    cache = _ACTIVE.get()
    return compute() if cache is None else cache.memo(namespace, inputs, compute)


def logical_lines(text):
    """Use the pinned reader's raw iterator, before next() expands INCLUDE files."""
    reader = FortranStringReader(text, include_dirs=[])
    while True:
        try:
            yield reader._next(ignore_comments=True)
        except StopIteration:
            return


def cacheable_source(text):
    if any(line.lstrip().startswith('#') for line in text.splitlines()):
        return False
    if 'include' in text.lower():
        # Logical lines omit comments and distinguish a mentioned include from a statement.
        for item in logical_lines(text):
            line = getattr(item, 'line', '').strip()
            if line.lower().startswith('include'):
                try:
                    F.Include_Stmt(line)
                except NoMatchError:
                    continue
                return False
    return True


def note_parse():
    cache = _ACTIVE.get()
    if cache is not None:
        cache.stats['parses'] += 1


def parse_source(path, *, retain=True):
    """Keep fparser objects in memory only; preserve file-reader INCLUDE behavior."""
    path = Path(path).resolve()
    cache = _ACTIVE.get()
    text = path.read_text(encoding='utf-8') if cache is not None else None
    # Includes/preprocessing need separately tracked input files; do not cache them.
    eligible = text is not None and cacheable_source(text)
    key = (str(path), hashlib.sha256(text.encode()).hexdigest()) if eligible else None
    if key is not None and key in cache.trees:
        cache.stats['memory_hits'] += 1
        tree = cache.trees.pop(key)
        cache.trees[key] = tree
        return tree
    reader = FortranFileReader(str(path))
    note_parse()
    try:
        tree = ParserFactory().create(std='f2008')(reader)
    finally:
        reader.close_source()
    if key is not None and retain:
        cache.remember_tree(key, tree)
    return tree


def generated(config, root, compute):
    cache = _ACTIVE.get()
    if (cache is None or not isinstance(config, dict) or not isinstance(config.get('source'), str)
            or not isinstance(config.get('outputs'), dict)
            or not all(isinstance(v, str) for v in config['outputs'].values())):
        return compute()
    root = Path(root).resolve()
    text = (root/config['source']).read_text(encoding='utf-8')
    if not cacheable_source(text):
        return compute()
    inputs = dict(root=str(root), config=config, source_sha256=hashlib.sha256(text.encode()).hexdigest())
    if 'opaque_releases' in config:
        import opaque_releases
        inputs['opaque_releases']=opaque_releases.snapshots(config,root)
    encoded = cache.memo('generated-c', inputs,
                         lambda: {str(p): value for p, value in compute().items()})
    expected = {(root/p).resolve() for p in config['outputs'].values()}
    if (not isinstance(encoded, dict) or set(map(Path, encoded)) != expected
            or not all(isinstance(value, str) for value in encoded.values())):
        raise ValueError('invalid generated-artifact cache; rerun with --no-cache')
    return {Path(p): value for p, value in encoded.items()}


def generated_python(config_path, root, compute):
    cache = _ACTIVE.get()
    if cache is None:
        return compute()
    root, config_path = Path(root).resolve(), Path(config_path).resolve()
    policy = json.loads(config_path.read_text(encoding='utf-8'))
    try:
        manifests = {v['manifest'] for v in policy['groups'].values()}
        manifests.update(m for v in policy.get('array_groups', {}).values() for m in v['manifests'])
        inputs = {str(config_path): policy}
        for name in sorted(manifests):
            path = (root/name).resolve()
            manifest = json.loads(path.read_text(encoding='utf-8'))
            inputs[str(path)] = manifest
            source = (root/manifest['source']).resolve()
            text = source.read_text(encoding='utf-8')
            if not cacheable_source(text):
                return compute()
            inputs[str(source)] = hashlib.sha256(text.encode()).hexdigest()
            if 'opaque_releases' in manifest:
                import opaque_releases
                inputs.update(opaque_releases.snapshots(manifest,root))
    except (KeyError, TypeError, AttributeError):
        return compute()  # Preserve the generator's own schema diagnostics.
    encoded = cache.memo('generated-python', dict(root=str(root), inputs=inputs),
                         lambda: {str(p): value for p, value in compute().items()})
    if not isinstance(encoded, dict) or not encoded or not all(
            Path(p).is_absolute() and isinstance(value, str) for p, value in encoded.items()):
        raise ValueError('invalid Python-artifact cache; rerun with --no-cache')
    return {Path(p): value for p, value in encoded.items()}
