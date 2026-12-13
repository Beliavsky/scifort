# SPDX-License-Identifier: MIT
"""Content-addressed Python array-group rendering for the canonical generator."""
import hashlib
import json
from pathlib import Path
import generation_cache
import opaque_releases


def _pack(value):
    if isinstance(value, dict):
        return ['dict', [[_pack(key), _pack(item)] for key, item in value.items()]]
    if isinstance(value, tuple):
        return ['tuple', [_pack(item) for item in value]]
    if isinstance(value, list):
        return ['list', [_pack(item) for item in value]]
    if value is None or type(value) in (str, int, float, bool):
        return ['value', value]
    raise ValueError('array-group cache metadata must contain ordinary data')


def _unpack(value):
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError('invalid array-group cache metadata')
    tag, data = value
    if tag == 'value' and (data is None or type(data) in (str, int, float, bool)):
        return data
    if tag in ('tuple', 'list') and isinstance(data, list):
        values = [_unpack(item) for item in data]
        return tuple(values) if tag == 'tuple' else values
    if tag == 'dict' and isinstance(data, list):
        result = {}
        for item in data:
            if not isinstance(item, list) or len(item) != 2:
                raise ValueError('invalid array-group cache mapping')
            key = _unpack(item[0])
            try:
                if key in result:
                    raise ValueError('duplicate array-group cache key')
                result[key] = _unpack(item[1])
            except TypeError:
                raise ValueError('invalid array-group cache key') from None
        return result
    raise ValueError('invalid array-group cache metadata tag')


def prepare(group, settings, scalar_names, root, compute):
    """Cache one group; native text and release declarations remain dependencies.

    Only the canonical Python generator opts in. General helper callers retain
    uncached formatter execution. The existing engine fingerprint covers the
    canonical formatter and every rendering/validation implementation.
    """
    root = Path(root).resolve()
    try:
        paths = settings['manifests']
        if not isinstance(paths, list) or not all(isinstance(p, str) for p in paths):
            return compute()
        inputs = dict(root=str(root), group=group, settings=settings,
                      scalar_names=sorted(scalar_names), manifests={})
        for name in paths:
            path = (root/name).resolve()
            manifest = json.loads(path.read_text(encoding='utf-8'))
            source = (root/manifest['source']).resolve()
            text = source.read_text(encoding='utf-8')
            if not generation_cache.cacheable_source(text):
                return compute()
            inputs['manifests'][str(path)] = dict(policy=manifest,
                source_sha256=hashlib.sha256(text.encode('utf-8')).hexdigest(),
                releases=opaque_releases.snapshots(manifest, root))
    except (KeyError, TypeError, AttributeError):
        return compute()  # Keep the ordinary renderer's schema diagnostics.

    def render():
        lines, groups, protected, metadata = compute()
        return dict(lines=lines, groups=[list(pair) for pair in groups],
                    protected=sorted(str(p) for p in protected),
                    metadata=_pack(metadata))

    record = generation_cache.memo('python-array-group', inputs, render)
    if (not isinstance(record, dict) or set(record) != {'lines', 'groups', 'protected', 'metadata'}
            or not isinstance(record['lines'], list)
            or not all(isinstance(line, str) for line in record['lines'])
            or record['groups'] != [[group, group.capitalize()]]
            or not isinstance(record['protected'], list)
            or not all(isinstance(p, str) and Path(p).is_absolute() for p in record['protected'])):
        raise ValueError('invalid Python array-group cache; rerun with --no-cache')
    metadata = _unpack(record['metadata'])
    if not isinstance(metadata, dict) or set(metadata) != {group}:
        raise ValueError('invalid Python array-group metadata; rerun with --no-cache')
    return record['lines'], [tuple(pair) for pair in record['groups']], {
        Path(p) for p in record['protected']}, metadata
