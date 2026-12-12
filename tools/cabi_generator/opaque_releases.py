# SPDX-License-Identifier: MIT
"""Reviewed release signatures supplied by another manifest in the same library."""
import hashlib
import json


def manifests(config,root):
    if not isinstance(config,dict):raise ValueError('release configuration must be an object')
    if 'opaque_releases' not in config:return []
    refs=config['opaque_releases']
    if (root is None or not isinstance(refs,list) or not refs
            or any(not isinstance(p,str) or not p for p in refs)):
        raise ValueError('opaque_releases must name nonempty direct release manifests')
    paths=[(root/p).resolve() for p in refs]
    if len(paths)!=len(set(paths)):raise ValueError('opaque release manifests must be distinct')
    result=[]
    for path in paths:
        owner=json.loads(path.read_text(encoding='utf-8'))
        if not isinstance(owner,dict) or 'opaque_releases' in owner:
            raise ValueError('release manifests must own their release signatures directly')
        if not isinstance(owner.get('source'),str) or not owner['source']:
            raise ValueError('release manifest must name its native source')
        if (not isinstance(owner.get('outputs'),dict)
                or any(not isinstance(p,str) for p in owner['outputs'].values())):
            raise ValueError('release manifest must name its generated outputs')
        result.append((path,owner))
    return result


def protected_paths(config,root):
    paths=set()
    for path,owner in manifests(config,root):
        paths.update((path,(root/owner['source']).resolve()))
        paths.update((root/p).resolve() for p in owner['outputs'].values())
    return paths


def snapshots(config,root):
    """Include referenced policy and native declarations in cache dependency keys."""
    inputs={}
    for path,owner in manifests(config,root):
        source=owner.get('source')
        if not isinstance(source,str) or not source:
            raise ValueError('release manifest must name its native source')
        native=(root/source).resolve()
        inputs[str(path)]=owner
        inputs[str(native)]=hashlib.sha256(native.read_bytes()).hexdigest()
    return inputs


def entries(config,root):
    refs=manifests(config,root)
    if not refs:return {},{},set()
    import generate
    import explicit_arrays
    result={};owners={}
    for path,owner in refs:
        generate.generate(owner,root)
        source=(root/owner['source']).resolve()
        api=generate.public_api(source,owner['module'],specifics=owner.get('generic_specifics'),
                               omit_internal_implementations=owner.get('omit_internal_implementations'))
        rows=explicit_arrays.prepare(owner,api,generate.identifier,source.read_text(encoding='utf-8').splitlines())
        for row in rows:
            symbol=row['policy']['symbol']
            if symbol in result:raise ValueError('release manifests have ambiguous C symbols')
            result[symbol]=row;owners[symbol]=path
    return result,owners,{path for path,_ in refs}
