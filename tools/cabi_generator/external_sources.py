#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Explicit, hash-checked external module inputs; no implicit downloads or CPP inference."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile


def digest(path):
    return hashlib.sha256(path.read_text(encoding='utf-8').encode('utf-8')).hexdigest()


def within(base, name):
    if not isinstance(name,str) or not name or Path(name).is_absolute():
        raise ValueError('external input paths must be relative')
    path=(base/name).resolve()
    if not path.is_relative_to(base.resolve()) or path==base.resolve():
        raise ValueError('external input path escapes its directory')
    return path


def configuration(path, root):
    data=json.loads(Path(path).read_text(encoding='utf-8'))
    if not isinstance(data,dict) or set(data)!={'schema_version','dependencies'} or type(data['schema_version']) is not int or data['schema_version']!=1:
        raise ValueError('external sources require schema_version=1 and dependencies')
    if not isinstance(data['dependencies'],list) or not data['dependencies']:
        raise ValueError('external dependencies must be a nonempty list')
    names=set();directories=set()
    for dep in data['dependencies']:
        fields={'name','url','revision','directory','license_file','license_sha256','files'}
        if not isinstance(dep,dict) or set(dep)!=fields:
            raise ValueError('external dependency needs explicit origin, revision, license and files')
        if not isinstance(dep['name'],str) or not re.fullmatch(r'[a-z][a-z0-9_]*',dep['name']):
            raise ValueError('invalid external dependency name')
        directory=within(root,dep['directory'])
        if dep['name'] in names or directory in directories:
            raise ValueError('duplicate external dependency name or directory')
        names.add(dep['name']);directories.add(directory)
        if not isinstance(dep['url'],str) or not dep['url'] or dep['url'].startswith('-'):
            raise ValueError('external dependency URL must be explicit')
        if not isinstance(dep['revision'],str) or not re.fullmatch('[0-9a-f]{40}',dep['revision']):
            raise ValueError('external dependency revision must be a full commit hash')
        within(directory,dep['license_file'])
        if not isinstance(dep['files'],dict) or not dep['files']:
            raise ValueError('external dependency files must be explicit')
        if dep['license_file'] in dep['files']:
            raise ValueError('license must be tracked separately from build inputs')
        for name,record in dep['files'].items():
            within(directory,name)
            if not isinstance(record,dict) or set(record)!={'sha256','modules','uses','includes','flags'}:
                raise ValueError('external files need hash, reviewed modules/uses and includes')
            for key in ('modules','uses','includes','flags'):
                if (not isinstance(record[key],list) or not all(isinstance(v,str) for v in record[key])
                        or len(record[key])!=len(set(record[key]))):
                    raise ValueError('external module/input lists must be distinct lists')
            if any(not f or any(c in f for c in ('\n','\r','\x00')) for f in record['flags']):
                raise ValueError('external flags must be nonempty single compiler arguments')
            for module in record['modules']+record['uses']:
                if not isinstance(module,str) or not re.fullmatch('[a-z][a-z0-9_]*',module):
                    raise ValueError('external module names must be lowercase identifiers')
            for include in record['includes']:
                within(directory,include)
                if include not in dep['files'] or dep['files'][include]['modules']:
                    raise ValueError('included inputs must be declared non-module files')
        hashes=[dep['license_sha256'],*(r['sha256'] for r in dep['files'].values())]
        if any(not isinstance(h,str) or not re.fullmatch('[0-9a-f]{64}',h) for h in hashes):
            raise ValueError('external file hashes must be SHA-256')
    return data


def load(path, root):
    """Verify all explicit inputs; return reviewed source dependencies and extra hashes."""
    data=configuration(path,root);sources={};inputs={}
    for dep in data['dependencies']:
        directory=within(root,dep['directory'])
        for name,sha in [(dep['license_file'],dep['license_sha256']),
                         *((n,r['sha256']) for n,r in dep['files'].items())]:
            target=within(directory,name)
            if not target.is_file():
                raise ValueError(f'missing external input {target}; prepare declared dependencies first')
            if digest(target)!=sha:
                raise ValueError(f'external input hash mismatch: {target}')
            inputs[target]=sha
        for name,record in dep['files'].items():
            if record['modules']:
                source=within(directory,name)
                if source in sources:raise ValueError('duplicate external source')
                sources[source]=record
    return sources,inputs,data['dependencies']


def prepare(path, root):
    """Explicitly clone missing checkouts; never reset or replace an existing checkout."""
    data=configuration(path,root)
    for dep in data['dependencies']:
        directory=within(root,dep['directory'])
        if not directory.exists():
            directory.parent.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(prefix='dependency-',dir=directory.parent) as temporary:
                staged=Path(temporary)/'checkout'
                subprocess.run(['git','clone','--no-checkout','--',dep['url'],str(staged)],check=True)
                subprocess.run(['git','-C',str(staged),'checkout','--detach',dep['revision']],check=True)
                directory_before=dep['directory'];dep['directory']=str(staged.relative_to(root))
                try:
                    # Validate downloaded content and license before publishing the checkout.
                    candidate=Path(temporary)/'verify.json'
                    candidate.write_text(json.dumps(dict(schema_version=1,dependencies=[dep])))
                    load(candidate,root)
                finally:dep['directory']=directory_before
                staged.rename(directory)
        revision=subprocess.check_output(['git','-C',str(directory),'rev-parse','HEAD'],text=True).strip()
        if revision!=dep['revision']:
            raise ValueError(f'external checkout revision mismatch: {directory}; existing checkout left intact')
    load(path,root)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path)
    parser.add_argument('--root',type=Path,default=Path.cwd())
    parser.add_argument('--prepare',action='store_true',help='clone declared dependencies if missing')
    args=parser.parse_args();root=args.root.resolve()
    try:
        if args.prepare:prepare(args.config.resolve(),root)
        else:load(args.config.resolve(),root)
        print('External dependency inputs verified')
    except (ValueError,OSError,subprocess.CalledProcessError) as error:
        parser.exit(1,str(error)+'\n')


if __name__=='__main__':main()
