# SPDX-License-Identifier: MIT
"""Reviewed per-entry descriptions above manifest-wide argument defaults."""


def merged(config, policy):
    return dict(config['argument_docs'], **policy.get('argument_docs', {}))


def validate(config, policy, arguments, name):
    overrides = policy.get('argument_docs', {})
    if 'argument_docs' in policy:
        if not isinstance(overrides, dict) or not overrides or set(overrides)-set(arguments):
            raise ValueError(f'{name}: argument_docs overrides must name this entry arguments/dimensions')
        for arg, value in overrides.items():
            if (not isinstance(value, str) or not value.strip()
                    or any(ord(c)<32 or ord(c)>126 for c in value)):
                raise ValueError(f'{name}: argument_docs override needs one printable ASCII line for {arg}')
    docs = merged(config, policy)
    for arg in arguments:
        value = docs.get(arg)
        if not isinstance(value, str) or not value or not value.isascii() or '\n' in value:
            raise ValueError(f'{name}: argument_docs needs one ASCII line for {arg}')
