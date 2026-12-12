# SPDX-License-Identifier: MIT
"""Review concrete numeric inputs passed to native unlimited polymorphic dummies."""
from __future__ import annotations


def prepare(entry, args, kind):
    """Copy declarations; native class descriptors stay inside compiled Fortran."""
    if 'polymorphic_inputs' not in entry:
        return args
    policy = entry['polymorphic_inputs']
    if (not isinstance(policy, dict) or not policy
            or set(policy) - {arg['name'] for arg in args}):
        raise ValueError('polymorphic_inputs requires known native numeric input names')
    result = []
    for arg in args:
        if arg['name'] not in policy:
            result.append(arg)
            continue
        category = policy[arg['name']]
        rank = arg.get('rank', 0)
        if (category not in ('real', 'complex', 'integer')
                or arg['type'].replace(' ', '').lower() != 'class(*)'
                or set(arg['attributes']) - {'intent(in)', 'optional', 'contiguous'}
                or 'intent(in)' not in arg['attributes']
                or (not rank and 'contiguous' in arg['attributes'])
                or arg.get('assumed_rank') or not 0 <= rank <= 15
                or (rank and arg['shape'].replace(' ', '') != ','.join(':' for _ in range(rank)))):
            raise ValueError('polymorphic_inputs requires scalar or assumed-shape class(*) intent(in)')
        concrete = category if category == 'integer' else category + '(' + kind + ')'
        result.append(dict(arg, type=concrete))
    return result
