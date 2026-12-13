# SPDX-License-Identifier: MIT
"""Review a rank-one automatic result whose extent is size(required_vector)."""
import re


def prepare(rule,result,args,entry):
    if not isinstance(rule,dict) or set(rule)!={'argument'}:
        raise ValueError('automatic_result requires one reviewed extent argument')
    name=rule['argument']
    source=next((a for a in args if a['name']==name),None)
    if (source is None or source.get('rank')!=1 or source.get('assumed_rank')
            or source['optional'] or set(source['attributes'])!={'intent(in)'}
            or source.get('shape','').replace(' ','')!=':'
            or not re.match(r'^(real|complex|integer)(\(|$)',source.get('type') or '')):
        raise ValueError('automatic result extent needs a required numeric input vector')
    expected='size('+name+')'
    if (not result or result.get('rank')!=1 or result.get('attributes')
            or not re.match(r'^(real|complex|integer)(\(|$)',result.get('type') or '')
            or result.get('shape','').lower().replace(' ','')!=expected
            or 'result_capacity' in entry):
        raise ValueError('automatic result must be rank one with exact size(input) and no capacity policy')
    shapes=entry['shapes'];output=entry.get('result_argument','value')
    if (name not in shapes or output not in shapes or len(shapes[name])!=1
            or shapes[name]!=shapes[output]):
        raise ValueError('automatic result and input must share the reviewed extent dimension')
