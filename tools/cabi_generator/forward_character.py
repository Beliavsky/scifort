# SPDX-License-Identifier: MIT
"""Transport a reviewed fixed-length native character result as an integer enum."""
import re


def prepare(policy, result, *, allow_empty=False):
    if not isinstance(policy, dict) or set(policy) != {'choices'}:
        raise ValueError('character_result requires exactly choices')
    native_type = result['type'].replace(' ', '')
    match = re.fullmatch(r'character\((?:len=)?(\d+)\)', native_type)
    choices = policy['choices']
    if (not match or result['rank'] or result['attributes']
            or not isinstance(choices, dict) or not choices
            or any(not isinstance(key, str) or (not key and not allow_empty) or key != key.rstrip()
                   or len(key) > int(match[1])
                   or any(ord(c) < 32 or ord(c) > 126 for c in key)
                   or type(code) is not int or not -(2**31) <= code < 2**31
                   for key, code in choices.items())
            or len(set(choices.values())) != len(choices)):
        raise ValueError('character_result needs fixed-length scalar enum choices')
    return dict(native_type=native_type, choices=choices)


def finish(policy, temporary, output, status, invalid_status):
    lines = ['        if ('+status+'/=0) return',
             '        '+status+'='+str(invalid_status),
             '        select case (trim('+temporary+'))']
    for key, code in policy['choices'].items():
        literal = '(-2147483647-1)' if code == -(2**31) else str(code)
        lines += ["        case ('"+key.replace("'", "''")+"')",
                  '            '+output+'='+literal]
    return lines+['        case default', '            return',
                  '        end select', '        '+status+'=0']
