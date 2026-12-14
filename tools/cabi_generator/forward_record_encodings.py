# SPDX-License-Identifier: MIT
"""Reviewed integer transport for logical and fixed-text record fields."""
import forward_character


def integer_literal(value):
    return '(-2147483647-1)' if value == -(2**31) else str(value)


def prepare(rule, info):
    if info['rank'] or info['attributes']:
        raise ValueError('record field encodings require scalar value components')
    if info['type'] == 'logical':
        if (not isinstance(rule, dict) or set(rule) != {'false', 'true'}
                or any(type(v) is not int or not -(2**31) <= v < 2**31
                       for v in rule.values()) or rule['false'] == rule['true']):
            raise ValueError('logical record encoding needs distinct C integer false/true values')
        return dict(category='logical', **rule)
    if info['type'].startswith('character'):
        return dict(category='character', **forward_character.prepare(rule, info, allow_empty=True))
    raise ValueError('record field encodings require logical or fixed-length character fields')


def render(rule, member, output):
    if rule['category'] == 'logical':
        return [], ['        '+output+'=merge('+integer_literal(rule['true'])+','+
                    integer_literal(rule['false'])+','+member+')']
    choices = rule['choices']
    def literal(text):
        return "'"+text.replace("'", "''")+"'"
    check = ['        select case (trim('+member+'))',
             '        case ('+','.join(literal(key) for key in choices)+')',
             '        case default', '            return', '        end select']
    copies = ['        select case (trim('+member+'))']
    for key, code in choices.items():
        copies += ['        case ('+literal(key)+')',
                   '            '+output+'='+integer_literal(code)]
    return check, copies+['        end select']
