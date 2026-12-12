# SPDX-License-Identifier: MIT
"""Reviewed, non-executing scalar precondition policies for native forwarding."""
import math


def constant(value,kind):
    if type(value) not in (int,float):raise ValueError('scalar limits must be finite numeric constants')
    try:number=float(value)
    except OverflowError:raise ValueError('scalar limits must be finite numeric constants') from None
    if not math.isfinite(number):raise ValueError('scalar limits must be finite numeric constants')
    text=format(number,'.17g')
    if '.' not in text and 'e' not in text:text+='.0'
    return text+'_'+kind


def prepare(policy,args,config):
    if not isinstance(policy,dict) or not policy:
        raise ValueError('scalar_limits requires reviewed scalar argument policies')
    native={a['name']:a for a in args}
    if set(policy)-set(native):raise ValueError('scalar_limits must select known native inputs')
    lines=['        '+config['status_argument']+'='+str(config['invalid_status'])]
    kind=config['kind_name']
    for name,rule in policy.items():
        info=native[name]
        if (info.get('rank') or info.get('assumed_rank') or info['optional']
                or set(info['attributes'])!={'intent(in)'}
                or info['type'].replace(' ','').replace('kind=','')!='real('+kind+')'):
            raise ValueError('scalar_limits requires required working-kind real scalar inputs')
        if (not isinstance(rule,dict) or rule.get('finite') is not True
                or set(rule)-{'finite','absolute','minimum_exclusive','maximum_exclusive','nonzero_sine'}
                or any(type(rule[k]) is not bool for k in ('absolute','nonzero_sine') if k in rule)):
            raise ValueError('scalar limits need finite=true and reviewed numeric bound/boolean rules')
        bounds={k:constant(rule[k],kind) for k in ('minimum_exclusive','maximum_exclusive') if k in rule}
        if len(bounds)==2 and float(rule['minimum_exclusive'])>=float(rule['maximum_exclusive']):
            raise ValueError('scalar exclusive minimum must be less than maximum')
        lines+=['        if (.not.ieee_is_finite('+name+')) return']
        expression='abs('+name+')' if rule.get('absolute') else name
        if 'minimum_exclusive' in bounds:
            lines+=['        if ('+expression+'<='+bounds['minimum_exclusive']+') return']
        if 'maximum_exclusive' in bounds:
            lines+=['        if ('+expression+'>='+bounds['maximum_exclusive']+') return']
        if rule.get('nonzero_sine'):
            lines+=['        if (sin('+name+')==0.0_'+kind+') return']
    return lines
