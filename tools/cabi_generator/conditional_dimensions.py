# SPDX-License-Identifier: MIT
"""Reviewed conditional extent ceilings selected by scalar C integer inputs."""


def prepare(policy,metadata,dimensions):
    rules=policy.get('conditional_dimension_maxima',[])
    if (not isinstance(rules,list) or 'conditional_dimension_maxima' in policy and not rules):
        raise ValueError('conditional_dimension_maxima requires a nonempty rule list')
    flags=set(policy.get('optional_scalars',{}).values())|set(policy.get('optional_arrays',{}).values())
    for rule in rules:
        if (not isinstance(rule,dict) or set(rule)!={'when','maxima'}
                or not isinstance(rule['when'],dict) or not rule['when']
                or not isinstance(rule['maxima'],dict) or not rule['maxima']):
            raise ValueError('conditional maxima need nonempty when and maxima objects')
        for selector,values in rule['when'].items():
            info=metadata.get(selector,{})
            if (info.get('category')!='integer' or info.get('rank')!=0 or info.get('intent')!='in'
                    or info.get('integer_bits',32)!=32):
                raise ValueError('conditional selectors require scalar C int inputs or presence flags')
            if (not isinstance(values,list) or not values or any(type(v) is not int or
                    not -2**31<=v<2**31 for v in values) or len(set(values))!=len(values)):
                raise ValueError('conditional selectors need distinct C int values')
            if selector in flags and not set(values)<={0,1}:
                raise ValueError('conditional presence selectors require zero/one values')
            choices=policy.get('character_inputs',{}).get(selector)
            if choices is not None and not set(values)<=set(choices.values()):
                raise ValueError('conditional enum selector needs reviewed enum codes')
            flag=policy.get('optional_scalars',{}).get(selector)
            if flag is not None and rule['when'].get(flag)!=[1]:
                raise ValueError('conditional optional selectors require an explicit present flag')
        for dimension,maximum in rule['maxima'].items():
            if (dimension not in dimensions or type(maximum) is not int
                    or not dimensions[dimension]<=maximum<2**31):
                raise ValueError('conditional maxima require declared extents and ordered C int bounds')
    return rules


def literal(value):
    return '(-2147483647_c_int-1_c_int)' if value==-2**31 else str(value)+'_c_int'


def emit(rules,status,invalid_status):
    lines=[]
    for rule in rules:
        terms=['('+'.or.'.join(selector+'=='+literal(value) for value in values)+')'
               for selector,values in rule['when'].items()]
        bounds='('+'.or.'.join(dimension+'>'+literal(maximum)
                               for dimension,maximum in rule['maxima'].items())+')'
        lines+=['        if ('+'.and.'.join([*terms,bounds])+') then',
                '            '+status+'='+literal(invalid_status),
                '            return','        end if']
    return lines


def header(rules):
    return [' * When '+', '.join(selector+' in {'+','.join(map(str,values))+'}'
            for selector,values in rule['when'].items())+': '+
            ', '.join(dimension+' <= '+str(maximum) for dimension,maximum in rule['maxima'].items())+
            '; invalid status preserves outputs.' for rule in rules]
