# SPDX-License-Identifier: MIT
"""Reviewed integer encodings for required fixed-rank native logical arrays."""
import generate


def prepare(entry,args,config):
    output=dict(declarations=[],initial=[],actuals={})
    if 'logical_array_inputs' not in entry:return output
    rules=entry['logical_array_inputs']
    if (not isinstance(rules,dict) or not rules
            or set(rules)-{a['name'] for a in args}
            or any(k in entry for k in ('rank_dispatch','argument_names','polymorphic_inputs'))):
        raise ValueError('logical_array_inputs requires known fixed-rank logical input arrays')
    for name,rule in rules.items():
        arg=next(a for a in args if a['name']==name)
        if (not isinstance(rule,dict) or set(rule)!={'false','true','allocation_status'}
                or any(type(v) is not int or not -2147483647<=v<=2147483647
                       for v in rule.values())
                or rule['false']==rule['true'] or rule['allocation_status']<=0):
            raise ValueError('logical array encodings need distinct C int values and positive allocation status')
        if (arg['type']!='logical' or arg['optional'] or arg.get('assumed_rank')
                or not 1<=arg['rank']<=15 or set(arg['attributes'])!={'intent(in)'}
                or arg['shape'].replace(' ','')!=','.join(':' for _ in range(arg['rank']))):
            raise ValueError('logical array conversion requires required default logical assumed-shape inputs')
        local=generate.identifier('fb_logical_'+name)
        info=generate.identifier('fb_logical_allocation_'+name)
        output['declarations'] += ['        logical, allocatable :: '+local+
            '('+','.join(':' for _ in range(arg['rank']))+')','        integer :: '+info]
        shape=','.join('size('+name+','+str(i)+')' for i in range(1,arg['rank']+1))
        output['initial'] += ['        '+config['status_argument']+'='+str(config['invalid_status']),
            '        if (any('+name+'/='+str(rule['false'])+'.and.'+name+'/='+str(rule['true'])+')) return',
            '        '+config['status_argument']+'='+str(rule['allocation_status']),
            '        allocate('+local+'('+shape+'),stat='+info+')',
            '        if ('+info+'/=0) return',
            '        '+local+'=('+name+'=='+str(rule['true'])+')']
        output['actuals'][name]=local
        arg['type']='integer'
    return output
