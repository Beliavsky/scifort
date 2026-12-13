# SPDX-License-Identifier: MIT
"""Reviewed integer encodings for fixed- and runtime-rank logical inputs."""
import generate


def prepare(entry,args,config):
    output=dict(declarations=[],initial=[],actuals={})
    if 'logical_array_inputs' not in entry:return output
    rules=entry['logical_array_inputs']
    if (not isinstance(rules,dict) or not rules
            or set(rules)-{a['name'] for a in args}
            or any(k in entry for k in ('argument_names','polymorphic_inputs'))):
        raise ValueError('logical_array_inputs requires known reviewed logical input arrays')
    for name,rule in rules.items():
        arg=next(a for a in args if a['name']==name)
        if (not isinstance(rule,dict) or set(rule)!={'false','true','allocation_status'}
                or any(type(v) is not int or not -2147483647<=v<=2147483647
                       for v in rule.values())
                or rule['false']==rule['true'] or rule['allocation_status']<=0):
            raise ValueError('logical array encodings need distinct C int values and positive allocation status')
        runtime=bool(arg.get('runtime_array'))
        if runtime:
            valid=(arg.get('assumed_rank') and arg['rank']==1 and arg['shape']=='..'
                and 'intent(in)' in arg['attributes']
                and not set(arg['attributes'])-{'intent(in)','optional','contiguous','target'})
        else:
            valid=(not arg.get('assumed_rank')
                and 1<=arg['rank']<=15
                and set(arg['attributes']) in ({'intent(in)'},{'intent(in)','optional'})
                and arg['shape'].replace(' ','')==','.join(':' for _ in range(arg['rank'])))
        if arg['type']!='logical' or not valid:
            raise ValueError('logical conversion requires reviewed default logical input arrays')
        local=generate.identifier('fb_logical_'+name)
        info=generate.identifier('fb_logical_allocation_'+name)
        output['declarations'] += ['        logical, allocatable'+(', target' if runtime else '')+' :: '+local+
            '('+','.join(':' for _ in range(arg['rank']))+')','        integer :: '+info]
        shape=','.join('size('+name+','+str(i)+')' for i in range(1,arg['rank']+1))
        initial=['        '+config['status_argument']+'='+str(config['invalid_status']),
            '        if (any('+name+'/='+str(rule['false'])+'.and.'+name+'/='+str(rule['true'])+')) return',
            '        '+config['status_argument']+'='+str(rule['allocation_status']),
            '        allocate('+local+'('+shape+'),stat='+info+')',
            '        if ('+info+'/=0) return',
            '        '+local+'=('+name+'=='+str(rule['true'])+')']
        if arg['optional']:
            initial=['        if (present('+name+')) then',*['    '+line for line in initial],'        end if']
        output['initial']+=initial
        output['actuals'][name]=local
        if runtime:
            arg['_native_logical_input']=True
        arg['type']='integer'
    return output
