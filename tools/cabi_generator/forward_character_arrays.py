# SPDX-License-Identifier: MIT
"""Decode reviewed integer enums into invocation-local native string vectors."""
import re
import generate


def prepare(entry,args,config):
    output=dict(declarations=[],initial=[],actuals={})
    if 'character_array_inputs' not in entry:return output
    rules=entry['character_array_inputs']
    if (not isinstance(rules,dict) or not rules or set(rules)-{a['name'] for a in args}
            or any(k in entry for k in ('argument_names','polymorphic_inputs','copy_optional_arrays'))):
        raise ValueError('character_array_inputs needs known reviewed string vectors without copy/alias policies')
    for name,rule in rules.items():
        arg=next(a for a in args if a['name']==name)
        if (not isinstance(rule,dict) or set(rule)!={'choices','allocation_status'}
                or type(rule['allocation_status']) is not int or not 0<rule['allocation_status']<2**31):
            raise ValueError('character vectors require choices and positive C allocation_status')
        choices=rule['choices']
        if (not isinstance(choices,dict) or not choices
                or any(not isinstance(s,str) or not s or s!=s.rstrip()
                       or any(not 32<=ord(c)<=126 for c in s)
                       or type(code) is not int or not -2**31<=code<2**31 for s,code in choices.items())
                or len(set(choices.values()))!=len(choices)):
            raise ValueError('character vector choices need printable nonempty strings and distinct C integer codes')
        native=arg['type'].replace(' ','')
        match=re.fullmatch(r'character\((?:len=)?(\*|\d+)\)',native)
        width=max(map(len,choices))
        if (not match or match[1]!='*' and int(match[1])<width
                or arg.get('assumed_rank') or arg['rank']!=1 or arg['shape'].strip()!=':'
                or 'intent(in)' not in arg['attributes']
                or set(arg['attributes'])-{'intent(in)','optional'}):
            raise ValueError('character conversion requires a default-bound read-only string vector without truncation')
        if match[1]!='*':width=int(match[1])
        local=generate.identifier('fb_character_'+name)
        info=generate.identifier('fb_character_allocation_'+name)
        index=generate.identifier('fb_character_index_'+name)
        output['declarations'] += ['        character(len='+str(width)+'), allocatable :: '+local+'(:)',
            '        integer :: '+info+', '+index]
        initial=['        '+config['status_argument']+'='+str(rule['allocation_status']),
            '        allocate('+local+'(size('+name+')),stat='+info+')',
            '        if ('+info+'/=0) return',
            '        '+config['status_argument']+'='+str(config['invalid_status']),
            '        do '+index+'=1,size('+name+')',
            '            select case ('+name+'('+index+'))']
        for text,code in choices.items():
            literal='(-2147483647-1)' if code==-2**31 else str(code)
            initial+=['            case ('+literal+')',
                "                "+local+'('+index+")='"+text.replace("'","''")+"'"]
        initial+=['            case default','                return','            end select','        end do']
        if arg['optional']:
            initial=['        if (present('+name+')) then',*['    '+line for line in initial],'        end if']
        output['initial']+=initial
        output['actuals'][name]=local
        arg['type']='integer'
    return output
