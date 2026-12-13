# SPDX-License-Identifier: MIT
"""Decode required ASCII byte buffers into ordinary native scalar strings."""
import generate
import text_inputs


def prepare(entry, args, config):
    result=dict(declarations=[], initial=[], actuals={})
    if 'text_inputs' not in entry:
        return result
    rules=entry['text_inputs']
    native={a['name']:a for a in args}
    if (not isinstance(rules,dict) or not rules or set(rules)-set(native)
            or any(k in entry for k in ('argument_names','rank_dispatch','character_array_inputs'))):
        raise ValueError('text_inputs requires reviewed fixed-rank native string arguments')
    for name,rule in rules.items():
        generate.identifier(name)
        text_inputs.bounds(rule, {'encoding','minimum_length','maximum_length','allocation_status'})
        if type(rule['allocation_status']) is not int or not 0<rule['allocation_status']<2**31:
            raise ValueError('text input allocation status must be a positive C integer')
        arg=native[name]
        if (arg['type'].replace(' ','') not in ('character(*)','character(len=*)')
                or arg['rank'] or arg.get('assumed_rank') or arg['optional']
                or set(arg['attributes'])!={'intent(in)'}):
            raise ValueError('text forwarding requires a required assumed-length scalar string input')
        local='fb_text_'+name
        index='fb_text_index_'+name
        code='fb_text_code_'+name
        allocation='fb_text_allocation_'+name
        result['declarations'] += ['        character(len=:), allocatable :: '+local,
                                  '        integer :: '+index+','+code+','+allocation]
        status=config['status_argument']
        result['initial'] += ['        '+status+'='+str(config['invalid_status']),
            '        if (size('+name+')<'+str(rule['minimum_length'])+'.or.size('+name+')>'+str(rule['maximum_length'])+') return',
            '        do '+index+'=1,size('+name+')',
            '            '+code+'=iachar('+name+'('+index+'))',
            '            if ('+code+'<32.or.'+code+'>126) return',
            '        end do',
            '        '+status+'='+str(rule['allocation_status']),
            '        allocate(character(len=size('+name+'))::'+local+',stat='+allocation+')',
            '        if ('+allocation+'/=0) return',
            '        do '+index+'=1,size('+name+')',
            '            '+local+'('+index+':'+index+')=achar(iachar('+name+'('+index+')))',
            '        end do']
        result['actuals'][name]=local
        arg.update(type='character(kind=fb_text_c_char)',rank=1,shape=':',_text_buffer=True)
    return result
