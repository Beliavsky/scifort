# SPDX-License-Identifier: MIT
"""Independently ranked optional inputs, without a required runtime-rank anchor."""
import generate
import forward_dispatch
import forward_flat_shapes


def prepare(entry,args,config):
    rules=entry.get('optional_rank_inputs',{})
    if 'optional_rank_inputs' not in entry:return {}
    native={a['name']:a for a in args if a.get('assumed_rank')}
    if (not isinstance(rules,dict) or not rules or len(rules)>6 or set(rules)!=set(native)
            or any(k in entry for k in ('rank_dispatch','ranks','copy_optional_arrays',
                                        'logical_array_inputs','argument_names'))):
        raise ValueError('optional_rank_inputs must review all assumed-rank inputs without another rank policy')
    if ('automatic_result' in entry or any(isinstance(entry.get(key),dict)
            and 'automatic_array' in entry[key] for key in ('result_record','output_record'))):
        raise ValueError('optional ranks with automatic array results require a native subroutine entry')
    reserved={a['name'] for a in args}|{config['status_argument']}
    shapes=set()
    for name,rule in rules.items():
        arg=native[name]
        if (not isinstance(rule,dict) or set(rule)-{'maximum_nonzero_product'}!={'shape','minimum_rank','maximum_rank'}
                or any(type(rule[k]) is not int for k in ('minimum_rank','maximum_rank'))
                or not 0<=rule['minimum_rank']<=rule['maximum_rank']<=15
                or not arg['optional'] or 'intent(in)' not in arg['attributes']
                or set(arg['attributes'])-{'intent(in)','optional','contiguous','target'}
                or not arg['type'].startswith(('real','complex','integer'))):
            raise ValueError('optional rank inputs require numeric optional intent(in) arrays and ranks in 0..15')
        forward_flat_shapes.validate_limit(rule)
        shape=generate.identifier(rule['shape'])
        if shape in reserved or shape in shapes or shape.startswith('fb_'):
            raise ValueError('optional rank shape arguments must have unique nonreserved names')
        shapes.add(shape)
    return rules


def shape_arguments(rules):
    return [dict(name=r['shape'],type='integer',rank=1,shape=':',intent='in',
                 optional=False,attributes=['intent(in)']) for r in rules.values()]


def declarations(rules,args,dtype,kind):
    native={a['name']:a for a in args}
    lines=[]
    for name,rule in rules.items():
        typ=dtype(native[name],kind)
        lines+=['        type(c_ptr) :: fb_optional_address_'+name,
                '        '+typ+', target :: fb_optional_dummy_'+name+'(1)']
        for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
            suffix='('+','.join(':' for _ in range(rank))+')' if rank else ''
            lines+=['        '+typ+', pointer'+(', contiguous' if rank else '')+
                    ' :: fb_optional_'+name+'_'+str(rank)+suffix]
    return lines


def checks(rules):
    lines=[]
    for name,rule in rules.items():
        shape=rule['shape']
        address='fb_optional_address_'+name
        dummy='fb_optional_dummy_'+name
        lines+=['        if (present('+name+')) then',
            '            if (size('+shape+')<'+str(rule['minimum_rank'])+
                '.or.size('+shape+')>'+str(rule['maximum_rank'])+') return',
            '            if (.not.fb_valid_shape('+shape+',size('+name+'),'+
            'storage_size('+dummy+')/8)) return',
            *forward_flat_shapes.limit_check(rule,shape,'            '),
            '            '+dummy+'=0',
            '            '+address+'=c_loc('+dummy+')',
            '            if (size('+name+')>0) '+address+'=c_loc('+name+')',
            '        end if']
    return lines


def helpers(rules,args,names,actuals,call,dtype,kind):
    """One helper per input factors rank selection without a Cartesian expansion."""
    native={a['name']:a for a in args}
    members=list(rules)
    lines=[]
    for index,name in enumerate(members):
        previous=members[:index]
        parameters=['fb_arg_'+n for n in previous]
        helper='fb_optional_rank_'+str(index)
        next_helper='fb_optional_rank_'+str(index+1)
        rule=rules[name];shape=rule['shape']
        lines+=['        recursive subroutine '+helper+'('+','.join(parameters)+')']
        for n in previous:
            lines+=['            !! Native rank and extents are preserved from '+rules[n]['shape']+'.',
                '            '+dtype(native[n],kind)+', optional, contiguous, intent(in) :: '+
                'fb_arg_'+n+'(..) !! shape given by '+rules[n]['shape']+' when present']
        carried=['fb_arg_'+n+'=fb_arg_'+n for n in previous]
        lines+=['            if (.not.present('+name+')) then',
                '                call '+next_helper+'('+','.join(carried)+')',
                '                return','            end if',
                '            select case (size('+shape+'))']
        for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
            pointer='fb_optional_'+name+'_'+str(rank)
            lines+=['            case ('+str(rank)+')',
                '                call c_f_pointer(fb_optional_address_'+name+','+pointer+
                    (','+shape if rank else '')+')',
                '                call '+next_helper+'('+','.join(carried+['fb_arg_'+name+'='+pointer])+')']
        lines+=['            end select','        end subroutine '+helper]
    helper='fb_optional_rank_'+str(len(members))
    lines+=['        recursive subroutine '+helper+'('+','.join('fb_arg_'+n for n in members)+')']
    for n in members:
        lines+=['            !! Native rank and extents are preserved from '+rules[n]['shape']+'.',
            '            '+dtype(native[n],kind)+', optional, contiguous, intent(in) :: '+
                'fb_arg_'+n+'(..) !! shape given by '+rules[n]['shape']+' when present']
    selected=dict(actuals,**{n:'fb_arg_'+n for n in members})
    options=[a['name'] for a in args if a['name'] in names and a['optional']
             and a['rank']]
    if len(options)>6:raise ValueError('optional rank forwarding permits at most six optional arrays')
    # Do not construct an absent assumed-rank actual at an automatic array-result
    # function call: GNU 16/17 can read that missing descriptor before entry.
    lines+=forward_dispatch.branches(options,names,selected,call,indent='            ')
    return lines+['        end subroutine '+helper]
