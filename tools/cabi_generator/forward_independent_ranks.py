# SPDX-License-Identifier: MIT
"""One independent array within reviewed rank dispatch, including optional inputs."""
import forward_dispatch


def prepare(policy,args):
    rules=policy.get('independent_arrays',{})
    factor=policy.get('factor_presence',False)
    if type(factor) is not bool:raise ValueError('factor_presence must be a boolean')
    if factor and ('independent_arrays' not in policy or
            any(n.startswith('fb_') for n in policy['arrays'].values())):
        raise ValueError('factored presence requires an independent array and nonreserved shape names')
    if 'independent_arrays' not in policy:
        if 'coupled_arrays' in policy:raise ValueError('coupled_arrays requires one independent anchor')
        return {}
    if (not isinstance(rules,dict) or len(rules)!=1
            or set(rules)-set(policy['arrays'])
            or next(iter(policy['arrays'])) in rules
            or set(rules)&(set(policy.get('rank_offsets',{}))|set(policy.get('fixed_ranks',{})))):
        raise ValueError('independent_arrays needs one nonleading array without fixed rank or offset')
    coupled=policy.get('coupled_arrays',{})
    if coupled and 'fb_group_rank' in policy['arrays'].values():
        raise ValueError('fb_group_rank is reserved for the coupled dispatch implementation')
    if ('coupled_arrays' in policy and (not isinstance(coupled,dict) or not 1<=len(coupled)<=3
            or set(coupled)-set(policy['arrays']) or set(coupled)&set(rules)
            or next(iter(policy['arrays'])) in coupled
            or set(coupled)&(set(policy.get('rank_offsets',{}))|set(policy.get('fixed_ranks',{})))
            or any(anchor!=next(iter(rules)) for anchor in coupled.values()))):
        raise ValueError('coupled_arrays must select nonleading members of the single independent rank group')
    rules=dict(rules,**{name:next(iter(rules.values())) for name in coupled})
    for name,rule in rules.items():
        arg=next(a for a in args if a['name']==name)
        if (not isinstance(rule,dict) or set(rule)!={'minimum_rank','maximum_rank'}
                or any(type(v) is not int for v in rule.values())
                or not 0<=rule['minimum_rank']<=rule['maximum_rank']<=15
                or arg['optional'] and 'intent(in)' not in arg['attributes']
                or set(arg['attributes'])-{'intent(in)','intent(out)','contiguous','target','optional'}
                or len(set(arg['attributes'])&{'intent(in)','intent(out)'})!=1
                or not arg['type'].startswith(('real','complex','integer','logical'))
                or arg['type']=='logical' and 'intent(in)' not in arg['attributes']):
            raise ValueError('independent ranks require numeric arrays or logical inputs; optional members must be inputs')
        if coupled and 'intent(in)' not in arg['attributes']:
            raise ValueError('coupled rank groups currently require read-only inputs')
    return rules


def variable(name):return 'fb_rank_'+name


def emit(policy,rules,base_rank,args,names,actuals,call):
    members=[n for n in policy['arrays'] if n not in rules]
    selected={n:'fb_'+n+'_'+str(forward_dispatch.rank(policy,n,base_rank)) for n in members}
    options=[a['name'] for a in args if a['name'] in members and a['optional']]
    return forward_dispatch.branches(options,members,selected,'call fb_independent(',indent='            ')


def helper(policy,rules,args,names,actuals,call,dtype,kind):
    if policy.get('factor_presence'):
        return factored_helper(policy,rules,args,names,actuals,call,dtype,kind)
    if policy.get('coupled_arrays'):
        return coupled_helper(policy,rules,args,names,actuals,call,dtype,kind)
    name,rule=next(iter(rules.items()))
    shape=policy['arrays'][name]
    members=[n for n in policy['arrays'] if n not in rules]
    native={a['name']:a for a in args}
    lines=['        recursive subroutine fb_independent('+','.join(members)+')']
    for n in members:
        lines+=['            !! r_'+n+'=rank('+n+')=size('+policy['arrays'][n]+'); extents use that validated shape vector.']
    for n in members:
        arg=native[n]
        lines+=['            '+dtype(arg,kind)+', contiguous, target, intent('+arg['intent']+')'+
                (', optional' if arg['optional'] else '')+' :: '+n+'(..) !! shape ('+
                policy['arrays'][n]+'(1),...,'+policy['arrays'][n]+'(r_'+n+')); native-rank view']
    lines+=['            select case ('+variable(name)+')']
    options=[a['name'] for a in args if a['name'] in names and a['optional'] and a['rank'] and a['name']!=name]
    if native[name]['optional']:
        selected=dict(actuals,**{n:n for n in members})
        lines+=['            case (-1)']
        lines+=forward_dispatch.branches(options,[n for n in names if n!=name],selected,call,indent='                ')
    for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
        lines+=['            case ('+str(rank)+')']
        if dtype(native[name],kind)=='logical':
            bounds=','.join('1:'+shape+'('+str(i+1)+')' for i in range(rank))
            storage=actuals.get(name,name)
            lines+=['                fb_'+name+'_'+str(rank)+('('+bounds+')' if rank else '')+
                    ' => '+storage+('' if rank else '(1)')]
        else:
            lines+=['                call c_f_pointer(fb_address_'+name+',fb_'+name+'_'+str(rank)+
                    (','+shape if rank else '')+')']
        selected=dict(actuals,**{n:n for n in members},**{name:'fb_'+name+'_'+str(rank)})
        lines+=forward_dispatch.branches(options,names,selected,call,indent='                ')
    return lines+['            end select','        end subroutine fb_independent']


def runtime_declarations(policy,members,native,dtype,kind):
    lines=[]
    for n in members:
        lines+=['            !! r_'+n+'=rank('+n+')=size('+policy['arrays'][n]+'); validated extents.']
        arg=native[n]
        lines+=['            '+dtype(arg,kind)+', contiguous, target, intent('+arg['intent']+')'+
            (', optional' if arg['optional'] else '')+' :: '+n+'(..) !! shape ('+
            policy['arrays'][n]+'(1),...,'+policy['arrays'][n]+'(r_'+n+')); native-rank view']
    return lines


def factored_helper(policy,rules,args,names,actuals,call,dtype,kind):
    """Separate rank reconstruction from the native call's presence branches."""
    native={a['name']:a for a in args}
    members=[n for n in policy['arrays'] if n not in rules]
    runtime=list(policy['arrays'])
    options=[n for n in runtime if native[n]['optional']]
    rank_variable='fb_group_rank' if policy.get('coupled_arrays') else variable(next(iter(rules)))
    rule=next(iter(rules.values()))
    lines=['        recursive subroutine fb_independent('+','.join(members)+')',
        *runtime_declarations(policy,members,native,dtype,kind),
        '            select case ('+rank_variable+')']
    selected={n:n for n in members}
    if all(native[n]['optional'] for n in rules):
        lines+=['            case (-1)']
        lines+=forward_dispatch.branches([n for n in options if n not in rules],members,selected,
            'call fb_invoke_native(',indent='                ')
    for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
        lines+=['            case ('+str(rank)+')']
        actual=dict(selected)
        for n in rules:
            shape=policy['arrays'][n];pointer='fb_'+n+'_'+str(rank)
            if dtype(native[n],kind)=='logical':
                bounds=','.join('1:'+shape+'('+str(i+1)+')' for i in range(rank))
                storage=actuals.get(n,n)
                code=pointer+('('+bounds+')' if rank else '')+' => '+storage+('' if rank else '(1)')
            else:code='call c_f_pointer(fb_address_'+n+','+pointer+(','+shape if rank else '')+')'
            lines+=['                '+('if (present('+n+')) ' if native[n]['optional'] else '')+code]
            actual[n]=pointer
        lines+=forward_dispatch.branches(options,runtime,actual,'call fb_invoke_native(',indent='                ')
    lines+=['            end select','        end subroutine fb_independent',
        '        recursive subroutine fb_invoke_native('+','.join(runtime)+')',
        *runtime_declarations(policy,runtime,native,dtype,kind)]
    selected=dict(actuals,**{n:n for n in runtime})
    options=[a['name'] for a in args if a['name'] in names and a['optional'] and a['rank']]
    lines+=forward_dispatch.branches(options,names,selected,call,indent='            ')
    return lines+['        end subroutine fb_invoke_native']


def group_checks(policy,rules,args):
    if not policy.get('coupled_arrays'):return []
    native={a['name']:a for a in args}
    lines=['        fb_group_rank=-1']
    for name in rules:
        block=['        if (fb_group_rank==-1) fb_group_rank='+variable(name),
               '        if (fb_group_rank/='+variable(name)+') return']
        if native[name]['optional']:
            block=['        if (present('+name+')) then',*['    '+s for s in block],'        end if']
        lines+=block
    return lines


def coupled_helper(policy,rules,args,names,actuals,call,dtype,kind):
    """Factor the image rank from a shared rank selected by any present member."""
    members=[n for n in policy['arrays'] if n not in rules]
    native={a['name']:a for a in args}
    lines=['        recursive subroutine fb_independent('+','.join(members)+')']
    for n in members:
        lines+=['            !! r_'+n+'=rank('+n+')=size('+policy['arrays'][n]+'); validated extents.']
        arg=native[n]
        lines+=['            '+dtype(arg,kind)+', contiguous, target, intent('+arg['intent']+')'+
            (', optional' if arg['optional'] else '')+' :: '+n+'(..) !! shape ('+
            policy['arrays'][n]+'(1),...,'+policy['arrays'][n]+'(r_'+n+')); native-rank view']
    selected=dict(actuals,**{n:n for n in members})
    options=[a['name'] for a in args if a['name'] in names and a['optional'] and a['rank']]
    lines+=['            select case (fb_group_rank)']
    if all(native[n]['optional'] for n in rules):
        lines+=['            case (-1)']
        lines+=forward_dispatch.branches([n for n in options if n not in rules],
            [n for n in names if n not in rules],selected,call,indent='                ')
    rule=next(iter(rules.values()))
    for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
        lines+=['            case ('+str(rank)+')']
        actual=dict(selected)
        for n in rules:
            shape=policy['arrays'][n];pointer='fb_'+n+'_'+str(rank)
            if dtype(native[n],kind)=='logical':
                bounds=','.join('1:'+shape+'('+str(i+1)+')' for i in range(rank))
                storage=actuals.get(n,n)
                line=pointer+('('+bounds+')' if rank else '')+' => '+storage+('' if rank else '(1)')
            else:line='call c_f_pointer(fb_address_'+n+','+pointer+(','+shape if rank else '')+')'
            lines+=['                '+('if (present('+n+')) ' if native[n]['optional'] else '')+line]
            actual[n]=pointer
        lines+=forward_dispatch.branches(options,names,actual,call,indent='                ')
    return lines+['            end select','        end subroutine fb_independent']
