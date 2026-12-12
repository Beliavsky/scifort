# SPDX-License-Identifier: MIT
"""One independent required numeric array within reviewed rank dispatch."""
import forward_dispatch


def prepare(policy,args):
    rules=policy.get('independent_arrays',{})
    if 'independent_arrays' not in policy:return {}
    if (not isinstance(rules,dict) or len(rules)!=1
            or set(rules)-set(policy['arrays'])
            or next(iter(policy['arrays'])) in rules
            or set(rules)&(set(policy.get('rank_offsets',{}))|set(policy.get('fixed_ranks',{})))):
        raise ValueError('independent_arrays needs one nonleading array without fixed rank or offset')
    for name,rule in rules.items():
        arg=next(a for a in args if a['name']==name)
        if (not isinstance(rule,dict) or set(rule)!={'minimum_rank','maximum_rank'}
                or any(type(v) is not int for v in rule.values())
                or not 0<=rule['minimum_rank']<=rule['maximum_rank']<=15
                or arg['optional']
                or set(arg['attributes'])-{'intent(in)','intent(out)','contiguous','target'}
                or len(set(arg['attributes'])&{'intent(in)','intent(out)'})!=1
                or not arg['type'].startswith(('real','complex','integer'))):
            raise ValueError('independent ranks require a required numeric array and interval in 0..15')
    return rules


def variable(name):return 'fb_rank_'+name


def emit(policy,rules,base_rank,args,names,actuals,call):
    members=[n for n in policy['arrays'] if n not in rules]
    selected={n:'fb_'+n+'_'+str(forward_dispatch.rank(policy,n,base_rank)) for n in members}
    options=[a['name'] for a in args if a['name'] in members and a['optional']]
    return forward_dispatch.branches(options,members,selected,'call fb_independent(',indent='            ')


def helper(policy,rules,args,names,actuals,call,dtype,kind):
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
    options=[a['name'] for a in args if a['name'] in names and a['optional'] and a['rank']]
    for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
        lines+=['            case ('+str(rank)+')',
                '                call c_f_pointer(fb_address_'+name+',fb_'+name+'_'+str(rank)+
                (','+shape if rank else '')+')']
        selected=dict(actuals,**{n:n for n in members},**{name:'fb_'+name+'_'+str(rank)})
        lines+=forward_dispatch.branches(options,names,selected,call,indent='                ')
    return lines+['            end select','        end subroutine fb_independent']
