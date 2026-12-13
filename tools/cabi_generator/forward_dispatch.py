# SPDX-License-Identifier: MIT
"""Reviewed optional and fixed-rank members of a flat-buffer rank dispatch."""


def prepare(policy,args):
    native={a['name']:a for a in args if a.get('assumed_rank')}
    optional=policy.get('optional_arrays',[])
    fixed=policy.get('fixed_ranks',{})
    if (not isinstance(optional,list) or 'optional_arrays' in policy and not optional
            or any(not isinstance(n,str) for n in optional)
            or len(optional)!=len(set(optional))
            or set(optional)!={n for n,a in native.items() if a['optional']}):
        raise ValueError('dispatch optional_arrays must review every optional assumed-rank array')
    if (not isinstance(fixed,dict) or 'fixed_ranks' in policy and not fixed
            or set(fixed)-set(native)
            or any(type(rank) is not int or not 0<=rank<=15 for rank in fixed.values())
            or set(fixed)&set(policy.get('rank_offsets',{}))):
        raise ValueError('dispatch fixed_ranks requires known arrays with ranks in 0..15 and no offsets')
    first=next(iter(policy['arrays']))
    if first in fixed or native[first]['optional']:
        raise ValueError('dispatch first array must have a required, varying rank')
    options=[a['name'] for a in args if a['optional'] and (a.get('rank') or a.get('assumed_rank'))]
    limit=policy.get('optional_array_limit',6 if policy.get('coupled_arrays') else 4)
    if type(limit) is not int or not 1<=limit<=6:
        raise ValueError('optional_array_limit must be a reviewed integer in 1..6')
    if len(options)>limit:
        raise ValueError('optional rank dispatch exceeds its reviewed optional-array limit')
    return set(optional),fixed


def rank(policy,name,base):
    return policy.get('fixed_ranks',{}).get(name,base+policy.get('rank_offsets',{}).get(name,0))


def branches(options,names,actuals,call,indent='            '):
    if not options:
        if not names:return [indent+call+')']
        return [indent+call+' &',*[indent+'    '+n+'='+actuals.get(n,n)+
            (', &' if i<len(names)-1 else ')') for i,n in enumerate(names)]]
    first,*rest=options
    return [indent+'if (present('+first+')) then',
        *branches(rest,names,actuals,call,indent+'    '),indent+'else',
        *branches(rest,[n for n in names if n!=first],actuals,call,indent+'    '),indent+'end if']
