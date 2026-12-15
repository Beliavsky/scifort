# SPDX-License-Identifier: MIT
"""Linear-size forwarding of many independent optional numeric input arrays."""
import generate


def prepare(entry, args, config, dtype):
    output=dict(declarations=[],initial=[],actuals={})
    if 'copy_optional_arrays' not in entry:
        return output
    rule=entry['copy_optional_arrays']
    if (not isinstance(rule,dict) or set(rule)!={'allocation_status'}
            or type(rule['allocation_status']) is not int
            or not 0<rule['allocation_status']<2**31):
        raise ValueError('copy_optional_arrays requires a positive allocation_status')
    if any(k in entry for k in ('rank_dispatch','polymorphic_inputs')):
        raise ValueError('optional array copies cannot combine dispatch or polymorphic inputs')
    callbacks=entry.get('callback_adapters',{})
    if any(rule.get('capture_status') is not True for rule in callbacks.values()):
        raise ValueError('optional array copies require captured callback failures')
    # Reviewed logical inputs have their own integer decoder and local snapshot.
    # Leave them to that decoder, which also validates the native declaration.
    logical=entry.get('logical_array_inputs',{})
    arrays=[a for a in args if a['optional'] and a['rank'] and a['name'] not in logical]
    if not arrays:
        raise ValueError('copy_optional_arrays requires optional native numeric input arrays')
    for arg in arrays:
        if (set(arg['attributes'])!={'intent(in)','optional'}
                or arg['type'].replace(' ','').startswith(('type(','class(','logical','character'))
                or arg.get('assumed_rank')
                or arg['shape'].replace(' ','')!=','.join(':' for _ in range(arg['rank']))):
            raise ValueError('optional copies require plain read-only assumed-shape numeric inputs')
        name=arg['name'];local=generate.identifier('fb_optional_'+name)
        info=generate.identifier('fb_optional_allocation_'+name)
        output['declarations'] += ['        '+dtype(arg,config['kind_name'])+', allocatable :: '+local+
            '('+','.join(':' for _ in range(arg['rank']))+')','        integer :: '+info]
        output['initial'] += ['        if (present('+name+')) then',
            '            '+config['status_argument']+'='+str(rule['allocation_status']),
            '            allocate('+local+',source='+name+',stat='+info+')',
            '            if ('+info+'/=0) return','        end if']
        output['actuals'][name]=local
    return output
