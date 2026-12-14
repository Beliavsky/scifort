# SPDX-License-Identifier: MIT
"""Caller capacities for reviewed native allocated output arguments."""
import generate


def prepare(policy,args,config,dtype):
    if not isinstance(policy,dict) or not policy:
        raise ValueError('output_capacity requires a nonempty output policy')
    original={a['name']:a for a in args}
    intrinsics={'allocated','shape','size','any'}
    if (set(original)|{config['status_argument']}) & intrinsics:
        raise ValueError('capacity forwarding arguments shadow intrinsics; use argument_names')
    if set(policy)-set(original):raise ValueError('capacity outputs must be native arguments')
    reserved=set(original)|{config['status_argument']}|intrinsics
    added=[];declarations=[];initial=[];metadata=[];checks=[];copies=[];actuals={}
    for name,options in policy.items():
        info=original[name]
        if (not isinstance(options,dict) or set(options)!={'sizes','allow_unallocated'}
                or type(options['allow_unallocated']) is not bool):
            raise ValueError('capacity output requires sizes/allow_unallocated')
        attrs=set(info['attributes'])
        if (attrs-{'intent(out)','allocatable','optional'} or 'intent(out)' not in attrs
                or 'allocatable' not in attrs or info.get('assumed_rank')
                or type(info['rank']) is not int or not 1<=info['rank']<=15
                or info['shape'].replace(' ','')!=','.join(':' for _ in range(info['rank']))
                or not info['type'].startswith(('real','complex','integer','logical'))):
            raise ValueError('capacity outputs require allocated native numeric output arrays')
        typ=dtype(info,config['kind_name']);sizes=options['sizes']
        if not isinstance(sizes,list) or len(sizes)!=info['rank']:
            raise ValueError('capacity size outputs must match native rank')
        for size in sizes:
            generate.identifier(size)
            if size in reserved or size.startswith('fb_'):
                raise ValueError('capacity sizes must have unique new names')
            reserved.add(size)
            added.append(dict(name=size,type='integer',rank=0,shape=None,intent='out',
                              attributes=['intent(out)'],optional=False,_capacity_output=True))
            initial.append('        '+size+'=0')
        local='fb_capacity_'+name;generate.identifier(local)
        actuals[name]=local
        declarations.append('        '+typ+', allocatable :: '+local+'('+','.join(':' for _ in sizes)+')')
        initial.append('        '+name+('=.false.' if typ=='logical' else '=0'))
        info.update(intent='out',attributes=['intent(out)'],optional=False,_capacity_output=True)
        metadata+=['        if (allocated('+local+')) then',*[
            '            '+size+'=size('+local+','+str(i)+')' for i,size in enumerate(sizes,1)],
            '        end if']
        if not options['allow_unallocated']:
            checks.append('        if (.not.allocated('+local+')) return')
        checks.append('        if (any(shape('+name+')<['+','.join(sizes)+'])) return')
        section=','.join('1:'+size for size in sizes)
        copies.append('        if (allocated('+local+')) '+name+'('+section+')='+local)
    args.extend(added)
    status=config['status_argument']
    finish=['        if ('+status+'/=0) return','        '+status+'='+str(config['invalid_status']),
            *metadata,*checks,*copies,'        '+status+'=0']
    return dict(declarations=declarations,initial=initial,finish=finish,actuals=actuals,
                metadata=metadata,checks=checks,copies=copies)
