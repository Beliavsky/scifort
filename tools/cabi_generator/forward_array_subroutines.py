# SPDX-License-Identifier: MIT
"""Direct forwarding of reviewed heterogeneous array callback subroutines."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import generate
import generation_cache
import multi_array_callbacks


def interface_name(rule):
    return 'fb_arrays_'+multi_array_callbacks.tag(rule)+('_status' if 'native_status_argument' in rule else '')


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','arguments','lifetime'}
    if (not isinstance(rule,dict) or set(rule)-{'native_status_argument','promote_optional','preserve_optional'}!=fields
            or rule['mode']!='array_subroutine' or rule['lifetime']!='call' or not arg.get('_procedure')
            or set(arg['attributes'])-{'intent(in)','optional'}
            or ('promote_optional' in rule and (rule['promote_optional'] is not True or not arg['optional']))
            or ('preserve_optional' in rule and
                (rule['preserve_optional'] is not True or not arg['optional']))
            or ('preserve_optional' in rule and 'promote_optional' in rule)
            or arg['optional']!=(rule.get('promote_optional',False) or rule.get('preserve_optional',False))):
        raise ValueError('array_subroutine requires reviewed required, promoted or preserved optional presence')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('callback source must name plain Fortran')
    for k in ('module','interface'):generate.identifier(rule[k])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('array subroutine callback disagrees with the native interface import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
    proxy=dict(rule,error_status=config['invalid_status'])
    values=multi_array_callbacks.arguments(proxy)
    multi_array_callbacks.validate(proxy,modules[0],config['kind_name'])
    paired=interface_name(proxy);generate.identifier(paired)
    names=['a'+str(i+1) for i in range(len(values))];kind=config['kind_name']
    status='fb_native_status' if 'native_status_argument' in rule else None
    lines=['    abstract interface','        subroutine '+paired+'('+','.join(names+([status] if status else []))+')']
    for n,v in zip(names,values):
        for j in range(v['rank']):lines+=['            !! n_'+n+'_'+str(j+1)+'=size('+n+','+str(j+1)+')>=0.']
    lines+=['            import '+kind,'            implicit none']
    for n,v in zip(names,values):
        dims=','.join('n_'+n+'_'+str(j+1) for j in range(v['rank']))
        lines+=['            '+multi_array_callbacks.native_type(v['category'],kind)+', intent('+v['intent']+') :: '+
                n+'('+','.join(':' for _ in range(v['rank']))+') !! shape ('+dims+'); borrowed callback array']
    if status:
        lines+=['            integer, intent(out) :: '+status+' !! native callback outcome; zero on success']
    lines+=['        end subroutine '+paired,'    end interface']
    optional=rule.get('preserve_optional',False)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               optional=optional,_paired_procedure=paired)
    return dict(interfaces={paired:lines},adapters=[],declarations=[],initialize=[],actual=arg['name'])
