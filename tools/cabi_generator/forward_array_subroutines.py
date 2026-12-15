# SPDX-License-Identifier: MIT
"""Direct forwarding of reviewed heterogeneous array callback subroutines."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import generate
import generation_cache
import multi_array_callbacks
import forward_callback_capture


def interface_name(rule):
    return 'fb_arrays_'+multi_array_callbacks.tag(rule)+('_status' if
        'native_status_argument' in rule or rule.get('capture_status') else '')


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','arguments','lifetime'}
    if (not isinstance(rule,dict) or set(rule)-{'native_status_argument','promote_optional','preserve_optional','capture_status'}!=fields
            or rule['mode']!='array_subroutine' or rule['lifetime']!='call' or not arg.get('_procedure')
            or set(arg['attributes'])-{'intent(in)','optional'}
            or ('promote_optional' in rule and (rule['promote_optional'] is not True or not arg['optional']))
            or ('preserve_optional' in rule and
                (rule['preserve_optional'] is not True or not arg['optional']))
            or ('preserve_optional' in rule and 'promote_optional' in rule)
            or ('capture_status' in rule and (rule['capture_status'] is not True
                                             or 'native_status_argument' in rule))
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
    status='fb_native_status' if 'native_status_argument' in rule or rule.get('capture_status') else None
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
    if rule.get('capture_status'):
        return captured_adapter(arg,paired,lines,names,values,kind,optional)
    return dict(interfaces={paired:lines},adapters=[],declarations=[],initialize=[],actual=arg['name'])


def captured_adapter(arg,paired,lines,names,values,kind,optional):
    """Retain the original native interface while capturing the paired status."""
    native=generate.identifier(paired+'_native')
    adapter=generate.identifier('fb_adapter_'+arg['name'])
    native_lines=['    abstract interface',
        '        subroutine '+native+'('+','.join(names)+')',
        '            import '+kind,'            implicit none']
    declarations=[]
    initial=[]
    for name,value in zip(names,values):
        shape=','.join(':' for _ in range(value['rank']))
        dimensions=','.join('n_'+name+'_'+str(i+1) for i in range(value['rank']))
        declaration=(multi_array_callbacks.native_type(value['category'],kind)+
            ', intent('+value['intent']+') :: '+name+'('+shape+') !! shape ('+
            dimensions+'); borrowed callback array')
        for i in range(value['rank']):
            note='!! n_'+name+'_'+str(i+1)+'=size('+name+','+str(i+1)+')>=0.'
            native_lines.append('            '+note)
            declarations.append('            '+note)
        native_lines.append('            '+declaration)
        declarations.append('            '+declaration)
        if value['intent']=='out':initial.append('            '+name+'=0')
    native_lines+=['        end subroutine '+native,'    end interface']
    callback,actual,pointers,initialize=forward_callback_capture.prepare(
        arg['name'],paired,native,adapter,optional)
    body=['        recursive subroutine '+adapter+'('+','.join(names)+')',
          *declarations,'            integer :: callback_status',*initial,
          '            if (fb_callback_failure/=0) return',
          '            callback_status=0',
          '            call '+callback+'('+','.join([*names,'callback_status'])+')',
          '            if (callback_status/=0) then',
          '                fb_callback_failure=callback_status',*['    '+line for line in initial],
          '            end if','        end subroutine '+adapter]
    return dict(interfaces={paired:lines,native:native_lines},adapters=body,
                declarations=pointers,initialize=initialize,actual=actual)
