# SPDX-License-Identifier: MIT
"""Capture array callbacks with a separate native logical completion result."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import multi_array_callbacks
import forward_callback_capture


def transport_arguments(rule):
    return [*multi_array_callbacks.arguments(rule),
            dict(category='integer',rank=1,intent='out')]


def interface_name(rule):
    records=transport_arguments(rule)
    return 'fb_arrays_'+multi_array_callbacks.tag(dict(arguments=records))+'_logical_status'


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','arguments','logical_status_argument',
            'lifetime','capture_status'}
    if (not isinstance(rule,dict) or set(rule)-{'preserve_optional','promote_optional'}!=fields
            or rule['mode']!='array_logical_status_subroutine' or rule['lifetime']!='call'
            or rule['capture_status'] is not True or not arg.get('_procedure')
            or set(arg['attributes'])-{'intent(in)','optional'}
            or any(rule[k] is not True or not arg['optional'] for k in
                   ('preserve_optional','promote_optional') if k in rule)
            or 'preserve_optional' in rule and 'promote_optional' in rule
            or arg['optional']!=bool(rule.get('preserve_optional') or rule.get('promote_optional'))):
        raise ValueError('logical-status callbacks require captured failures and reviewed optional presence')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('logical-status callback source must name plain Fortran')
    for key in ('module','interface','logical_status_argument'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('logical-status callback disagrees with its native interface import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):
        raise ValueError('logical-status callback provider requires plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('logical-status callback needs its reviewed provider module')
    bodies=[b for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for b in block.content if isinstance(b,F.Subroutine_Body)
            and str(b.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('logical-status callback needs one local abstract subroutine')
    body=bodies[0];prefix,_,parameters,binding=body.content[0].items
    prefixes=[str(p).lower() for p in prefix.items] if prefix else []
    if prefixes not in ([],['recursive']) or parameters is None or binding is not None:
        raise ValueError('logical-status callback must be an ordinary non-pure subroutine')
    records=multi_array_callbacks.arguments(rule)
    transport_arguments(rule)  # Validate the complete paired signature, including its extra output.
    args=audit_parser.arguments(body,discover.arguments)
    if len(args)!=len(records)+1 or args[-1]['name']!=rule['logical_status_argument']:
        raise ValueError('logical status must be the reviewed trailing native output')
    status=args[-1]
    if status['type']!='logical' or status['rank'] or status['attributes']!=['intent(out)']:
        raise ValueError('logical status requires a default logical scalar intent(out)')
    kind=config['kind_name']
    for native,record in zip(args,records):
        if (native['type'].replace(' ','').replace('kind=','')!=
                multi_array_callbacks.native_type(record['category'],kind)
                or native['rank']!=record['rank'] or native.get('assumed_rank')
                or set(native['attributes'])!={'intent('+record['intent']+')'}
                or native['shape'].replace(' ','')!=','.join(':' for _ in range(record['rank']))):
            raise ValueError('logical-status callback data disagrees with its reviewed array signature')
    paired=interface_name(rule);native=generate.identifier(paired+'_native')
    names=['a'+str(i+1) for i in range(len(records))]
    flag='fb_logical_flag';adapter=generate.identifier('fb_adapter_'+arg['name'])
    native_declarations=[]
    for name,record in zip(names,records):
        dimensions=','.join('n_'+name+'_'+str(i+1) for i in range(record['rank']))
        native_declarations.extend('            !! n_'+name+'_'+str(i+1)+'=size('+name+','+str(i+1)+')>=0.'
                                   for i in range(record['rank']))
        native_declarations.append('            '+multi_array_callbacks.native_type(record['category'],kind)+
            ', intent('+record['intent']+') :: '+name+'('+','.join(':' for _ in range(record['rank']))+
            ') !! shape ('+dimensions+'); borrowed callback array')
    paired_lines=['    abstract interface','        subroutine '+paired+'('+','.join(
        [*names,flag,'fb_native_status'])+')','            import '+kind,'            implicit none',
        *native_declarations,'            integer, intent(out) :: '+flag+'(:) !! shape (1); zero false, one true',
        '            integer, intent(out) :: fb_native_status !! zero transport success',
        '        end subroutine '+paired,'    end interface']
    native_lines=['    abstract interface','        subroutine '+native+'('+','.join([*names,'ok'])+')',
        '            import '+kind,'            implicit none',*native_declarations,
        '            logical, intent(out) :: ok !! native numerical callback completion',
        '        end subroutine '+native,'    end interface']
    optional=rule.get('preserve_optional',False)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               optional=optional,_paired_procedure=paired)
    callback,actual,pointers,initialize=forward_callback_capture.prepare(
        arg['name'],paired,native,adapter,optional)
    zeros=['            '+name+'=0' for name,record in zip(names,records) if record['intent']=='out']
    body=['        recursive subroutine '+adapter+'('+','.join([*names,'ok'])+')',
        *native_declarations,'            logical, intent(out) :: ok !! native numerical completion',
        '            integer :: callback_status, '+flag+'(1)','            ok=.false.',*zeros,
        '            if (fb_callback_failure/=0) return','            callback_status=0',
        '            '+flag+'=0','            call '+callback+'('+','.join([*names,flag,'callback_status'])+')',
        '            if (callback_status/=0) then','                fb_callback_failure=callback_status',
        *['    '+line for line in zeros],'                return','            end if',
        '            if ('+flag+'(1)/=0.and.'+flag+'(1)/=1) then',
        '                fb_callback_failure='+str(config['invalid_status']),
        *['    '+line for line in zeros],'                return','            end if',
        '            ok='+flag+'(1)==1','        end subroutine '+adapter]
    return dict(interfaces={paired:paired_lines,native:native_lines},adapters=body,
                declarations=pointers,initialize=initialize,actual=actual)
