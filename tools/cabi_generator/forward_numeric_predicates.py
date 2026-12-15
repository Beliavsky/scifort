# SPDX-License-Identifier: MIT
"""Capture mixed real/integer scalar/array predicates without exposing logical layout."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import multi_array_callbacks
import forward_callback_capture


def transport_arguments(rule):
    records=rule['arguments']
    if (not isinstance(records,list) or not 1<=len(records)<=7
            or any(not isinstance(r,dict) or set(r)!={'category','rank','intent'}
                or r['category'] not in ('real','integer') or type(r['rank']) is not int
                or not 0<=r['rank']<=3 or r['intent']!='in' for r in records)):
        raise ValueError('numeric predicates need 1..7 real/integer scalar/array inputs, rank 0..3')
    values=[dict(r,rank=max(1,r['rank'])) for r in records]
    values.append(dict(category='integer',rank=1,intent='out'))
    return values


def interface_name(rule):
    return 'fb_predicate_'+multi_array_callbacks.tag(dict(arguments=transport_arguments(rule)))+'_status'


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','arguments','lifetime','capture_status','failure_result'}
    if (not isinstance(rule,dict) or set(rule)-{'preserve_optional','promote_optional'}!=fields
            or rule['mode']!='numeric_predicate' or rule['capture_status'] is not True
            or type(rule['failure_result']) is not bool or rule['lifetime']!='call'
            or not arg.get('_procedure') or set(arg['attributes'])-{'intent(in)','optional'}
            or any(rule[k] is not True or not arg['optional'] for k in
                   ('preserve_optional','promote_optional') if k in rule)
            or 'preserve_optional' in rule and 'promote_optional' in rule
            or arg['optional']!=bool(rule.get('preserve_optional') or rule.get('promote_optional'))):
        raise ValueError('numeric predicates need captured status, a boolean failure result and reviewed presence')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('numeric predicate source must name plain Fortran')
    for key in ('module','interface'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('numeric predicate disagrees with its native interface import')
    path=(root/rule['source']).resolve();text=path.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('numeric predicates require plain Fortran')
    parsed=tree if path==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('numeric predicate requires its reviewed provider module')
    bodies=[b for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for b in block.content if isinstance(b,F.Function_Body)
            and str(b.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('numeric predicate needs one local abstract function')
    body=bodies[0];prefix,name,parameters,suffix=body.content[0].items
    prefixes=[str(p).lower() for p in prefix.items] if prefix else []
    prefixes=[p for p in prefixes if p!='recursive']
    if (prefixes not in ([],['logical']) or parameters is None
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('numeric predicate needs a non-pure logical function with an explicit result')
    args=audit_parser.arguments(body,discover.arguments);records=rule['arguments']
    transport=transport_arguments(rule);kind=config['kind_name']
    if len(args)!=len(records):raise ValueError('numeric predicate argument count disagrees with its review')
    declared=discover.declarations(body);result=str(suffix.items[0]).lower()
    if prefixes==[]:
        info=declared.get(result,{})
        if info.get('type')!='logical' or info['rank'] or info['attributes']:
            raise ValueError('numeric predicate result must be an ordinary default logical scalar')
    elif result in declared:raise ValueError('numeric predicate result type must be declared once')
    for native,record in zip(args,records):
        expected='integer' if record['category']=='integer' else 'real('+kind+')'
        if (native['type'].replace(' ','').replace('kind=','')!=expected
                or native['rank']!=record['rank'] or native.get('assumed_rank')
                or set(native['attributes'])!={'intent(in)'}
                or record['rank'] and native['shape'].replace(' ','')!=','.join(':' for _ in range(record['rank']))):
            raise ValueError('numeric predicate input disagrees with its reviewed type/rank/intent')
    paired=interface_name(rule);native_name=generate.identifier(paired+'_native')
    adapter=generate.identifier('fb_adapter_'+arg['name']);names=['a'+str(i+1) for i in range(len(records))]
    paired_declarations=[];native_declarations=[]
    for name,record,wire in zip(names,records,transport):
        dtype=multi_array_callbacks.native_type(record['category'],kind)
        for axis in range(wire['rank']):
            if record['rank']:
                note='            !! n_'+name+'_'+str(axis+1)+'=size('+name+','+str(axis+1)+')>=0.'
                paired_declarations.append(note);native_declarations.append(note)
        dims=','.join('n_'+name+'_'+str(i+1) for i in range(record['rank']))
        paired_shape=','.join(':' for _ in range(wire['rank']))
        paired_declarations.append('            '+dtype+', intent(in) :: '+name+'('+paired_shape+
            ') !! shape ('+(dims if record['rank'] else '1')+'); borrowed predicate input')
        native_declarations.append('            '+dtype+', intent(in) :: '+name+
            ('('+','.join(':' for _ in range(record['rank']))+')' if record['rank'] else '')+
            (' !! shape ('+dims+'); borrowed predicate input' if record['rank'] else ' !! scalar predicate input'))
    interfaces={paired:['    abstract interface','        subroutine '+paired+'('+','.join(
        [*names,'decision','fb_native_status'])+')','            import '+kind,'            implicit none',
        *paired_declarations,'            integer, intent(out) :: decision(:) !! shape (1); zero false, one true',
        '            integer, intent(out) :: fb_native_status !! zero transport success',
        '        end subroutine '+paired,'    end interface'],
        native_name:['    abstract interface','        function '+native_name+'('+','.join(names)+') result(value)',
        '            import '+kind,'            implicit none',*native_declarations,
        '            logical :: value','        end function '+native_name,'    end interface']}
    optional=rule.get('preserve_optional',False)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               optional=optional,_paired_procedure=paired)
    callback,actual,pointers,initialize=forward_callback_capture.prepare(
        arg['name'],paired,native_name,adapter,optional)
    actuals=[name if record['rank'] else '['+name+']' for name,record in zip(names,records)]
    body=['        recursive function '+adapter+'('+','.join(names)+') result(value)',*native_declarations,
        '            logical :: value','            integer :: decision(1),callback_status',
        '            value='+('.true.' if rule['failure_result'] else '.false.'),
        '            if (fb_callback_failure/=0) return','            decision=0','            callback_status=0',
        '            call '+callback+'('+','.join([*actuals,'decision','callback_status'])+')',
        '            if (callback_status/=0) then','                fb_callback_failure=callback_status',
        '                return','            end if','            if (decision(1)/=0.and.decision(1)/=1) then',
        '                fb_callback_failure='+str(config['invalid_status']),
        '                return','            end if','            value=decision(1)==1',
        '        end function '+adapter]
    return dict(interfaces=interfaces,adapters=body,declarations=pointers,initialize=initialize,actual=actual)
