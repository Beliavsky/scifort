# SPDX-License-Identifier: MIT
"""Adapt pure logical scalar predicates through pure numeric decision callbacks."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def prepare(rule,arg,tree,imports,config,root):
    required={'source','module','interface','mode','scalar_count','lifetime'}
    if (set(rule)!=required or rule['mode']!='pure_predicate'
            or type(rule['scalar_count']) is not int or rule['scalar_count'] not in (2,3)
            or rule['lifetime']!='call' or not arg.get('_procedure')):
        raise ValueError('pure predicates require two or three reviewed real scalar inputs')
    if set(arg['attributes'])-{'optional','intent(in)'}:
        raise ValueError('pure predicates cannot carry procedure-pointer ownership')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('predicate source must name a plain Fortran source')
    for key in ('module','interface'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('predicate disagrees with the native interface/import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('predicate source needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('predicate provider must contain its reviewed module')
    bodies=[body for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Function_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('predicate needs one local abstract function interface')
    body=bodies[0];prefix,name,parameters,suffix=body.content[0].items
    prefixes=[str(p).lower() for p in prefix.items] if prefix else []
    typed=prefixes in (['pure','logical'],['logical','pure'])
    if (not typed and prefixes!=['pure'] or parameters is None
            or len(parameters.items)!=rule['scalar_count']
            or suffix is not None and suffix.items[1] is not None):
        raise ValueError('predicate must be pure with real scalar inputs and logical result')
    inputs=[str(n).lower() for n in parameters.items]
    if len(set(inputs))!=len(inputs):raise ValueError('predicate input names must be distinct')
    result=str(suffix.items[0] if suffix and suffix.items[0] is not None else name).lower()
    declared=discover.declarations(body);kind=config['kind_name']
    for n in inputs+([] if typed else [result]):
        info=declared.get(n,{})
        expected='real('+kind+')' if n in inputs else 'logical'
        if (not info or info['type'].replace(' ','').replace('kind=','')!=expected
                or info['rank'] or set(info['attributes'])!=({'intent(in)'} if n in inputs else set())):
            raise ValueError('predicate declaration disagrees with reviewed pure scalar signature')
    if typed and result in declared:raise ValueError('predicate result type must be declared once')
    count=len(inputs);paired='fb_pure_predicate_'+str(count)
    adapter='fb_adapter_'+arg['name'];generate.identifier(adapter)
    names=['fb_x'+str(i+1) for i in range(count)]
    declarations_in=['            real('+kind+'), intent(in) :: '+n+' !! scalar predicate input' for n in names]
    interfaces={paired:[
        '    abstract interface','        pure function '+paired+'('+','.join(names)+') result(fb_value)',
        '            import '+kind,'            implicit none',*declarations_in,
        '            real('+kind+') :: fb_value',
        '        end function '+paired,'    end interface']}
    optional=arg['optional']
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               _paired_procedure=paired)
    declarations=[];initialize=[];actual=adapter
    if optional:
        native='fb_native_predicate_'+str(count)
        interfaces[native]=[
            '    abstract interface','        pure function '+native+'('+','.join(names)+') result(fb_value)',
            '            import '+kind,'            implicit none',*declarations_in,
            '            logical :: fb_value','        end function '+native,'    end interface']
        actual='fb_proc_'+arg['name'];generate.identifier(actual)
        declarations=['        procedure('+native+'), pointer :: '+actual]
        initialize=['        nullify('+actual+')','        if (present('+arg['name']+')) '+actual+' => '+adapter]
    adapters=['        recursive pure function '+adapter+'('+','.join(names)+') result(fb_value)',
        *declarations_in,'            logical :: fb_value',
        '            fb_value='+arg['name']+'('+','.join(names)+')==1.0_'+kind,
        '        end function '+adapter]
    return dict(interfaces=interfaces,adapters=adapters,declarations=declarations,
                initialize=initialize,actual=actual)
