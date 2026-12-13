# SPDX-License-Identifier: MIT
"""Direct forwarding of reviewed real-vector to real-scalar callback functions."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','pure','lifetime'}
    if (not isinstance(rule,dict) or set(rule)!=fields or rule['mode']!='vector_reduction'
            or type(rule['pure']) is not bool or rule['lifetime']!='call'
            or not arg.get('_procedure') or arg['optional']
            or set(arg['attributes'])-{'intent(in)'}):
        raise ValueError('vector_reduction requires a required synchronous native function and reviewed purity')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('callback source must name plain Fortran')
    for key in ('module','interface'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('vector reduction disagrees with the native interface import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
    bodies=[body for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Function_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('vector reduction needs one local abstract function interface')
    body=bodies[0];prefix,_,parameters,suffix=body.content[0].items
    expected=['pure'] if rule['pure'] else []
    if (([str(p).lower() for p in prefix.items] if prefix else [])!=expected
            or parameters is None or len(parameters.items)!=1
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('vector reduction needs reviewed purity, one vector and a separately declared scalar result')
    values=str(parameters.items[0]).lower();result=str(suffix.items[0]).lower()
    declared=discover.declarations(body);kind=config['kind_name']
    inp=declared.get(values,{});out=declared.get(result,{})
    def real(info):return info.get('type','').replace(' ','').replace('kind=','')=='real('+kind+')'
    if (not real(inp) or inp.get('rank')!=1 or inp.get('shape','').strip()!=':'
            or set(inp.get('attributes',[]))!={'intent(in)'}
            or not real(out) or out.get('rank')!=0 or out.get('attributes')):
        raise ValueError('vector reduction requires an assumed-shape real input and an ordinary real scalar result')
    interface='fb_reduce_real_1_'+('pure' if rule['pure'] else 'impure')
    lines=['    abstract interface',
        '        '+('pure ' if rule['pure'] else '')+'function '+interface+'(values) result(value)',
        '            import '+kind,'            implicit none',
        '            !! n=size(values)>=0; borrowed elements retain native order.',
        '            real('+kind+'), intent(in) :: values(:) !! shape (n); callback input values',
        '            real('+kind+') :: value !! caller-defined reduction result',
        '        end function '+interface,'    end interface']
    arg.update(type='procedure('+interface+')',attributes=['intent(in)'],_paired_procedure=interface)
    return dict(interfaces={interface:lines},adapters=[],declarations=[],initialize=[],actual=arg['name'])
