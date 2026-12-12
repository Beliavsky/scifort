# SPDX-License-Identifier: MIT
"""Adapt reviewed array-valued native callbacks to paired-array subroutines."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def prepare(rule,arg,tree,imports,config,root):
    required={'source','module','interface','category','result_category','rank','lifetime','mode'}
    if (set(rule)!=required or rule['mode']!='array_function'
            or rule['category'] not in ('real','complex')
            or rule['result_category'] not in ('real','complex')
            or type(rule['rank']) is not int or not 1<=rule['rank']<=3
            or rule['lifetime']!='call' or not arg.get('_procedure')):
        raise ValueError('array-function callbacks require reviewed numeric rank 1..3 same-shape results')
    if set(arg['attributes'])-{'optional','intent(in)'}:
        raise ValueError('array-function callbacks cannot carry procedure-pointer ownership')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('callback source must name a plain Fortran source')
    for key in ('module','interface'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('array-function callback disagrees with native interface/import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
    if source==(root/config['source']).resolve():parsed=tree
    else:parsed,_=audit_parser.parse(text)
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
    bodies=[body for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Function_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('callback needs one local abstract function interface')
    body=bodies[0];prefix,_,parameters,suffix=body.content[0].items
    if (prefix is not None or parameters is None or len(parameters.items)!=1
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('array-function callback needs one input and a separately declared result')
    input_name=str(parameters.items[0]).lower();result_name=str(suffix.items[0]).lower()
    declarations=discover.declarations(body)
    if input_name not in declarations or result_name not in declarations:
        raise ValueError('callback input and result require declarations')
    inp=declarations[input_name];out=declarations[result_name]
    rank=rule['rank'];category=rule['category'];result_category=rule['result_category']
    kind=config['kind_name']
    def typ(info):return info['type'].replace(' ','').replace('kind=','')
    if (typ(inp)!=category+'('+kind+')' or inp['rank']!=rank
            or set(inp['attributes'])!={'intent(in)'} or inp['shape'].replace(' ','')!=','.join([':']*rank)
            or typ(out)!=result_category+'('+kind+')' or out['rank']!=rank or out['attributes']):
        raise ValueError('callback input/result declarations disagree with reviewed array categories')
    # Compare parsed extent expressions individually; do not split commas inside SIZE.
    entities=[entity for decl in walk(body,F.Type_Declaration_Stmt) for entity in decl.items[2].items
              if str(entity.items[0]).lower()==result_name]
    if len(entities)!=1 or not isinstance(entities[0].items[1],F.Explicit_Shape_Spec_List):
        raise ValueError('array-function result must have explicit same-input extents')
    for axis,extent in enumerate(entities[0].items[1].items,1):
        lower,upper=extent.items
        valid={'size('+input_name+','+str(axis)+')'}
        if rank==1:valid.add('size('+input_name+')')
        if lower is not None or str(upper).lower().replace(' ','') not in valid:
            raise ValueError('array-function result extents must be SIZE(input,axis)')
    code=category+'_'+result_category+'_'+str(rank)
    paired='fb_pair_function_'+code;native='fb_function_'+code
    adapter='fb_adapter_'+arg['name'];generate.identifier(adapter)
    dimensions=','.join([':']*rank)
    extents=','.join('size(fb_values,'+str(i)+')' for i in range(1,rank+1))
    symbols=','.join('n'+str(i) for i in range(1,rank+1))
    note='; '.join('n'+str(i)+'=size(fb_values,'+str(i)+')>=0' for i in range(1,rank+1))
    interfaces={paired:[
        '    abstract interface','        subroutine '+paired+'(values,result)',
        '            import '+kind,'            implicit none',
        '            !! '+note.replace('fb_values','values'),
        '            '+category+'('+kind+'), intent(in) :: values('+dimensions+') !! shape ('+symbols+'); input',
        '            '+result_category+'('+kind+'), intent(out) :: result('+dimensions+') !! shape ('+symbols+'); output',
        '        end subroutine '+paired,'    end interface']}
    optional=arg['optional']
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               _paired_procedure=paired)
    declarations=[];initialize=[];actual=adapter
    if optional:
        interfaces[native]=[
            '    abstract interface','        function '+native+'(fb_values) result(fb_function_result)',
            '            import '+kind,'            implicit none','            !! '+note,
            '            '+category+'('+kind+'), intent(in) :: fb_values('+dimensions+') !! shape ('+symbols+'); input',
            '            '+result_category+'('+kind+') :: fb_function_result('+extents+')',
            '        end function '+native,'    end interface']
        actual='fb_proc_'+arg['name'];generate.identifier(actual)
        declarations=['        procedure('+native+'), pointer :: '+actual]
        initialize=['        nullify('+actual+')','        if (present('+arg['name']+')) '+actual+' => '+adapter]
    adapters=[
        '        recursive function '+adapter+'(fb_values) result(fb_function_result)',
        '            !! '+note,
        '            '+category+'('+kind+'), intent(in) :: fb_values('+dimensions+') !! shape ('+symbols+'); input',
        '            '+result_category+'('+kind+') :: fb_function_result('+extents+')',
        '            fb_function_result=0',
        '            if (fb_callback_failure/=0) return',
        '            call '+arg['name']+'(fb_values,fb_function_result)',
        '        end function '+adapter]
    return dict(interfaces=interfaces,adapters=adapters,declarations=declarations,
                initialize=initialize,actual=actual)
