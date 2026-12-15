# SPDX-License-Identifier: MIT
"""Forward reviewed vector reductions directly or through paired numeric arrays."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_callback_capture


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','pure','lifetime'}
    paired=isinstance(rule,dict) and bool({'category','result_category'} & set(rule))
    if paired:fields|={'category','result_category'}
    capture=isinstance(rule,dict) and rule.get('capture_status') is True
    optional=isinstance(rule,dict) and rule.get('preserve_optional') is True
    promoted=isinstance(rule,dict) and rule.get('promote_optional') is True
    options={'capture_status','preserve_optional','promote_optional'}
    if (not isinstance(rule,dict) or set(rule)-options!=fields or rule['mode']!='vector_reduction'
            or type(rule['pure']) is not bool or rule['lifetime']!='call'
            or not arg.get('_procedure') or arg['optional']!=(optional or promoted)
            or set(arg['attributes'])-{'intent(in)','optional'}
            or 'capture_status' in rule and not capture
            or any(key in rule and rule[key] is not True for key in ('preserve_optional','promote_optional'))
            or optional and promoted or (optional or promoted) and not capture
            or capture and rule['pure']):
        raise ValueError('vector_reduction requires a required synchronous native function and reviewed purity')
    category=rule.get('category','real');result_category=rule.get('result_category','real')
    if paired and (category not in ('real','complex') or result_category not in ('real','complex')
                   or rule['pure']):
        raise ValueError('paired vector reductions require reviewed numeric categories and non-pure callbacks')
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
    def numeric(info,cat):return info.get('type','').replace(' ','').replace('kind=','')==cat+'('+kind+')'
    if (not numeric(inp,category) or inp.get('rank')!=1 or inp.get('shape','').strip()!=':'
            or set(inp.get('attributes',[]))!={'intent(in)'}
            or not numeric(out,result_category) or out.get('rank')!=0 or out.get('attributes')):
        raise ValueError('vector reduction requires a reviewed assumed-shape input and ordinary scalar result')
    if capture:return captured_adapter(arg,kind,category,result_category,optional)
    if paired:return paired_adapter(arg,kind,category,result_category)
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


def paired_adapter(arg,kind,category,result_category):
    """A one-element output uses the established arrays_to_arrays error protocol."""
    interface='fb_reduce_pair_'+category+'_'+result_category+'_1'
    adapter='fb_adapter_'+arg['name'];generate.identifier(adapter)
    lines=['    abstract interface','        subroutine '+interface+'(values,result)',
        '            import '+kind,'            implicit none',
        '            !! n=size(values)>=0; size(result)=1; borrowed elements retain native order.',
        '            '+category+'('+kind+'), intent(in) :: values(:) !! shape (n); callback input values',
        '            '+result_category+'('+kind+'), intent(out) :: result(:) !! shape (1); reduction result',
        '        end subroutine '+interface,'    end interface']
    arg.update(type='procedure('+interface+')',attributes=['intent(in)'],_paired_procedure=interface)
    adapters=['        recursive function '+adapter+'(fb_values) result(fb_value)',
        '            !! n=size(fb_values)>=0; elements retain native order.',
        '            '+category+'('+kind+'), intent(in) :: fb_values(:) !! shape (n); callback input values',
        '            '+result_category+'('+kind+') :: fb_value !! caller-defined reduction result',
        '            '+result_category+'('+kind+') :: fb_result(1)',
        '            fb_value=0',
        '            if (fb_callback_failure/=0) return',
        '            fb_result=0',
        '            call '+arg['name']+'(fb_values,fb_result)',
        '            fb_value=fb_result(1)','        end function '+adapter]
    return dict(interfaces={interface:lines},adapters=adapters,declarations=[],initialize=[],actual=adapter)


def captured_interface_name(category='real',result_category='real'):
    return 'fb_reduce_pair_'+category+'_'+result_category+'_1_status'


def captured_adapter(arg,kind,category,result_category,optional):
    """Pair a vector reduction with an explicit callback completion status."""
    paired=captured_interface_name(category,result_category)
    native='fb_reduce_native_'+category+'_'+result_category
    adapter='fb_adapter_'+arg['name']
    for name in (paired,native,adapter):generate.identifier(name)
    interfaces={paired:[
        '    abstract interface','        subroutine '+paired+'(values,result,fb_native_status)',
        '            import '+kind,'            implicit none',
        '            !! n=size(values)>=0; size(result)=1.',
        '            '+category+'('+kind+'), intent(in) :: values(:) !! shape (n); borrowed vector',
        '            '+result_category+'('+kind+'), intent(out) :: result(:) !! shape (1); reduction',
        '            integer, intent(out) :: fb_native_status !! zero successful callback',
        '        end subroutine '+paired,'    end interface'],
        native:['    abstract interface','        function '+native+'(values) result(value)',
        '            import '+kind,'            implicit none',
        '            !! n=size(values)>=0.',
        '            '+category+'('+kind+'), intent(in) :: values(:) !! shape (n); borrowed vector',
        '            '+result_category+'('+kind+') :: value !! scalar reduction',
        '        end function '+native,'    end interface']}
    callback,actual,declarations,initialize=forward_callback_capture.prepare(
        arg['name'],paired,native,adapter,optional)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               optional=optional,_paired_procedure=paired)
    body=['        recursive function '+adapter+'(values) result(value)',
        '            !! n=size(values)>=0; borrowed elements retain native order.',
        '            '+category+'('+kind+'), intent(in) :: values(:) !! shape (n); callback input',
        '            '+result_category+'('+kind+') :: value !! scalar callback result',
        '            '+result_category+'('+kind+') :: output(1)',
        '            integer :: callback_status','            value=0',
        '            if (fb_callback_failure/=0) return',
        '            output=0','            callback_status=0',
        '            call '+callback+'(values,output,callback_status)',
        '            if (callback_status/=0) then',
        '                fb_callback_failure=callback_status','                return','            end if',
        '            value=output(1)','        end function '+adapter]
    return dict(interfaces=interfaces,adapters=body,declarations=declarations,
                initialize=initialize,actual=actual)
