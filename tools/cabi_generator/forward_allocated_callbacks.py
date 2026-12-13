# SPDX-License-Identifier: MIT
"""Forward reviewed real-scalar callbacks with allocated vector results."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def prepare(rule,arg,tree,imports,config,root):
    required={'source','module','interface','mode','scalar_count','result_category',
              'extent_argument','extent_rounding','lifetime'}
    if (set(rule)!=required or rule['mode']!='allocated_array_function'
            or type(rule['scalar_count']) is not int or not 1<=rule['scalar_count']<=8
            or rule['result_category'] not in ('real','complex')
            or rule['extent_rounding']!='ceiling' or rule['lifetime']!='call'
            or not arg.get('_procedure')):
        raise ValueError('allocated callbacks need 1..8 real scalars and a ceiling-sized numeric vector')
    if set(arg['attributes'])-{'optional','intent(in)'}:
        raise ValueError('allocated callbacks cannot carry procedure-pointer ownership')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('callback source must name a plain Fortran source')
    for key in ('module','interface','extent_argument'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('allocated callback disagrees with native interface/import')
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
    bodies=[body for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Function_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('allocated callback needs one local abstract function interface')
    body=bodies[0];prefix,_,parameters,suffix=body.content[0].items
    if (prefix is not None or parameters is None or len(parameters.items)!=rule['scalar_count']
            or suffix is None or suffix.items[0] is None or suffix.items[1] is not None):
        raise ValueError('allocated callback needs non-pure scalar inputs and a separately declared result')
    names=[str(n).lower() for n in parameters.items]
    if len(set(names))!=len(names) or rule['extent_argument'] not in names:
        raise ValueError('allocated callback extent must name a reviewed scalar input')
    result=str(suffix.items[0]).lower();declared=discover.declarations(body)
    kind=config['kind_name'];category=rule['result_category'];count=len(names)
    def typ(info):return info['type'].replace(' ','').replace('kind=','')
    for name in names:
        info=declared.get(name,{})
        if (not info or typ(info)!='real('+kind+')' or info['rank']!=0
                or set(info['attributes'])!={'intent(in)'}):
            raise ValueError('allocated callback inputs must be required real scalars')
    info=declared.get(result,{})
    if (not info or typ(info)!=category+'('+kind+')' or info['rank']!=1
            or info['shape'].replace(' ','')!=':' or set(info['attributes'])!={'allocatable'}):
        raise ValueError('allocated callback result must be an allocatable numeric vector')
    code='real_'+str(count)+'_'+category
    paired='fb_alloc_pair_'+code;native='fb_alloc_native_'+code
    adapter='fb_adapter_'+arg['name'];generate.identifier(adapter)
    inputs=['fb_x'+str(i+1) for i in range(count)]
    extent=inputs[names.index(rule['extent_argument'])]
    declarations_in=['            real('+kind+'), intent(in) :: '+name+' !! scalar callback input'
                     for name in inputs]
    interfaces={paired:[
        '    abstract interface','        subroutine '+paired+'(values,result)',
        '            import '+kind,'            implicit none',
        '            !! s='+str(count)+'; n>=0 is the ceiling of the reviewed extent input.',
        '            real('+kind+'), intent(in) :: values(:) !! shape (s); scalar inputs in native order',
        '            '+category+'('+kind+'), intent(out) :: result(:) !! shape (n); callback output',
        '        end subroutine '+paired,'    end interface']}
    optional=arg['optional']
    arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
               _paired_procedure=paired)
    declarations=[];initialize=[];actual=adapter;callback=arg['name']
    if optional:
        interfaces[native]=[
            '    abstract interface','        function '+native+'('+','.join(inputs)+') result(fb_result)',
            '            import '+kind,'            implicit none',*declarations_in,
            '            '+category+'('+kind+'), allocatable :: fb_result(:)',
            '        end function '+native,'    end interface']
        actual='fb_proc_'+arg['name'];generate.identifier(actual)
        # Some supported compilers lose the interface of an optional procedure
        # dummy when it is called from an internal function. Capture it through
        # an explicitly typed, per-call pointer before entering that function.
        callback='fb_callback_'+arg['name'];generate.identifier(callback)
        declarations=['        procedure('+native+'), pointer :: '+actual,
                      '        procedure('+paired+'), pointer :: '+callback]
        initialize=['        nullify('+actual+')','        nullify('+callback+')',
                    '        if (present('+arg['name']+')) then',
                    '            '+callback+' => '+arg['name'],
                    '            '+actual+' => '+adapter,'        end if']
    adapters=[
        '        recursive function '+adapter+'('+','.join(inputs)+') result(fb_result)',
        '            use, intrinsic :: ieee_arithmetic, only: ieee_is_finite',
        *declarations_in,'            '+category+'('+kind+'), allocatable :: fb_result(:)',
        '            integer :: fb_n, fb_stat',
        '            allocate(fb_result(0))',
        '            if (fb_callback_failure/=0) return',
        '            if (.not.ieee_is_finite('+extent+')) then',
        '                fb_callback_failure='+str(config['invalid_status']),
        '                return','            end if',
        '            if ('+extent+'<0.or.'+extent+'>real(huge(fb_n)-1,'+kind+')) then',
        '                fb_callback_failure='+str(config['invalid_status']),
        '                return','            end if',
        '            fb_n=ceiling('+extent+')',
        '            deallocate(fb_result)',
        '            allocate(fb_result(fb_n),stat=fb_stat)',
        '            if (fb_stat/=0) then',
        '                allocate(fb_result(0))',
        '                fb_callback_failure='+str(config['invalid_status']),
        '                return','            end if',
        '            fb_result=0',
        '            call '+callback+'(['+','.join(inputs)+'],fb_result)',
        '        end function '+adapter]
    return dict(interfaces=interfaces,adapters=adapters,declarations=declarations,
                initialize=initialize,actual=actual)
