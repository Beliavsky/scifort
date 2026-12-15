# SPDX-License-Identifier: MIT
"""Preserve native higher-order solver signatures while capturing foreign failure."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import generate
import generation_cache
import nested_operator_callbacks
import forward_callback_capture

PAIRED='fb_two_operator_solver_status'
OPERATOR='fb_borrowed_real_operator'


def interfaces(kind):
    operator=['    abstract interface','        subroutine '+OPERATOR+'(x,y,ok)',
        '            import '+kind,'            implicit none',
        '            real('+kind+'), intent(in) :: x(:) !! shape (n); n=size(x)>=0',
        '            real('+kind+'), intent(out) :: y(:) !! shape (n); operator output',
        '            logical, intent(out) :: ok !! native numerical outcome',
        '        end subroutine '+OPERATOR,'    end interface']
    declarations=['            procedure('+OPERATOR+') :: op1,op2 !! borrowed native operators',
        '            real('+kind+'), intent(in) :: rhs(:) !! shape (n); n=size(rhs)>=0',
        '            real('+kind+'), intent(in) :: tolerance !! requested linear tolerance',
        '            integer, intent(in) :: budget !! requested iteration budget',
        '            real('+kind+'), intent(out) :: solution(:) !! shape (n); solution vector',
        '            logical, intent(out) :: ok !! native numerical callback completion']
    output={OPERATOR:operator}
    for name,status in ((PAIRED,True),(PAIRED+'_native',False)):
        args='op1,op2,rhs,tolerance,budget,solution,ok'+(',fb_native_status' if status else '')
        output[name]=['    abstract interface','        subroutine '+name+'('+args+')',
            '            import '+kind+','+OPERATOR,'            implicit none',*declarations,
            *(['            integer, intent(out) :: fb_native_status !! zero transport success'] if status else []),
            '        end subroutine '+name,'    end interface']
    return output,declarations


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','capture_status','lifetime'}
    if (not isinstance(rule,dict) or set(rule)-{'preserve_optional','promote_optional'}!=fields
            or rule['mode']!='nested_operator_solver_subroutine' or rule['capture_status'] is not True
            or rule['lifetime']!='call' or not arg.get('_procedure')
            or set(arg['attributes'])-{'intent(in)','optional'}
            or any(rule[k] is not True or not arg['optional'] for k in
                   ('preserve_optional','promote_optional') if k in rule)
            or 'preserve_optional' in rule and 'promote_optional' in rule
            or arg['optional']!=bool(rule.get('preserve_optional') or rule.get('promote_optional'))):
        raise ValueError('nested solver forwarding requires captured failure and reviewed optional presence')
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('nested solver source must name plain Fortran')
    for key in ('module','interface'):generate.identifier(rule[key])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('nested solver callback disagrees with its native interface import')
    path=(root/rule['source']).resolve();text=path.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('nested solver provider needs plain Fortran')
    parsed=tree if path==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('nested solver requires its exact reviewed module')
    nested_operator_callbacks.validate_signature(modules[0],rule['interface'],config['kind_name'])
    definitions,declarations=interfaces(config['kind_name'])
    optional=rule.get('preserve_optional',False)
    arg.update(type='procedure('+PAIRED+')',attributes=['intent(in)']+(['optional'] if optional else []),
               optional=optional,_paired_procedure=PAIRED)
    adapter=generate.identifier('fb_adapter_'+arg['name'])
    callback,actual,pointers,initialize=forward_callback_capture.prepare(
        arg['name'],PAIRED,PAIRED+'_native',adapter,optional)
    body=['        recursive subroutine '+adapter+'(op1,op2,rhs,tolerance,budget,solution,ok)',
        *declarations,'            integer :: callback_status','            solution=0','            ok=.false.',
        '            if (fb_callback_failure/=0) return','            callback_status=0',
        '            call '+callback+'(op1,op2,rhs,tolerance,budget,solution,ok,callback_status)',
        '            if (callback_status/=0) then','                fb_callback_failure=callback_status',
        '                solution=0','                ok=.false.','            end if',
        '        end subroutine '+adapter]
    return dict(interfaces=definitions,adapters=body,declarations=pointers,
                initialize=initialize,actual=actual)
