# SPDX-License-Identifier: MIT
"""Review native allocated vector callbacks without inferring a result length."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import borrowed_vector_callbacks
import generate
import generation_cache


def prepare(rule, arg, tree, imports, config, root):
    fields = {'source','module','interface','mode','lifetime','promote_optional'}
    if (set(rule) != fields or rule['mode'] != 'borrowed_vector_function'
            or rule['lifetime'] != 'call' or type(rule['promote_optional']) is not bool
            or not arg.get('_procedure')
            or rule['promote_optional'] != arg['optional']
            or set(arg['attributes'])-{'optional','intent(in)'}):
        raise ValueError('borrowed-vector forwarding requires reviewed call lifetime and optional promotion')
    for key in ('module','interface'):
        generate.identifier(rule[key])
    if not isinstance(rule['source'],str) or not rule['source']:
        raise ValueError('borrowed-vector callback source must name a plain Fortran file')
    local = arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local)) != (rule['module'],rule['interface']):
        raise ValueError('borrowed-vector callback provider disagrees with the original declaration')
    source = (root/rule['source']).resolve()
    text = source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):
        raise ValueError('borrowed-vector callbacks need a plain Fortran provider')
    parsed = tree if source == (root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules = [m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower() == rule['module']]
    if len(modules) != 1:
        raise ValueError('borrowed-vector callback provider must identify one module')
    borrowed_vector_callbacks.validate(dict(interface=rule['interface'],error_status=config['invalid_status']),
                                       modules[0],config['kind_name'])
    kind = config['kind_name']
    paired = 'fb_borrowed_real_vector'
    name = arg['name']
    adapter = 'fb_adapter_'+name
    generate.identifier(adapter)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)'],optional=False,
               _paired_procedure=paired)
    interfaces = {paired:[
        '    abstract interface', f'        function {paired}(x,first,second) result(values)',
        '            import '+kind, '            implicit none',
        '            real('+kind+'),intent(in) :: x(:) !! unrestricted input vector',
        '            real('+kind+'),intent(in) :: first !! first scalar parameter',
        '            real('+kind+'),intent(in) :: second !! second scalar parameter',
        '            real('+kind+'),allocatable :: values(:)',
        '        end function '+paired, '    end interface']}
    return dict(interfaces=interfaces,declarations=[],initialize=[],actual=adapter,adapters=[
        f'        recursive function {adapter}(fb_x,fb_first,fb_second) result(fb_result)',
        '            real('+kind+'),intent(in) :: fb_x(:) !! unrestricted input vector',
        '            real('+kind+'),intent(in) :: fb_first !! first scalar parameter',
        '            real('+kind+'),intent(in) :: fb_second !! second scalar parameter',
        '            real('+kind+'),allocatable :: fb_result(:)',
        '            allocate(fb_result(0))',
        '            if (fb_callback_failure/=0) return',
        f'            fb_result={name}(fb_x,fb_first,fb_second)',
        '        end function '+adapter])
