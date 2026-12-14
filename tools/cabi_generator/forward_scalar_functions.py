# SPDX-License-Identifier: MIT
"""Forward reviewed synchronous scalar-real functions with explicit interfaces."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import generate
import generation_cache
import scalar_callbacks
import forward_callback_capture


def prepare(rule, arg, tree, imports, config, root):
    required = {'source', 'module', 'interface', 'category', 'rank', 'lifetime', 'mode'}
    if (set(rule) != required or rule['mode'] != 'scalar_function'
            or rule['category'] != 'real' or type(rule['rank']) is not int or rule['rank'] != 0
            or rule['lifetime'] != 'call' or not arg.get('_procedure')
            or set(arg['attributes']) - {'optional'}):
        raise ValueError('scalar-function forwarding requires a synchronous scalar-real callback')
    if not isinstance(rule['source'], str) or not rule['source']:
        raise ValueError('scalar callback source must name a plain Fortran source')
    for key in ('module', 'interface'):
        generate.identifier(rule[key])
    local = arg['type'][len('procedure('):-1]
    if imports.get(local, (config['native_module'], local)) != (rule['module'], rule['interface']):
        raise ValueError('scalar callback policy disagrees with the native interface/import')
    source = (root/rule['source']).resolve()
    text = source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):
        raise ValueError('scalar callback source needs tracked plain Fortran')
    if source == (root/config['source']).resolve():
        parsed = tree
    else:
        parsed, _ = audit_parser.parse(text)
    providers = [m for m in walk(parsed, F.Module)
                 if str(m.content[0].items[1]).lower() == rule['module']]
    if len(providers) != 1:
        raise ValueError('scalar callback source must contain the reviewed module')
    scalar_callbacks.validate(dict(interface=rule['interface'], signature='real_to_real'),
                              providers[0], config['kind_name'])
    kind = config['kind_name']
    interface = 'fb_scalar_real_function'
    interfaces = {interface: [
        '    abstract interface',
        '        function '+interface+'(x) result(value)',
        '            import '+kind, '            implicit none',
        '            real('+kind+'), intent(in) :: x !! scalar evaluation point',
        '            real('+kind+') :: value !! scalar callback value',
        '        end function '+interface, '    end interface']}
    optional = arg['optional']
    arg.update(type='procedure('+interface+')', _paired_procedure=interface)
    adapter = generate.identifier('fb_adapter_'+arg['name'])
    callback, actual, declarations, initialize = forward_callback_capture.prepare(
        arg['name'], interface, interface, adapter, optional)
    adapters = [
        '        recursive function '+adapter+'(x) result(value)',
        '            real('+kind+'), intent(in) :: x !! scalar evaluation point',
        '            real('+kind+') :: value !! scalar callback value',
        '            value=0',
        '            if (fb_callback_failure/=0) return',
        '            value='+callback+'(x)',
        '        end function '+adapter]
    return dict(interfaces=interfaces, adapters=adapters, declarations=declarations,
                initialize=initialize, actual=actual)
