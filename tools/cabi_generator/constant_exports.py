# SPDX-License-Identifier: MIT
"""Read public scalar PARAMETER declarations; export their compiled native values."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import generation_cache


def prepare(config,api,identifier,source):
    policies=config.get('constants',{})
    if not isinstance(policies,dict):raise ValueError('constants must be an object')
    if not policies:return []
    tree=generation_cache.parse_source(source)
    module=next(m for m in walk(tree,F.Module) if str(m.content[0].items[1]).lower()==config['module'])
    spec=next((n for n in module.content if isinstance(n,F.Specification_Part)),None)
    declared={}
    for statement in spec.content if spec else ():
        if isinstance(statement,F.Type_Declaration_Stmt):
            dtype,attrs,entities=statement.items
            for entity in entities.items:
                declared[str(entity.items[0]).lower()]=(dtype,{str(a).lower() for a in attrs.items} if attrs else set(),entity)
    entries=[]
    for name,policy in sorted(policies.items()):
        identifier(name)
        if (not isinstance(policy,dict) or set(policy)-{'logical_values'}!={'symbol','description'}):
            raise ValueError('constant exports require symbol and description')
        identifier(policy['symbol'])
        description=policy['description']
        if (not isinstance(description,str) or not description.strip()
                or any(ord(c)<32 or ord(c)>126 for c in description) or '*/' in description):
            raise ValueError('constant description must be one printable ASCII line')
        if name not in api or api[name] is not None or name not in declared:
            raise ValueError('constant exports require a public locally declared PARAMETER')
        dtype,attrs,entity=declared[name]
        if ('parameter' not in attrs or attrs-{'parameter','public','private'}
                or any(entity.items[1:3]) or entity.items[3] is None):
            raise ValueError('constant exports require explicit scalar PARAMETER declarations')
        text=str(dtype).lower().replace(' ','');kind=config['kind_name']
        if text=='integer':category='integer'
        elif text=='logical':category='integer'
        elif text in (f'real({kind})',f'real(kind={kind})'):category='real'
        elif text in (f'complex({kind})',f'complex(kind={kind})'):category='complex'
        else:raise ValueError('constant type must be default integer/logical or configured real/complex kind')
        mapping=policy.get('logical_values')
        if text=='logical':
            if (not isinstance(mapping,dict) or set(mapping)!={'false','true'}
                    or any(type(v) is not int or not -2147483647<=v<=2147483647 for v in mapping.values())
                    or mapping['false']==mapping['true']):
                raise ValueError('logical constants need distinct C int logical_values')
        elif 'logical_values' in policy:raise ValueError('logical_values requires a logical constant')
        emitted=dict(symbol=policy['symbol'],description=description,dimensions=[],shapes={},
            status_argument='status',invalid_status=9,scalar_only=True,
            argument_docs=dict(value='compiled native parameter value',status='zero on success'))
        if mapping:emitted['logical_outputs']={'value':mapping}
        entries.append(dict(name=name,policy=emitted,args=['value','status'],dimensions={},
            metadata=dict(value=dict(category=category,intent='out',rank=0)),documentation_review=[],
            result_argument='value',native_constant=True,native_constant_type=text,
            shape_contract=dict(definitions={},minimums={},conditions=[])))
    return entries


def emit(entry,index,config):
    symbol=entry['policy']['symbol'];category=entry['metadata']['value']['category']
    native=f'cg_native_{index}';logical=entry['policy'].get('logical_outputs',{}).get('value')
    dtype='integer(c_int)' if category=='integer' else 'real(c_double)'
    shape='(2)' if category=='complex' else ''
    lines=[f'    recursive pure subroutine {symbol}(value,status) &',f'        bind(c,name="{symbol}")',
        '        !! '+entry['policy']['description'],
        f'        {dtype}, intent(out) :: value{shape} !! compiled native parameter value',
        '        integer(c_int), intent(out) :: status !! zero on success']
    if not logical:
        ckind='c_int' if category=='integer' else 'c_double'
        lines += ['        integer, parameter :: cg_constant_kind_check= &',
                  f'            1/merge(1,0,kind({native})=={ckind})']
    if logical:
        lines += [f"        value=merge({logical['true']}_c_int,{logical['false']}_c_int,{native})"]
    elif category=='complex':lines += [f'        value(1)=real({native},c_double)',f'        value(2)=aimag({native})']
    else:lines += [f'        value={native}']
    lines += ['        status=0_c_int',f'    end subroutine {symbol}','']
    header=['/* '+entry['policy']['description'],
        ' * Read a compiled native scalar PARAMETER; no initializer is evaluated by the generator.',
        ' * Value/status pointers must be valid, non-NULL and nonoverlapping; status is always 0.']
    if category=='complex':header+=[' * The value buffer contains real then imaginary double components.']
    if logical:header += [f" * Logical result: false={logical['false']}, true={logical['true']}."]
    header += [' */',f"void {symbol}({'int' if category=='integer' else 'double'} *value, int *status);",'']
    record=dict(procedure=entry['name'],state='generated',arguments=['value','status'],symbols=[symbol],
        native_constant=True,native_constant_type=entry['native_constant_type'],result_argument='value',
        optional_promoted_to_required=[])
    if logical:record['logical_outputs']={'value':logical}
    return lines,header,record
