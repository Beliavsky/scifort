# SPDX-License-Identifier: MIT
"""Portable complex scalar transport through caller-owned double pairs."""


def arguments(entry):
    return [a for a in entry['args'] if entry['metadata'].get(a,{}).get('category')=='complex'
            and not entry['metadata'][a]['rank']]


def local(entry,arg):
    return 'cg_complex_scalar_'+str(entry['args'].index(arg))


def declarations(entry):
    return [f'        complex(cg_kind) :: {local(entry,arg)}' for arg in arguments(entry)
            if arg not in entry.get('optional_outputs',{})]


def decode(entry):
    lines=[]
    for arg in arguments(entry):
        if entry['metadata'][arg]['intent']!='in':continue
        flag=entry.get('optional_scalars',{}).get(arg)
        if flag:lines.append(f'        if ({flag} == 1_c_int) then')
        lines += [f'        {local(entry,arg)}=cmplx( &',
                  f'            {arg}(1), &',f'            {arg}(2), kind=cg_kind)']
        if flag:lines.append('        end if')
    return lines


def publish(entry):
    outputs=[a for a in arguments(entry) if entry['metadata'][a]['intent']=='out'
             and a not in entry.get('optional_outputs',{})]
    if not outputs:return []
    lines=[f"        if ({entry['policy']['status_argument']} == 0_c_int) then"]
    for arg in outputs:
        lines += [f'            {arg}(1)=real({local(entry,arg)},c_double)',
                  f'            {arg}(2)=aimag({local(entry,arg)})']
    return lines+['        end if']
