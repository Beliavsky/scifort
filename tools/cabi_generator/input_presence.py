# SPDX-License-Identifier: MIT
"""Local storage for presence-controlled native numeric input arrays."""


def local(entry,arg):
    name='cg_optional_'+arg
    return name if len(name)<=63 else 'cg_optional_input_'+str(list(entry['optional_arrays']).index(arg))


def declarations(entry):
    lines=[]
    for arg in entry.get('optional_arrays',{}):
        info=entry['metadata'][arg];bits=info.get('integer_bits')
        dtype=(f"{info['category']}(cg_kind)" if info['category']!='integer' else
               f'integer(c_int{bits}_t)' if bits else 'integer')
        # Retain the earlier real-only spelling to preserve existing artifacts.
        if info['category']=='real':dtype='real(c_double)'
        shape=','.join([':']*info['rank'])
        lines.append(f'        {dtype}, allocatable :: {local(entry,arg)}({shape})')
    return lines


def allocate(entry):
    lines=[]
    if entry.get('optional_arrays'):
        lines.append('        ! An unallocated allocatable actual makes an optional array dummy absent.')
    for arg,flag in entry.get('optional_arrays',{}).items():
        source='cg_complex_'+arg if entry['metadata'][arg]['category']=='complex' else arg
        statement=f'            allocate({local(entry,arg)}, source={source})'
        lines.append(f'        if ({flag} == 1_c_int) then')
        if len(statement)<=120:lines.append(statement)
        else:lines += [f'            allocate({local(entry,arg)}, source= &',f'                {source})']
        lines.append('        end if')
    return lines
