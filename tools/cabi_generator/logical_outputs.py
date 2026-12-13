# SPDX-License-Identifier: MIT
"""Reviewed native logical outputs transported through C integer values."""


def prepare(policy,native_args):
    mapping=policy.get('logical_outputs',{})
    if (not isinstance(mapping,dict) or ('logical_outputs' in policy and not mapping)
            or set(mapping)-set(native_args)):
        raise ValueError('logical_outputs must name native logical outputs')
    for arg,values in mapping.items():
        if (not isinstance(values,dict) or set(values)-{'publish_on_error'}!={'false','true'}
                or any(type(values[k]) is not int or not -2147483647<=values[k]<=2147483647
                       for k in ('false','true'))
                or values['false']==values['true']):
            raise ValueError('logical outputs need distinct C int false/true values')
        if ('publish_on_error' in values and
                (type(values['publish_on_error']) is not bool or arg in policy.get('optional_outputs',{}))):
            raise ValueError('publish_on_error must be boolean and applies to required/promoted logical outputs')
        if arg==policy['status_argument'] or arg in policy.get('logical_inputs',{}):
            raise ValueError('logical output conflicts with status or logical input policy')
        for key in ('optional_arrays','allocatable_outputs','state_codecs','opaque_handles',
                    'callbacks','required_optional_scalars','character_inputs','optional_scalars',
                    'integer_kinds'):
            if arg in policy.get(key,{}):
                raise ValueError('logical outputs cannot have conflicting native argument policies')
    return mapping


def local(entry,arg):
    return 'cg_logical_out_'+str(list(entry['policy']['logical_outputs']).index(arg))


def declarations(entry):
    lines=[]
    arrays=False
    for arg in entry['policy'].get('logical_outputs',{}):
        if arg in entry.get('optional_outputs',{}):continue
        rank=entry['metadata'][arg]['rank']
        if rank:
            arrays=True
            shape='('+','.join([':']*rank)+')'
            lines.append('        logical, allocatable :: '+local(entry,arg)+shape)
        else:lines.append('        logical :: '+local(entry,arg))
    if arrays:lines += ['        integer :: cg_logical_allocation_status']
    if any(entry['metadata'][a]['rank'] for a in entry['policy'].get('logical_outputs',{})):
        lines += ['        integer :: cg_logical_count']
    return lines


def encode(mapping,value):
    return f"merge({mapping['true']}_c_int,{mapping['false']}_c_int,{value})"


def publish(entry):
    # Required/promoted outputs default to the native failure metadata contract.
    lines=[]
    for arg,mapping in entry['policy'].get('logical_outputs',{}).items():
        if arg in entry.get('optional_outputs',{}):continue
        statement=f'        {arg}='+encode(mapping,local(entry,arg))
        if mapping.get('publish_on_error',True):lines.append(statement)
        else:
            lines += [f"        if ({entry['policy']['status_argument']} == 0_c_int) then",
                      '    '+statement,'        end if']
    return lines


def has_arrays(policy):
    mappings=policy.get('logical_outputs',{})
    shapes=policy.get('shapes',{})
    return (isinstance(mappings,dict) and isinstance(shapes,dict)
            and any(shapes.get(arg) for arg in mappings))


def allocate(entry):
    """Validate stage sizes before allocation, including presence-controlled arrays."""
    lines=[];policy=entry['policy'];status=policy['status_argument']
    for arg in policy.get('logical_outputs',{}):
        if not entry['metadata'][arg]['rank']:continue
        extents=policy['shapes'][arg]
        lines += ['        cg_logical_count=0',
                  '        if (all(['+','.join(extents)+'] > 0)) then',
                  '            cg_logical_count=1']
        for extent in extents:
            lines += [f'            if (cg_logical_count > huge(0)/{extent}) then',
                      f"                {status}={policy['invalid_status']}_c_int",
                      '                return','            end if',
                      f'            cg_logical_count=cg_logical_count*{extent}']
        lines += ['        end if']
        if arg in entry.get('optional_outputs',{}):continue
        shape='('+','.join(extents)+')'
        lines += [f'        allocate({local(entry,arg)}{shape},stat=cg_logical_allocation_status)',
                  '        if (cg_logical_allocation_status /= 0) then',
                  f"            {status}={policy['output_error_status']}_c_int",
                  '            return','        end if']
    return lines
