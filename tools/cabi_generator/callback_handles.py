# SPDX-License-Identifier: MIT
"""Stage newly owned callback results and release them on C callback failure."""


def outputs(entry):
    if not entry.get('callbacks'):
        return []
    return [arg for arg in entry.get('opaque_handles', {})
            if entry['metadata'][arg]['intent'] == 'out']


def declarations(entry, has_fill):
    names = outputs(entry)
    lines = [f'        type(c_ptr) :: cg_owned_{arg}' for arg in names]
    if names and has_fill:
        lines.append('        integer(c_int) :: cg_cleanup_status')
    return lines


def initialize(entry):
    return [f'        cg_owned_{arg}=c_null_ptr' for arg in outputs(entry)]


def cleanup(entry):
    lines = []
    for arg in outputs(entry):
        release = entry['opaque_handles'][arg]['release_symbol']
        lines += [f'            if (c_associated(cg_owned_{arg})) then',
                  f'                call {release}(cg_owned_{arg},cg_cleanup_status)',
                  '            end if']
    return lines


def publish(entry):
    return [f'        {arg}=cg_owned_{arg}' for arg in outputs(entry)]
