# SPDX-License-Identifier: MIT
"""Keep optional callback interfaces explicit across internal-procedure scopes."""
import generate


def prepare(name, paired, native, adapter, optional):
    """Return call target, native actual, local declarations and initialization."""
    if not optional:
        return name, adapter, [], []
    callback='fb_callback_'+name
    actual='fb_proc_'+name
    for symbol in (callback, actual):generate.identifier(symbol)
    # Gfortran 16 can lose an optional dummy's interface in an internal
    # procedure. Capture it in a typed local pointer, never a saved variable.
    declarations=['        procedure('+native+'), pointer :: '+actual,
                  '        procedure('+paired+'), pointer :: '+callback]
    initialize=['        nullify('+actual+')','        nullify('+callback+')',
                '        if (present('+name+')) then',
                '            '+callback+' => '+name,
                '            '+actual+' => '+adapter,'        end if']
    return callback, actual, declarations, initialize
