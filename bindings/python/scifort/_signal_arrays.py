# SPDX-License-Identifier: MIT
"""Python dtype and axis conventions for native signal array interfaces."""
import numpy as np


def numeric(value,name,maximum_rank=15):
    array=np.asarray(value)
    if not 1<=array.ndim<=maximum_rank:
        raise ValueError(name+' must have rank 1 through '+str(maximum_rank))
    if array.dtype.kind not in 'biufc':raise TypeError(name+' must be numeric')
    return array.astype(np.complex128 if array.dtype.kind=='c' else np.float64,copy=False)


def axis(value,rank,name='axis'):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
        raise TypeError(name+' must be an integer')
    resolved=int(value)
    if resolved<0:resolved+=rank
    if not 0<=resolved<rank:raise ValueError(name+' is out of range')
    return resolved
