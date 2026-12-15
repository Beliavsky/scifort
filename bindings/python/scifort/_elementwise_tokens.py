# SPDX-License-Identifier: MIT
"""Python-owned values paired with generated opaque integer-identifier snapshots."""
import numpy as np


class TypedArgument:
    """An owned native shape/ID snapshot retaining its original Python values.

    Array storage is copied. Objects inside object arrays retain their identity;
    their mutable attributes are not deep-copied or frozen.
    """
    __slots__=('_owner','_values')

    def __init__(self,owner,values):
        self._owner=owner
        self._values=values

    @property
    def shape(self):return self._values.shape

    @property
    def values(self):return self._values.view()

    @property
    def closed(self):return self._owner.closed

    def close(self):self._owner.close()

    def __enter__(self):
        if self.closed:raise ValueError('Typed argument is closed')
        return self

    def __exit__(self,*args):self.close()

    def __copy__(self):raise TypeError('Typed arguments own native resources and cannot be copied')

    def __deepcopy__(self,memo):return self.__copy__()

    def __reduce__(self):raise TypeError('Typed arguments cannot be pickled')


def make_argument(bridge,values):
    if bridge is None:raise ValueError('This library does not expose typed argument ownership')
    if np.ma.isMaskedArray(values):raise ValueError('Typed arguments must not be masked')
    # Object dtype for ordinary Python input avoids coercing mixed values or large
    # integers to strings/floats. Existing NumPy arrays retain their exact dtype.
    source=np.array(values,copy=True,order='F',dtype=None if isinstance(values,np.ndarray) else object)
    if source.ndim>15:raise ValueError('Argument rank exceeds the native Fortran limit')
    if source.size>np.iinfo(np.intc).max:raise ValueError('Argument size exceeds the C integer range')
    source.flags.writeable=False
    created=bridge.token_argument_create()
    owner=created.outputs['handle']
    if created.status!=0 or owner is None:
        if owner is not None:owner.close()
        raise ValueError('Unable to allocate a typed argument snapshot')
    try:
        result=bridge.from_identifiers(tokens=np.arange(1,source.size+1,dtype=np.intc),
            token_shape=np.asarray(source.shape,dtype=np.int64),destination=owner)
        if result.status!=0:
            raise ValueError('Invalid typed argument shape (status '+str(result.status)+')')
    except BaseException:
        owner.close()
        raise
    return TypedArgument(owner,source)


def adapt_arguments(arguments,callback,*,indexed):
    if not isinstance(arguments,(list,tuple)):
        raise TypeError('arguments must be a list or tuple of typed snapshots')
    arguments=tuple(arguments)
    if any(not isinstance(arg,TypedArgument) for arg in arguments):
        raise TypeError('arguments must contain typed snapshots')
    if any(arg.closed for arg in arguments):raise ValueError('Typed argument is closed')
    if not callable(callback):raise TypeError('Objective must be callable')
    values=tuple(arg._values.ravel(order='F') for arg in arguments)
    def invoke(x,identifiers):
        if identifiers.shape!=(len(values),x.size):
            raise ValueError('Invalid native typed argument dimensions')
        offsets=np.array(identifiers,dtype=np.intp,copy=True)-1
        for i,source in enumerate(values):
            if np.any(offsets[i]<0) or np.any(offsets[i]>=source.size):
                raise ValueError('Invalid native typed argument offset')
        if indexed:
            offsets.flags.writeable=False
            return callback(x,values,offsets)
        packed=tuple(np.take(source,offsets[i]) for i,source in enumerate(values))
        for item in packed:item.flags.writeable=False
        return callback(x,packed)
    return [arg._owner for arg in arguments],invoke
