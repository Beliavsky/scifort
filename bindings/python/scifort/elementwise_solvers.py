# SPDX-License-Identifier: MIT
"""Flat native bracketing engines with shaped Python lane diagnostics."""
from dataclasses import dataclass
from functools import partial
from inspect import Signature, signature
from types import MappingProxyType
from typing import Mapping
import numpy as np
from ._runtime import Distribution


GROUPS=('elementwise_roots','elementwise_minimize')
POINTS=MappingProxyType({'bracket_root':'xl0','bracket_minimum':'xm0'})


@dataclass(frozen=True)
class BatchSolverResult:
    """Named native lane fields as independent, read-only arrays of one shape."""
    values: Mapping[str,np.ndarray]

    def __post_init__(self):
        values={name:np.array(value,copy=True,order='F') for name,value in self.values.items()}
        if not values or len({value.shape for value in values.values()})!=1:
            raise ValueError('Batch solver fields must have one common shape')
        for value in values.values():value.flags.writeable=False
        object.__setattr__(self,'values',MappingProxyType(values))

    def __getattr__(self,name):
        try:return object.__getattribute__(self,'values')[name]
        except KeyError:raise AttributeError(name) from None

    @property
    def shape(self):
        return next(iter(self.values.values())).shape

    def __dir__(self):
        return sorted(set(super().__dir__())|set(self.values))

    def __reduce__(self):
        return type(self),(dict(self.values),)


class ElementwiseSolvers:
    """Independent scalar callbacks on grids, retaining native trailing-axis broadcasting."""
    def __init__(self,api):
        self._methods={}
        for group in GROUPS:
            bridge=getattr(api,group)
            for name,spec in bridge._specs.items():
                if name not in POINTS or name in self._methods:
                    raise ValueError('Unreviewed or ambiguous elementwise solver: '+name)
                visible={'f',POINTS[name],*spec.get('optional_arrays',{}),
                         *spec.get('optional_scalars',{})}
                native=getattr(bridge,name)
                public=Signature([parameter for parameter in signature(native).parameters.values()
                                  if parameter.name in visible])
                self._methods[name]=(bridge,spec,public)

    @property
    def methods(self):
        return tuple(sorted(self._methods))

    def __dir__(self):
        return sorted(set(super().__dir__())|set(self._methods))

    def __getattr__(self,name):
        methods=self.__dict__.get('_methods',{})
        if name not in methods:raise AttributeError(name)
        method=partial(self.evaluate,name)
        method.__signature__=methods[name][2]
        method.__doc__='Evaluate native '+name+' independently and retain all lane diagnostics.'
        return method

    def evaluate(self,name,*args,**kwargs):
        """Raise on transport errors; native numerical failures remain in status arrays."""
        if not isinstance(name,str) or name not in self._methods:
            raise ValueError('Unknown elementwise solver: '+str(name))
        bridge,spec,public=self._methods[name]
        bound=public.bind(*args,**kwargs)
        inputs=dict(bound.arguments)
        initial=POINTS[name]

        def real_array(value,label):
            if np.ma.isMaskedArray(value):raise ValueError(label+' must not be masked')
            return Distribution._real_array(value,label)

        points=real_array(inputs[initial],initial)
        count=int(points.size)
        if count>np.iinfo(np.intc).max:
            raise ValueError('Problem count exceeds the supported C integer range')
        inputs[initial]=points.ravel(order='F')
        inputs['batch_shape']=np.asarray(points.shape,dtype=np.int64)
        for argument in spec.get('optional_arrays',{}):
            value=inputs.get(argument)
            shape=()
            if value is not None:
                value=real_array(value,argument)
                if value.ndim>15:raise ValueError(argument+' rank exceeds the native Fortran limit')
                shape=value.shape
                value=value.ravel(order='F')
            inputs[argument]=value
            inputs['shape_'+argument]=np.asarray(shape,dtype=np.int64)
        inputs.update({dimension:count for dimension in spec.get('output_dimensions',{})})
        result=getattr(bridge,name)(**inputs)
        if result.status!=0:
            raise ValueError(name+': invalid metadata or buffers (status '+str(result.status)+')')
        if result.outputs['used']!=count:
            raise ValueError(name+': native lane count does not match the input grid')
        values={('status' if field=='native_status' else field):array[:count].reshape(points.shape,order='F')
                for field,array in result.outputs.items() if field!='used'}
        success=values['success']
        if np.any((success!=0)&(success!=1)):
            raise ValueError(name+': invalid native logical encoding')
        values['success']=success.astype(bool)
        return BatchSolverResult(values)
