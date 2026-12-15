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
REFINEMENT_GROUPS=('elementwise_root_refinement','elementwise_minimum_refinement')
VECTORIZED_GROUPS=('elementwise_vectorized_roots','elementwise_vectorized_minimize')
ARGUMENT_GROUPS=('elementwise_argument_roots','elementwise_argument_minimize')
TOKEN_GROUPS=('elementwise_typed_roots','elementwise_typed_minimize',
              'elementwise_indexed_roots','elementwise_indexed_minimize')
REFINEMENT_FIELDS=MappingProxyType({
    'find_root':('x','f_x','xl','xr','fl','fr'),
    'find_minimum':('x','f_x','xl','xm','xr','fl','fm','fr'),
    'find_root_vectorized':('x','f_x','xl','xr','fl','fr'),
    'find_minimum_vectorized':('x','f_x','xl','xm','xr','fl','fm','fr'),
    'find_root_arguments':('x','f_x','xl','xr','fl','fr'),
    'find_minimum_arguments':('x','f_x','xl','xm','xr','fl','fm','fr')})
REFINEMENT_FIELDS=MappingProxyType({**REFINEMENT_FIELDS,**{
    method+'_'+mode:REFINEMENT_FIELDS[method]
    for method in ('find_root','find_minimum') for mode in ('typed','indexed')}})
POINTS=MappingProxyType({'bracket_root':'xl0','bracket_minimum':'xm0',
                         'find_root':'bracket','find_minimum':'bracket',
                         'find_root_vectorized':'bracket','find_minimum_vectorized':'bracket',
                         'bracket_root_vectorized':'xl0','bracket_minimum_vectorized':'xm0',
                         'find_root_arguments':'bracket','find_minimum_arguments':'bracket',
                         'bracket_root_arguments':'xl0','bracket_minimum_arguments':'xm0'})
POINTS=MappingProxyType({**POINTS,**{method+'_'+mode:initial
    for method,initial in (('find_root','bracket'),('find_minimum','bracket'),
                           ('bracket_root','xl0'),('bracket_minimum','xm0'))
    for mode in ('typed','indexed')}})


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
        self._argument_owner=getattr(api,'elementwise_arguments',None)
        self._token_owner=getattr(api,'elementwise_tokens',None)
        for group in (*GROUPS,*REFINEMENT_GROUPS,*VECTORIZED_GROUPS,*ARGUMENT_GROUPS,*TOKEN_GROUPS):
            bridge=getattr(api,group) if group in GROUPS else getattr(api,group,None)
            if bridge is None:continue
            for name,spec in bridge._specs.items():
                if name not in POINTS or name in self._methods:
                    raise ValueError('Unreviewed or ambiguous elementwise solver: '+name)
                visible={'f','arguments',POINTS[name],*spec.get('callbacks',{}),*spec.get('optional_arrays',{}),
                         *spec.get('optional_scalars',{})}
                native=getattr(bridge,name)
                public=Signature([parameter.replace(default=None) if parameter.name=='callback'
                                  or parameter.name=='f_args' and group not in ARGUMENT_GROUPS else parameter
                                  for parameter in signature(native).parameters.values()
                                  if parameter.name in visible])
                if group in (*VECTORIZED_GROUPS,*ARGUMENT_GROUPS,*TOKEN_GROUPS):
                    parameters=list(public.parameters.values())
                    by_name={parameter.name:parameter for parameter in parameters}
                    if group in TOKEN_GROUPS:
                        objective='f_indexed' if name.endswith('_indexed') else 'f_typed'
                        positional=(objective,POINTS[name],'arguments')
                    else:
                        positional=(('f_args',POINTS[name],'arguments') if group in ARGUMENT_GROUPS
                                    else ('f',POINTS[name]))
                    leading=[by_name[arg].replace(kind=by_name[arg].POSITIONAL_OR_KEYWORD,
                        default=by_name[arg].empty) for arg in positional]
                    trailing=[parameter.replace(kind=parameter.KEYWORD_ONLY) for parameter in parameters
                              if parameter.name not in positional]
                    public=Signature([*leading,*trailing])
                self._methods[name]=(bridge,spec,public)

    def argument(self,values):
        """Copy one real scalar/array parameter into an explicitly owned snapshot."""
        if self._argument_owner is None:
            raise ValueError('This library does not expose elementwise argument ownership')
        if np.ma.isMaskedArray(values):raise ValueError('values must not be masked')
        values=Distribution._real_array(values,'values')
        if values.ndim>15:raise ValueError('Argument rank exceeds the native Fortran limit')
        created=self._argument_owner.real_argument_create()
        handle=created.outputs['handle']
        if created.status!=0 or handle is None:
            if handle is not None:handle.close()
            raise ValueError('Unable to allocate an elementwise argument snapshot')
        try:
            result=self._argument_owner.from_values(values=values.ravel(order='F'),
                values_shape=np.asarray(values.shape,dtype=np.int64),destination=handle)
            if result.status!=0:
                raise ValueError('Invalid elementwise argument snapshot (status '+str(result.status)+')')
        except BaseException:
            handle.close()
            raise
        return handle

    def typed_argument(self,values):
        """Retain exact Python/NumPy values with an owned native shape/ID snapshot."""
        from ._elementwise_tokens import make_argument
        return make_argument(self._token_owner,values)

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
        if name.endswith(('_typed','_indexed')):
            from ._elementwise_tokens import adapt_arguments
            indexed=name.endswith('_indexed')
            objective='f_indexed' if indexed else 'f_typed'
            inputs['arguments'],inputs[objective]=adapt_arguments(
                inputs['arguments'],inputs[objective],indexed=indexed)
        initial=POINTS[name]

        def real_array(value,label):
            if np.ma.isMaskedArray(value):raise ValueError(label+' must not be masked')
            return Distribution._real_array(value,label)

        points=real_array(inputs[initial],initial)
        grid_shape=points.shape
        if name in REFINEMENT_FIELDS:
            width=2 if name.startswith('find_root') else 3
            if points.ndim<1 or points.shape[0]!=width:
                raise ValueError('bracket must have '+str(width)+' points along its first axis')
            grid_shape=points.shape[1:]
        count=int(np.prod(grid_shape,dtype=object))
        if count>np.iinfo(np.intc).max:
            raise ValueError('Problem count exceeds the supported C integer range')
        inputs[initial]=(points.reshape((points.shape[0],count),order='F')
                         if name in REFINEMENT_FIELDS else points.ravel(order='F'))
        inputs['batch_shape']=np.asarray(grid_shape,dtype=np.int64)
        if name in REFINEMENT_FIELDS:
            callback=inputs.get('callback')
            if callback is not None:
                if not callable(callback):raise TypeError('callback must be callable or None')
                from .optimize import SolverResult
                def observe(reals,integers):
                    if integers[3] not in (0,1):raise ValueError('Invalid native success flag')
                    values={field:float(value) for field,value in zip(REFINEMENT_FIELDS[name],reals)}
                    values.update(nit=int(integers[0]),nfev=int(integers[1]),success=bool(integers[3]))
                    stop=callback(SolverResult(int(integers[2]),values))
                    if not isinstance(stop,(bool,np.bool_)):
                        raise TypeError('callback must return a Boolean stop request')
                    return np.array([float(stop)])
                inputs['callback']=observe
            else:inputs['callback']=None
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
        values={('status' if field=='native_status' else field):array[:count].reshape(grid_shape,order='F')
                for field,array in result.outputs.items() if field!='used'}
        success=values['success']
        if np.any((success!=0)&(success!=1)):
            raise ValueError(name+': invalid native logical encoding')
        values['success']=success.astype(bool)
        return BatchSolverResult(values)
