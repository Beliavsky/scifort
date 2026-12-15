# SPDX-License-Identifier: MIT
"""Reusable runtime for generated scalar/elemental binary64 C interfaces."""
from __future__ import annotations

import ctypes as C
from contextlib import ExitStack, contextmanager
from collections.abc import Mapping
from typing import NamedTuple
import os
from pathlib import Path
from threading import RLock

import numpy as np


class OwnedHandle:
    """Own one native object and keep its library loaded until destruction."""
    def __init__(self, library, pointer, policy):
        self._library, self._pointer = library, pointer
        self._policy, self._lock = policy, RLock()
        self._release = getattr(library, policy['release_symbol'])
        self._release.argtypes = [C.POINTER(C.c_void_p), C.POINTER(C.c_int)]
        self._release.restype = None

    @property
    def closed(self):
        with self._lock:
            return not bool(self._pointer.value)

    def close(self):
        with self._lock:
            if self._pointer.value:
                status = C.c_int(-1)
                self._release(C.byref(self._pointer), C.byref(status))
                if status.value or self._pointer.value:
                    raise RuntimeError(f'native object destruction failed: status {status.value}')

    def __copy__(self):
        raise TypeError('native object ownership cannot be copied')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('native objects cannot be pickled')

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass  # Explicit close reports errors; finalizers must not raise.


class Distribution:
    """Own typed ctypes functions; input/output arrays remain alive during calls."""
    _specs = {}

    def __init__(self, library):
        self._library = library
        self._functions = {}
        for name, spec in self._specs.items():
            scalar = getattr(library, spec['scalar'])
            scalar.argtypes = [C.c_double] * len(spec['arguments'])
            scalar.restype = C.c_double
            bulk = getattr(library, spec['bulk'])
            bulk.argtypes = [C.c_size_t, *[C.c_void_p if a == spec['array'] else C.c_double
                                         for a in spec['arguments']],
                             C.c_void_p, C.POINTER(C.c_int)]
            bulk.restype = None
            self._functions[name] = (scalar, bulk)
            if spec.get('elementwise'):
                elementwise = getattr(library, spec['elementwise'])
                elementwise.argtypes = [C.c_size_t, *[C.c_void_p]*len(spec['arguments']),
                                        C.c_void_p, C.POINTER(C.c_int)]
                elementwise.restype = None
                self._functions[name] += (elementwise,)

    @staticmethod
    def _real_array(value, label):
        array = np.asarray(value)
        if array.dtype.kind not in 'biuf':
            raise TypeError(f'{label} must contain real numbers')
        return array

    def _evaluate(self, name, value, parameters, out):
        spec = self._specs[name]
        parameter_arrays = [self._real_array(p, label)
                            for label, p in zip(spec['parameters'], parameters)]
        if any(a.ndim for a in parameter_arrays):
            if not spec.get('elementwise'):
                raise TypeError('parameters must be scalar; broadcasting is not supported for this family')
            return self._broadcast(name, value, parameter_arrays, out)
        params = [float(a) for a in parameter_arrays]
        original = self._real_array(value, spec['array'])
        scalar, bulk = self._functions[name][:2]
        if original.ndim == 0:
            if out is not None:
                raise ValueError('out is supported only for array inputs')
            values = dict(zip(spec['parameters'], params), **{spec['array']: float(original)})
            return scalar(*(values[a] for a in spec['arguments']))
        # Require alignment as well as contiguity; arbitrary ndarray views can be unaligned.
        inputs = np.require(original, dtype=np.float64, requirements=['C', 'A'])
        if out is None:
            output = np.empty(inputs.shape, dtype=np.float64)
        else:
            if not isinstance(out, np.ndarray) or out.dtype != np.dtype(np.float64):
                raise TypeError('out must be a native-endian float64 ndarray')
            if (out.shape != inputs.shape or not out.flags.c_contiguous
                    or not out.flags.aligned or not out.flags.writeable):
                raise ValueError('out must match input shape and be contiguous, aligned and writable')
            if any(np.may_share_memory(a, out) for a in [original, *parameter_arrays]):
                raise ValueError('input and out must not overlap')
            output = out
        # Empty ndarray pointers need not be non-NULL; provide valid disjoint scratch buffers.
        xbuffer = inputs if inputs.size else np.empty(1, dtype=np.float64)
        ybuffer = output if output.size else np.empty(1, dtype=np.float64)
        values = dict(zip(spec['parameters'], params),
                      **{spec['array']: xbuffer.ctypes.data_as(C.c_void_p)})
        status = C.c_int(-1)
        bulk(inputs.size, *(values[a] for a in spec['arguments']),
             ybuffer.ctypes.data_as(C.c_void_p), C.byref(status))
        if status.value == 1:
            raise ValueError('C ABI rejected the length or uniform parameters')
        if status.value:
            raise RuntimeError(f'C ABI returned unexpected status {status.value}')
        return output

    def _broadcast(self, name, value, parameters, out):
        """Broadcast in Python; C receives only equally sized contiguous arrays."""
        spec = self._specs[name]
        originals = dict(zip(spec['parameters'], parameters),
                         **{spec['array']: self._real_array(value, spec['array'])})
        ordered = [originals[a] for a in spec['arguments']]
        arrays = np.broadcast_arrays(*ordered)
        shape = arrays[0].shape
        if out is None:
            output = np.empty(shape, dtype=np.float64)
        else:
            if not isinstance(out, np.ndarray) or out.dtype != np.dtype(np.float64):
                raise TypeError('out must be a native-endian float64 ndarray')
            if (out.shape != shape or not out.flags.c_contiguous
                    or not out.flags.aligned or not out.flags.writeable):
                raise ValueError('out must match broadcast shape and be contiguous, aligned and writable')
            if any(np.may_share_memory(a, out) for a in ordered):
                raise ValueError('input and out must not overlap')
            output = out
        buffers = [np.require(a, dtype=np.float64, requirements=['C', 'A'])
                   if a.size else np.empty(1, dtype=np.float64) for a in arrays]
        ybuffer = output if output.size else np.empty(1, dtype=np.float64)
        status = C.c_int(-1)
        self._functions[name][2](output.size,
                                *(a.ctypes.data_as(C.c_void_p) for a in buffers),
                                ybuffer.ctypes.data_as(C.c_void_p), C.byref(status))
        if status.value == 1:
            raise ValueError('C ABI rejected the length')
        if status.value:
            raise RuntimeError(f'C ABI returned unexpected status {status.value}')
        return output


class ArrayResult(NamedTuple):
    """Native or synthetic call status and named outputs; numerical NaNs are retained."""
    status: int
    outputs: dict


class StateBuffer:
    """Library-bound, caller-owned serialized int64 state for reviewed codecs."""
    def __init__(self, library, values):
        array = np.asarray(values)
        if array.ndim != 1 or array.dtype.kind not in 'iu':
            raise TypeError('serialized state must be a rank-one integer array')
        if array.size and (int(array.min()) < -(2**63) or int(array.max()) > 2**63-1):
            raise ValueError('serialized state components must fit signed int64')
        self._library = library
        self._state = np.array(array, dtype=np.int64, copy=True)
        self._lock = RLock()
        self._active = False

    @contextmanager
    def _using(self):
        """Reject overlapping native calls, including callback reentry, without deadlock."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError('state is already in use by another native call')
        try:
            if self._active:
                raise RuntimeError('state cannot be reused during an active native call')
            self._active = True
            try:
                yield
            finally:
                self._active = False
        finally:
            self._lock.release()

    @property
    def state(self):
        """Return an independent snapshot; mutations do not change the live stream."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError('state is already in use by another native call')
        try:
            return self._state.copy()
        finally:
            self._lock.release()


class _OperatorLease:
    """Serialize operator uses and wait for in-flight work before expiring the context."""
    def __init__(self):
        self.lock=RLock()
        self.active=True

    def close(self):
        with self.lock:
            self.active=False


class BorrowedOperator:
    """A call-scoped square real operator returning (read-only values, numerical success)."""
    def __init__(self,function,context,extent,lease,frame):
        self._function=function
        self._context=context
        self._extent=extent
        self._lease=lease
        self._frame=frame

    def __call__(self,value):
        with self._lease.lock:
            if not self._lease.active:
                raise RuntimeError('borrowed operator has expired after its callback returned')
            if self._frame.error is not None:
                raise self._frame.error
            if np.ma.isMaskedArray(value):
                raise TypeError('operator input cannot be a masked array')
            array=np.asarray(value)
            if array.shape!=(self._extent,) or array.dtype.kind not in 'biuf':
                raise ValueError('operator input must be a real vector matching its borrowed extent')
            inputs=np.array(array,dtype=np.float64,copy=True)
            input_buffer=inputs if inputs.size else np.empty(1,dtype=np.float64)
            output=np.empty(max(1,self._extent),dtype=np.float64)
            outcome=C.c_int(-1)
            status=self._function(self._extent,input_buffer.ctypes.data_as(C.POINTER(C.c_double)),
                self._extent,output.ctypes.data_as(C.POINTER(C.c_double)),C.byref(outcome),self._context)
            if self._frame.error is not None:
                raise self._frame.error
            if status:
                raise RuntimeError('borrowed operator returned transport status '+str(status))
            if outcome.value not in (0,1):
                raise ValueError('borrowed operator returned an invalid logical outcome')
            result=output[:self._extent].copy()
            result.flags.writeable=False
            return result,bool(outcome.value)


class CallbackFrame:
    """Own synchronous ctypes callbacks and defer exceptions until Fortran returns."""
    _signature = C.CFUNCTYPE(C.c_double, C.c_int, C.POINTER(C.c_double), C.c_void_p)
    _two_signature = C.CFUNCTYPE(C.c_double, C.c_int, C.POINTER(C.c_double),
                                C.c_int, C.POINTER(C.c_double), C.c_void_p)
    _fill_signature = C.CFUNCTYPE(C.c_int, C.c_int, C.POINTER(C.c_int64),
                                 C.POINTER(C.c_double), C.c_void_p)
    _scalar_signature = C.CFUNCTYPE(C.c_double, C.c_double, C.c_void_p)
    _scalar_vector_signature = C.CFUNCTYPE(C.c_double, C.c_double, C.c_int,
                                         C.POINTER(C.c_double), C.c_void_p)

    _multi_scalar_signatures = {
        n:C.CFUNCTYPE(C.c_double,*([C.c_double]*n),C.c_void_p) for n in (2,3)}
    _predicate_signatures = {
        n:C.CFUNCTYPE(C.c_int,*([C.c_double]*(2*n)),C.c_void_p) for n in (1,2)}
    _complex_result_signatures = {
        integer:C.CFUNCTYPE(C.c_int,C.c_double,C.c_double,*([C.c_int] if integer else []),
                            C.POINTER(C.c_double),C.POINTER(C.c_double),C.c_void_p)
        for integer in (False,True)}
    _pair_output_signature = C.CFUNCTYPE(C.c_int,C.c_int,C.c_int,C.POINTER(C.c_double),
                                       C.POINTER(C.c_double),C.POINTER(C.c_double),C.c_void_p)
    _vector_vector_signature = C.CFUNCTYPE(C.c_int, C.c_int, C.POINTER(C.c_double),
                                          C.c_int, C.POINTER(C.c_double), C.c_void_p)
    _vector_output_signature = C.CFUNCTYPE(C.c_int, C.c_double, C.c_int,
                                          C.POINTER(C.c_double), C.c_void_p)
    _scalar_array_signatures = {
        (ir,orr): C.CFUNCTYPE(C.c_int,C.c_double,*([C.c_int]*ir),C.POINTER(C.c_double),
                             *([C.c_int]*orr),C.POINTER(C.c_double),C.c_void_p)
        for ir in (1,2) for orr in (1,2)}
    _owned_output_signatures = {
        ir:C.CFUNCTYPE(C.c_int,C.c_double,*([C.c_int]*ir),C.POINTER(C.c_double),
                      C.POINTER(C.c_void_p),C.c_void_p) for ir in (1,2)}
    _borrowed_vector_signature = C.CFUNCTYPE(
        C.c_int,C.c_int,C.POINTER(C.c_double),C.c_double,C.c_double,
        C.POINTER(C.c_int),C.POINTER(C.c_void_p),C.c_void_p)
    _operator_signature=C.CFUNCTYPE(C.c_int,C.c_int,C.POINTER(C.c_double),C.c_int,
                                    C.POINTER(C.c_double),C.POINTER(C.c_int),C.c_void_p)
    _nested_solver_signature=C.CFUNCTYPE(C.c_int,_operator_signature,C.c_void_p,
        _operator_signature,C.c_void_p,C.c_int,C.POINTER(C.c_double),C.c_double,C.c_int,
        C.c_int,C.POINTER(C.c_double),C.POINTER(C.c_int),C.c_void_p)

    def __init__(self, library=None):
        self.functions = []
        self.error = None
        self.library = library
        self.borrowed_results = []

    def wrap(self, function, name, signature='real_vector_to_real', state_length=None, arity=None,
             input_rank=None, output_rank=None, result_handle=None, arguments=None):
        if not callable(function):
            raise TypeError(f'{name} must be callable')
        if signature == 'real_vector_and_two_reals_to_allocated_vector':
            return self._wrap_borrowed_vector(function,name)
        if signature in ('complex_to_complex','complex_and_integer_to_complex'):
            return self._wrap_complex_result(function,name,signature=='complex_and_integer_to_complex')
        if signature in ('complex_to_logical','two_complex_to_logical'):
            return self._wrap_predicate(function,name,1 if signature=='complex_to_logical' else 2)
        if signature=='arrays_to_arrays':
            return self._wrap_multi_array(function,name,arguments)
        if signature=='two_operators_and_vector_to_vector':
            return self._wrap_nested_solver(function,name)
        if signature in ('real_and_array_to_owned_handle','real_and_complex_array_to_owned_handle'):
            return self._wrap_owned_output(function,name,input_rank,
                signature=='real_and_complex_array_to_owned_handle',result_handle)
        array_types = {
            'real_and_array_to_real_array': (False,False),
            'real_and_array_to_complex_array': (False,True),
            'real_and_complex_array_to_real_array': (True,False),
            'real_and_complex_array_to_complex_array': (True,True),
        }
        if signature in array_types:
            return self._wrap_scalar_array(function,name,input_rank,output_rank,*array_types[signature])
        if signature in ('reals_to_real','pure_reals_to_real'):
            return self._wrap_reals(function,name,arity)
        if signature == 'integer_and_vector_to_real_pair':
            return self._wrap_pair(function,name)
        if signature == 'real_vector_to_real_vector':
            return self._wrap_vector_output(function,name,vector_input=True)
        if signature == 'real_to_real_vector':
            return self._wrap_vector_output(function,name)
        if signature == 'state_to_real_vector':
            return self._wrap_fill(function, name, state_length)
        if signature == 'real_to_real':
            return self._wrap_scalar(function, name)
        if signature == 'real_and_vector_to_real':
            return self._wrap_scalar(function, name, with_vector=True)

        vector_count = 1 if signature in ('real_vector_to_real','real_vector_to_real_impure') else 2

        def invoke(*arguments):
            if self.error is not None:
                return float('nan')
            try:
                vectors = []
                for index in range(vector_count):
                    count, pointer = arguments[2*index:2*index+2]
                    if count < 0 or count and not pointer:
                        raise ValueError('native callback supplied an invalid vector')
                    # Callbacks may retain arguments: never expose native scratch storage.
                    vector = (np.ctypeslib.as_array(pointer, shape=(count,)).copy()
                              if count else np.empty(0, dtype=np.float64))
                    vector.flags.writeable = False
                    vectors.append(vector)
                result = np.asarray(function(*vectors))
                if result.ndim or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return one real scalar')
                return float(result)
            except BaseException as error:
                self.error = error
                return float('nan')

        callback = (self._signature if vector_count == 1 else self._two_signature)(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_borrowed_vector(self, function, name):
        def invoke(count, pointer, first, second, used, output, context):
            used[0], output[0] = 0, None
            if self.error is not None:
                return 1
            try:
                if count < 0 or count and not pointer:
                    raise ValueError('invalid callback input vector')
                values = (np.ctypeslib.as_array(pointer,shape=(count,)).copy()
                          if count else np.empty(0,dtype=np.float64))
                values.setflags(write=False)
                result = np.asarray(function(values,first,second))
                if result.ndim != 1 or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return a real vector')
                if result.size > np.iinfo(np.intc).max:
                    raise ValueError('callback result exceeds the C integer range')
                result = np.ascontiguousarray(result,dtype=np.float64)
                self.borrowed_results.append(result)
                used[0] = result.size
                output[0] = result.ctypes.data if result.size else None
                return 0
            except BaseException as error:
                self.error = error
                return 1
        callback = self._borrowed_vector_signature(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_scalar(self, function, name, with_vector=False):
        def invoke(value, *arguments):
            if self.error is not None:
                return float('nan')
            try:
                if with_vector:
                    count, pointer, context = arguments
                    if count < 0 or count and not pointer:
                        raise ValueError('native callback supplied an invalid parameter vector')
                    params = (np.ctypeslib.as_array(pointer,shape=(count,)).copy()
                              if count else np.empty(0,dtype=np.float64))
                    params.flags.writeable = False
                    result = np.asarray(function(float(value),params))
                else:
                    result = np.asarray(function(float(value)))
                if result.ndim or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return one real scalar')
                return float(result)
            except BaseException as error:
                self.error = error
                return float('nan')
        callback = (self._scalar_vector_signature if with_vector else self._scalar_signature)(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_reals(self,function,name,arity):
        if type(arity) is not int or arity not in self._multi_scalar_signatures:
            raise ValueError('multi-scalar callback arity must be 2 or 3')
        def invoke(*arguments):
            if self.error is not None:return float('nan')
            try:
                result=np.asarray(function(*(float(a) for a in arguments[:-1])))
                if result.ndim or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return one real scalar')
                return float(result)
            except BaseException as error:
                self.error=error
                return float('nan')
        callback=self._multi_scalar_signatures[arity](invoke)
        self.functions.append(callback)
        return callback

    def _wrap_complex_result(self,function,name,with_integer):
        def invoke(xr,xi,*arguments):
            if self.error is not None:return 1
            try:
                value=complex(xr,xi)
                args=(value,int(arguments[0])) if with_integer else (value,)
                yr,yi=arguments[1:3] if with_integer else arguments[:2]
                result=np.asarray(function(*args))
                if result.ndim!=0 or result.dtype.kind not in 'biufc':
                    raise TypeError(f'{name} must return a numeric scalar')
                result=complex(result.item())
                yr[0],yi[0]=result.real,result.imag
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=self._complex_result_signatures[with_integer](invoke)
        self.functions.append(callback)
        return callback

    def _wrap_predicate(self,function,name,arity):
        def invoke(*arguments):
            if self.error is not None:
                return -1
            try:
                values=[complex(arguments[2*i],arguments[2*i+1]) for i in range(arity)]
                result=function(*values)
                if not isinstance(result,(bool,np.bool_)):
                    raise TypeError(f'{name} must return a boolean scalar')
                return int(result)
            except BaseException as error:
                self.error=error
                return -1
        callback=self._predicate_signatures[arity](invoke)
        self.functions.append(callback)
        return callback

    def _wrap_pair(self,function,name):
        def invoke(index,count,pointer,first,second,context):
            if self.error is not None:return 1
            try:
                if count<0 or count and not pointer or not first or not second:
                    raise ValueError('native callback supplied invalid paired-output buffers')
                vector=(np.ctypeslib.as_array(pointer,shape=(count,)).copy() if count else
                        np.empty(0,dtype=np.float64))
                vector.flags.writeable=False
                result=np.asarray(function(int(index),vector))
                if result.shape!=(2,) or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return a real pair')
                first[0],second[0]=float(result[0]),float(result[1])
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=self._pair_output_signature(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_scalar_array(self,function,name,input_rank,output_rank,complex_input=False,complex_output=False):
        if (type(input_rank) is not int or type(output_rank) is not int
                or (input_rank,output_rank) not in self._scalar_array_signatures):
            raise ValueError('scalar/array callback ranks must be 1 or 2')
        def invoke(scalar,*arguments):
            if self.error is not None:
                return 1
            try:
                input_shape=tuple(arguments[:input_rank])
                xpointer=arguments[input_rank]
                output_shape=tuple(arguments[input_rank+1:input_rank+1+output_rank])
                ypointer=arguments[input_rank+1+output_rank]
                if any(extent<0 for extent in (*input_shape,*output_shape)):
                    raise ValueError('native callback supplied negative extents')
                # Python integer multiplication avoids overflow during validation.
                nx=ny=1
                for extent in input_shape:nx*=extent
                for extent in output_shape:ny*=extent
                wx,wy=(2 if complex_input else 1),(2 if complex_output else 1)
                if wx*nx>2**31-1 or wy*ny>2**31-1 or nx and not xpointer or ny and not ypointer:
                    raise ValueError('native callback supplied invalid array storage')
                values=self._callback_values(xpointer,nx,input_shape,complex_input)
                result=np.asarray(function(float(scalar),values))
                if result.shape!=output_shape or result.dtype.kind not in ('biufc' if complex_output else 'biuf'):
                    category='complex numeric' if complex_output else 'real'
                    raise TypeError(f'{name} must return a {category} array of shape {output_shape}')
                converted=np.asarray(result,dtype=np.complex128 if complex_output else np.float64).ravel(order='F')
                if complex_output:
                    pairs=np.empty(2*ny,dtype=np.float64)
                    pairs[0::2]=converted.real
                    pairs[1::2]=converted.imag
                    converted=pairs
                if ny:np.copyto(np.ctypeslib.as_array(ypointer,shape=(wy*ny,)),converted)
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=self._scalar_array_signatures[input_rank,output_rank](invoke)
        self.functions.append(callback)
        return callback

    @staticmethod
    def _callback_values(pointer,count,shape,complex_input):
        width=2 if complex_input else 1
        flat=(np.ctypeslib.as_array(pointer,shape=(width*count,)) if count else
              np.empty(0,dtype=np.float64))
        if complex_input:
            pairs=np.empty(count,dtype=np.complex128)
            pairs.real=flat[0::2]
            pairs.imag=flat[1::2]
            flat=pairs
        values=np.array(flat.reshape(shape,order='F'),copy=True,order='F')
        values.flags.writeable=False
        return values

    def _wrap_nested_solver(self,function,name):
        def invoke(op1,ctx1,op2,ctx2,n,rhs,tolerance,budget,m,solution,ok,context):
            if self.error is not None:return 1
            lease=None
            try:
                if (n<0 or m!=n or n>2**31-1 or not op1 or not op2 or not ctx1 or not ctx2
                        or n and (not rhs or not solution) or not ok):
                    raise ValueError('native nested callback supplied invalid operator/vector storage')
                values=self._callback_values(rhs,n,(n,),False)
                lease=_OperatorLease()
                first=BorrowedOperator(op1,ctx1,n,lease,self)
                second=BorrowedOperator(op2,ctx2,n,lease,self)
                result=function(first,second,values,float(tolerance),int(budget))
                lease.close()
                if self.error is not None:raise self.error
                if not isinstance(result,(tuple,list)) or len(result)!=2:
                    raise TypeError(name+' must return a solution vector and a boolean outcome')
                if np.ma.isMaskedArray(result[0]):
                    raise TypeError(name+' solution cannot be a masked array')
                array=np.asarray(result[0])
                if array.shape!=(n,) or array.dtype.kind not in 'biuf':
                    raise ValueError(name+' returned an invalid real solution vector')
                if not isinstance(result[1],(bool,np.bool_)):
                    raise TypeError(name+' numerical outcome must be boolean')
                staged=np.array(array,dtype=np.float64,copy=True)
                if n:np.ctypeslib.as_array(solution,shape=(n,))[:]=staged
                ok[0]=int(result[1])
                return 0
            except BaseException as error:
                if self.error is None:self.error=error
                return 1
            finally:
                if lease is not None:lease.close()
        callback=self._nested_solver_signature(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_multi_array(self,function,name,records):
        if not isinstance(records,list) or not 2<=len(records)<=8:
            raise ValueError('multiple-array callback needs 2..8 argument records')
        types=[]
        for record in records:
            if (not isinstance(record,dict) or set(record)!={'category','rank','intent'}
                    or record['category'] not in ('real','complex','integer')
                    or type(record['rank']) is not int or record['rank'] not in (1,2,3)
                    or record['intent'] not in ('in','out')):
                raise ValueError('invalid multiple-array callback argument record')
            types += [C.c_int]*record['rank']+[C.POINTER(C.c_int if record['category']=='integer' else C.c_double)]
        if not any(r['intent']=='in' for r in records):
            raise ValueError('multiple-array callback needs at least one input')
        def invoke(*arguments):
            if self.error is not None:return 1
            try:
                inputs=[];outputs=[];position=0
                for record in records:
                    rank=record['rank'];shape=tuple(arguments[position:position+rank])
                    pointer=arguments[position+rank];position+=rank+1
                    count=1
                    for extent in shape:
                        if extent<0:raise ValueError('native callback supplied negative extents')
                        count*=extent
                    complex_value=record['category']=='complex';width=2 if complex_value else 1
                    if width*count>2**31-1 or count and not pointer:
                        raise ValueError('native callback supplied invalid array storage')
                    if record['intent']=='in':
                        if record['category']=='integer':
                            values=(np.ctypeslib.as_array(pointer,shape=(count,)).copy() if count else np.empty(0,dtype=np.intc))
                            values=values.reshape(shape,order='F');values.flags.writeable=False
                            inputs.append(values)
                        else:inputs.append(self._callback_values(pointer,count,shape,complex_value))
                    else:outputs.append((pointer,count,shape,record['category']))
                result=function(*inputs)
                if not outputs:
                    if result is not None:
                        raise TypeError(f'{name} notification callback must return None')
                    return 0
                if len(outputs)==1:result=(result,)
                elif not isinstance(result,(tuple,list)) or len(result)!=len(outputs):
                    raise ValueError(f'{name} must return {len(outputs)} output arrays')
                staged=[]
                for value,(_,count,shape,category) in zip(result,outputs):
                    array=np.asarray(value)
                    complex_value=category=='complex'
                    kinds='iu' if category=='integer' else 'biufc' if complex_value else 'biuf'
                    if array.shape!=shape or array.dtype.kind not in kinds:
                        raise ValueError(f'{name} callback output shape or numeric category is invalid')
                    if category=='integer':
                        limits=np.iinfo(np.intc)
                        if count and (int(array.min())<limits.min or int(array.max())>limits.max):
                            raise ValueError(f'{name} callback output exceeds the C integer range')
                        staged.append(np.array(array,dtype=np.intc,copy=True,order='F').ravel(order='F'))
                    elif complex_value:
                        packed=np.empty((2,*shape),dtype=np.float64,order='F')
                        packed[0]=array.real;packed[1]=array.imag
                        staged.append(packed.ravel(order='F'))
                    else:staged.append(np.array(array,dtype=np.float64,copy=True,order='F').ravel(order='F'))
                # Validate and convert every output before publishing any of them.
                for flat,(pointer,count,_,category) in zip(staged,outputs):
                    if count:np.ctypeslib.as_array(pointer,shape=(count*(2 if category=='complex' else 1),))[:]=flat
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=C.CFUNCTYPE(C.c_int,*types,C.c_void_p)(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_owned_output(self,function,name,input_rank,complex_input,policy):
        if type(input_rank) is not int or input_rank not in (1,2):
            raise ValueError('owned-result callback input rank must be 1 or 2')
        if self.library is None or not isinstance(policy,dict) or set(policy)!={'type','release_symbol'}:
            raise ValueError('owned-result callback needs its library and result-handle policy')
        def invoke(scalar,*arguments):
            if self.error is not None:return 1
            try:
                shape=tuple(arguments[:input_rank])
                pointer,slot=arguments[input_rank:input_rank+2]
                count=1
                for extent in shape:
                    if extent<0:raise ValueError('native callback supplied negative extents')
                    count*=extent
                if ((2 if complex_input else 1)*count>2**31-1
                        or count and not pointer or not slot):
                    raise ValueError('native callback supplied invalid array or owner storage')
                if slot[0]:raise ValueError('native callback owner slot must be null')
                values=self._callback_values(pointer,count,shape,complex_input)
                owner=function(float(scalar),values)
                if not isinstance(owner,OwnedHandle):
                    raise TypeError(f'{name} must return a newly owned native handle')
                with owner._lock:
                    if owner._library is not self.library or owner._policy!=policy:
                        raise ValueError(f'{name} returned a different library or native object type')
                    if owner.closed:raise ValueError(f'{name} returned a closed handle')
                    slot[0]=owner._pointer.value
                    owner._pointer.value=None
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=self._owned_output_signatures[input_rank](invoke)
        self.functions.append(callback)
        return callback

    def _wrap_vector_output(self,function,name,vector_input=False):
        def invoke(*arguments):
            if self.error is not None:return 1
            try:
                if vector_input:
                    nx,xpointer,count,pointer,context=arguments
                    if nx<0 or nx and not xpointer:
                        raise ValueError('native callback supplied invalid input storage')
                    value=(np.ctypeslib.as_array(xpointer,shape=(nx,)).copy() if nx else
                           np.empty(0,dtype=np.float64))
                    value.flags.writeable=False
                else:
                    value,count,pointer,context=arguments
                    value=float(value)
                if count<0 or count and not pointer:
                    raise ValueError('native callback supplied invalid output storage')
                result=np.asarray(function(value))
                if result.shape!=(count,) or result.dtype.kind not in 'biuf':
                    raise TypeError(f'{name} must return a real vector of shape ({count},)')
                if count:np.copyto(np.ctypeslib.as_array(pointer,shape=(count,)),result)
                return 0
            except BaseException as error:
                self.error=error
                return 1
        callback=(self._vector_vector_signature if vector_input else self._vector_output_signature)(invoke)
        self.functions.append(callback)
        return callback

    def _wrap_fill(self, function, name, length):
        if type(length) is not int or length < 1:
            raise ValueError('state callback requires its reviewed codec length')

        def invoke(count, state_pointer, output_pointer, context):
            if self.error is not None:
                return 1
            try:
                if count < 0 or not state_pointer or count and not output_pointer:
                    raise ValueError('native generator callback supplied invalid buffers')
                native_state = np.ctypeslib.as_array(state_pointer, shape=(length,))
                state = native_state.copy()
                output = np.full(count, np.nan, dtype=np.float64)
                result = function(state, output)
                if result is not None:
                    raise TypeError(f'{name} must fill its state/output arrays and return None')
                if state.shape != (length,) or state.dtype != np.dtype(np.int64):
                    raise ValueError(f'{name} changed its serialized-state shape or dtype')
                if output.shape != (count,) or output.dtype != np.dtype(np.float64):
                    raise ValueError(f'{name} changed its output shape or dtype')
                np.copyto(native_state, state)
                if count:
                    np.copyto(np.ctypeslib.as_array(output_pointer, shape=(count,)), output)
                return 0
            except BaseException as error:
                self.error = error
                return 1

        callback = self._fill_signature(invoke)
        self.functions.append(callback)
        return callback

    def raise_if_failed(self):
        if self.error is not None:
            raise self.error


class ArrayGroup:
    """Typed, descriptor-free C array calls driven by reviewed shape metadata."""
    _specs = {}

    @staticmethod
    def _integer_array(value, name):
        array = np.asarray(value)
        if array.dtype.kind not in 'iu':
            raise TypeError(f'{name} must contain integers, without floats or booleans')
        return array

    @staticmethod
    def _complex_array(value, name):
        array = np.asarray(value)
        if array.dtype.kind not in 'biufc':
            raise TypeError(f'{name} must contain numeric real or complex values')
        return array

    @staticmethod
    def _array_dtype(info):
        if info.get('category')=='text':return np.dtype(np.uint8)
        if info.get('integer_bits'):
            return np.dtype('int'+str(info['integer_bits']))
        return np.dtype({'integer': np.intc, 'complex': np.complex128}.get(info['category'], np.float64))

    @staticmethod
    def _scalar_type(info):
        if info['category'] == 'integer':
            return {32: C.c_int32, 64: C.c_int64}.get(info.get('integer_bits'), C.c_int)
        return C.c_double

    def __init__(self, library):
        self._library = library
        self._functions = {}
        for name, spec in self._specs.items():
            function = getattr(library, spec['symbol'])
            types = [C.c_int]*len(spec['dimensions'])
            for arg in spec['arguments']:
                if arg == spec['status']:
                    types.append(C.POINTER(C.c_int))
                    continue
                info = spec['metadata'][arg]
                if info['category'] in ('callback', 'callback_context'):
                    types.append(C.c_void_p)
                elif info['category'] == 'state':
                    types.append(C.c_void_p)
                elif info['category'] == 'handle':
                    types.append(C.c_void_p if info['intent'] == 'in' else C.POINTER(C.c_void_p))
                elif info['rank'] or info['category']=='complex':
                    types.append(C.c_void_p)
                elif info['category'] == 'logical':
                    types.append(C.c_int)
                else:
                    scalar = self._scalar_type(info)
                    types.append(scalar if info['intent'] == 'in' else C.POINTER(scalar))
            function.argtypes, function.restype = types, None
            self._functions[name] = function

    def _invoke(self, name, inputs, out):
        spec=self._specs[name]
        borrowed=spec.get('borrowed_handle_arrays',{})
        if not (spec.get('opaque_handles') or spec.get('state_codecs') or borrowed):
            return self._invoke_locked(name, inputs, out)
        if borrowed:
            inputs=dict(inputs)
            for arg in borrowed:
                if not isinstance(inputs[arg],(list,tuple)):
                    raise TypeError(f'{arg} must be a list or tuple of owned native handles')
                inputs[arg]=tuple(inputs[arg])
        # ctypes releases the GIL: serialize close against every native handle call.
        resources = [inputs[a] for a in self._specs[name]['inputs']
                     if self._specs[name]['metadata'][a]['category'] in ('handle', 'state')
                     and isinstance(inputs[a], (OwnedHandle, StateBuffer))]
        resources.extend(value for arg in borrowed for value in inputs[arg]
                         if isinstance(value,OwnedHandle))
        with ExitStack() as stack:
            for resource in sorted({id(r): r for r in resources}.values(), key=id):
                stack.enter_context(resource._using() if isinstance(resource, StateBuffer) else resource._lock)
            return self._invoke_locked(name, inputs, out)

    def _invoke_locked(self, name, inputs, out):
        spec = self._specs[name]
        originals, values = {}, {}
        staged_states = {}
        borrowed_buffers={}
        callback_frame = CallbackFrame(self._library) if spec.get('callbacks') else None
        for arg in spec['inputs']:
            info, value = spec['metadata'][arg], inputs[arg]
            if arg in spec.get('optional_scalars',{}):
                values[spec['optional_scalars'][arg]]=int(value is not None)
                if value is None:
                    if info['category']=='complex':originals[arg]=np.array(complex(np.nan,np.nan))
                    else:values[arg]=0
                    continue
            if arg in spec.get('character_inputs',{}):
                choices=spec['character_inputs'][arg]
                if isinstance(value,str):
                    if value not in choices:raise ValueError(f'{arg} must name a reviewed character choice')
                    value=choices[value]
                elif isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)) or value not in choices.values():
                    raise ValueError(f'{arg} must be a reviewed character choice or integer enum')
            if info['category'] == 'callback':
                rule = spec['callbacks'][arg]
                if value is None and info.get('nullable'):
                    values[arg]=None
                    values[rule['context']]=None
                    continue
                length = spec['state_codecs'][rule['state_codec']]['length'] if rule['signature'] == 'state_to_real_vector' else None
                values[arg] = callback_frame.wrap(value, arg, rule['signature'], length, rule.get('arity'),
                    rule.get('input_rank'),rule.get('output_rank'),rule.get('result_handle'),rule.get('arguments'))
                values[rule['context']] = None
                continue
            if info['category'] == 'handle':
                if not isinstance(value, OwnedHandle):
                    raise TypeError(f'{arg} must be an owned native handle')
                if value._library is not self._library or value._policy != spec['opaque_handles'][arg]:
                    raise ValueError(f'{arg} belongs to a different library or native object type')
                if value.closed:
                    raise ValueError(f'{arg} is closed')
                values[arg] = (value._pointer if info['intent'] == 'in' else C.byref(value._pointer))
                continue
            if info['category']=='handle_array':
                pointers=[]
                for handle in value:
                    if not isinstance(handle,OwnedHandle):
                        raise TypeError(f'{arg} must contain owned native handles')
                    if (handle._library is not self._library
                            or handle._policy!=spec['borrowed_handle_arrays'][arg]):
                        raise ValueError(f'{arg} contains a different library or native object type')
                    if handle.closed:raise ValueError(f'{arg} contains a closed handle')
                    pointers.append(handle._pointer.value)
                originals[arg]=np.empty(len(pointers),dtype=np.uint8)
                borrowed_buffers[arg]=(C.c_void_p*max(len(pointers),1))(*pointers)
                continue
            if info['category'] == 'state':
                codec = spec['state_codecs'][arg]
                if not isinstance(value, StateBuffer) or value._library is not self._library:
                    raise TypeError(f'{arg} must be a state object owned by this library instance')
                array = value._state
                if (array.dtype != np.dtype(np.int64) or array.shape != (codec['length'],)
                        or not array.flags.c_contiguous or not array.flags.aligned or not array.flags.writeable):
                    raise ValueError(f'{arg} has invalid serialized state storage')
                originals[arg] = array
                if callback_frame is not None:
                    staged_states[arg] = array.copy()
                    array = staged_states[arg]
                values[arg] = array.ctypes.data_as(C.c_void_p)
                continue
            if arg in spec.get('optional_arrays', {}):
                values[spec['optional_arrays'][arg]] = int(value is not None)
                if value is None:
                    continue
            if value is None and arg in spec.get('array_defaults', {}):
                continue
            if info['category'] == 'logical':
                if not isinstance(value, (bool, np.bool_)):
                    raise TypeError(f'{arg} must be a boolean')
                values[arg] = spec['logical_inputs'][arg]['true' if value else 'false']
                continue
            if info['category']=='text':
                if not isinstance(value,(str,bytes,bytearray)):
                    raise TypeError(f'{arg} must be ASCII text or bytes')
                payload=value.encode('ascii') if isinstance(value,str) else bytes(value)
                rule=spec['text_inputs'][arg]
                if not rule['minimum_length']<=len(payload)<=rule['maximum_length']:
                    raise ValueError(f'{arg} has an unsupported text length')
                if any(c<32 or c>126 for c in payload):
                    raise ValueError(f'{arg} must contain printable ASCII without NUL')
                originals[arg]=np.frombuffer(payload,dtype=np.uint8)
                continue
            array = (self._integer_array(value, arg) if info['category'] == 'integer' else
                     self._complex_array(value, arg) if info['category'] == 'complex' else
                     Distribution._real_array(value, arg))
            if array.ndim != info['rank']:
                raise ValueError(f'{arg} must have rank {info["rank"]}')
            originals[arg] = array
            if not info['rank'] and info['category']!='complex':
                values[arg] = int(array) if info['category'] == 'integer' else float(array)
        optional_selected={}
        for arg,flag in spec.get('optional_outputs',{}).items():
            if values[flag] not in (0,1):
                raise ValueError(f'{flag} must be 0 or 1')
            optional_selected[arg]=values[flag]==1
        dimensions = {}
        for dim in spec['dimensions']:
            if dim in spec.get('fixed_dimensions',{}):
                dimensions[dim]=spec['fixed_dimensions'][dim]
                continue
            if dim in spec.get('dimension_inputs', {}):
                rule = spec['dimension_inputs'][dim]
                arg = rule if isinstance(rule, str) else rule['argument']
                offset = 0 if isinstance(rule, str) else rule['offset']
                multiplier = 1 if isinstance(rule, str) else rule.get('multiplier', 1)
                length = multiplier * int(originals[arg]) + offset
                if not spec['minimums'][dim] <= length <= np.iinfo(np.intc).max:
                    raise ValueError(f'{dim} is outside the supported C integer extent range')
                dimensions[dim] = length
                continue
            if dim in spec.get('output_dimensions', {}):
                length = inputs[dim]
                if isinstance(length, (bool, np.bool_)) or not isinstance(length, (int, np.integer)):
                    raise TypeError(f'{dim} must be an integer extent')
                length = int(length)
                if not spec['minimums'][dim] <= length <= np.iinfo(np.intc).max:
                    raise ValueError(f'{dim} is outside the supported C integer extent range')
                dimensions[dim] = length
                continue
            definition = spec['definitions'][dim]
            candidates = spec.get('dimension_sources', {}).get(dim, [definition])
            length = None
            for candidate in candidates:
                array = originals.get(candidate['argument'])
                if array is not None:
                    axis = candidate['axis']
                    length = array.shape[axis-1] if axis else array.size
                    break
            if length is None:
                length = spec['dimension_defaults'][dim]
            if not spec['minimums'][dim] <= length <= np.iinfo(np.intc).max:
                raise ValueError(f'{dim} is outside the supported C integer extent range')
            dimensions[dim] = length
        for dim,maximum in spec.get('dimension_maxima',{}).items():
            if dimensions[dim]>maximum:
                raise ValueError(f'{dim} exceeds the reviewed C extent maximum {maximum}')
        for arg, dim in spec.get('zero_based_indices', {}).items():
            array = originals[arg]
            if np.any(array < 0) or np.any(array >= dimensions[dim]):
                raise ValueError(f'{arg} must contain zero-based indices in [0,{dimensions[dim]})')
        for dim, rule in spec.get('length_choices', {}).items():
            if dimensions[dim] not in [dimensions[rule['dimension']] + offset for offset in rule['offsets']]:
                raise ValueError(f'{dim} does not satisfy the required dimension choices')
        for arg, array in originals.items():
            if spec['metadata'][arg]['category'] != 'integer' or not array.size:
                continue
            minimum, maximum = int(np.min(array)), int(np.max(array))
            bits = spec['metadata'][arg].get('integer_bits',32)
            limits = spec.get('integer_limits', {}).get(arg,
                dict(minimum=-(2**(bits-1)), maximum=2**(bits-1)-1))
            if minimum < limits['minimum'] or maximum > limits['maximum']:
                raise ValueError(f'{arg} is outside the supported C integer range or configured limits')
        for arg, ceiling in spec.get('integer_sums', {}).items():
            # Rank one and C-int extents/elements bound the widened sum below 2**63.
            total = np.sum(np.abs(originals[arg].astype(np.int64)), dtype=np.int64)
            if total > ceiling:
                raise ValueError(f'{arg} exceeds the configured absolute integer sum limit')
        shapes = {a: tuple(dimensions[d] for d in dims) for a, dims in spec['shapes'].items()}
        for arg, fill in spec.get('array_defaults', {}).items():
            if inputs[arg] is None:
                originals[arg] = (np.eye(shapes[arg][0], dtype=np.float64, order='F') if fill == 'identity'
                                  else np.zeros(shapes[arg], dtype=np.float64, order='F'))
        input_arrays = [a for arg, a in originals.items()
                        if spec['metadata'][arg]['rank'] or spec['metadata'][arg]['category'] in ('state','complex')]
        for index, array in enumerate(input_arrays):
            if any(np.may_share_memory(array, other) for other in input_arrays[:index]):
                raise ValueError('input buffers must not overlap')
        for arg, original in originals.items():
            if arg in shapes and original.shape != shapes[arg]:
                raise ValueError(f'{arg} must have shape {shapes[arg]}')
        result = spec.get('result_argument')
        if result and (spec['metadata'][result]['rank'] or spec['metadata'][result]['category']=='complex') and out is not None:
            if not isinstance(out, np.ndarray):
                raise TypeError('array-function out must be a NumPy ndarray')
            out = {result: out}
        if out is None:
            out = {}
        if not isinstance(out, Mapping):
            raise TypeError('out must map array output names to NumPy buffers')
        array_outputs = {a for a in spec['outputs'] if spec['metadata'][a]['rank']
                         or spec['metadata'][a]['category']=='complex'}
        if set(out) - array_outputs:
            raise ValueError('out contains an unknown or scalar output name')
        outputs, scalars, buffers = {}, {}, {}
        for arg in spec['outputs']:
            info = spec['metadata'][arg]
            if not info['rank'] and info['category']!='complex':
                cls = (C.c_void_p if info['category'] == 'handle' else
                       self._scalar_type(info))
                scalars[arg] = cls() if cls is C.c_void_p else cls(0 if info['category'] == 'integer' else float('nan'))
                values[arg] = C.byref(scalars[arg])
                continue
            dtype = self._array_dtype(info)
            if arg in out:
                array = out[arg]
                if not isinstance(array, np.ndarray) or array.dtype != dtype:
                    raise TypeError(f'out[{arg!r}] must be a native-endian {dtype.name} ndarray')
                if (array.shape != shapes.get(arg,()) or not array.flags.f_contiguous
                        or not array.flags.aligned or not array.flags.writeable):
                    raise ValueError(f'out[{arg!r}] must match shape and be Fortran-contiguous, aligned and writable')
                if any(np.may_share_memory(array, other) for other in originals.values()):
                    raise ValueError('output must not overlap any input')
                if any(np.may_share_memory(array, other) for other in outputs.values()):
                    raise ValueError('output buffers must not overlap each other')
            else:
                array = np.full(shapes.get(arg,()), 0 if info['category'] == 'integer' else
                                complex(np.nan, np.nan) if info['category'] == 'complex' else np.nan,
                                dtype=dtype, order='F')
            outputs[arg] = array
        # Prepare C memory only after all Python validation. Keep every buffer alive.
        for arg in spec.get('optional_arrays', {}):
            if inputs[arg] is None:
                # Explicit-shape C buffers remain valid/full-sized even when ignored.
                dtype=self._array_dtype(spec['metadata'][arg])
                buffers[arg] = np.empty(shapes[arg], dtype=dtype, order='F')
                if not buffers[arg].size:
                    buffers[arg] = np.empty(1, dtype=dtype)
                values[arg] = buffers[arg].ctypes.data_as(C.c_void_p)
        for arg, original in originals.items():
            if spec['metadata'][arg]['category']=='handle_array':
                buffers[arg]=borrowed_buffers[arg]
                values[arg]=C.cast(buffers[arg],C.c_void_p)
                continue
            if spec['metadata'][arg]['rank'] or spec['metadata'][arg]['category']=='complex':
                dtype = self._array_dtype(spec['metadata'][arg])
                if arg in spec.get('zero_based_indices', {}):
                    # Bounds were checked before narrowing; do not mutate caller storage.
                    original = original.astype(np.int64) + 1
                buffers[arg] = (np.require(original, dtype=dtype, requirements=['F', 'A'])
                                if original.size else np.empty(1, dtype=dtype))
                values[arg] = buffers[arg].ctypes.data_as(C.c_void_p)
        for arg, array in outputs.items():
            # Foreign callbacks cannot propagate exceptions through Fortran. Stage
            # caller outputs so a deferred Python exception cannot publish partial data.
            buffers[arg] = (np.array(array, copy=True, order='F') if array.size and spec.get('callbacks')
                            else array if array.size else np.empty(1, dtype=array.dtype))
            values[arg] = buffers[arg].ctypes.data_as(C.c_void_p)
        status = C.c_int(-1)
        values[spec['status']] = C.byref(status)
        self._functions[name](*(dimensions[d] for d in spec['dimensions']),
                              *(values[a] for a in spec['arguments']))
        if callback_frame is not None:
            try:
                callback_frame.raise_if_failed()
            except BaseException as error:
                # Scalar-returning callbacks have no C error status. The native
                # constructor may still return owned results after Python failed.
                # Dispose every such result before re-raising the original error.
                for arg, scalar in scalars.items():
                    if spec['metadata'][arg]['category'] == 'handle' and scalar.value:
                        try:
                            OwnedHandle(self._library,scalar,spec['opaque_handles'][arg]).close()
                        except BaseException as cleanup_error:
                            # Notes are available in Python 3.11+, while the
                            # generated runtime also supports Python 3.10.
                            note=getattr(BaseException,'add_note',None)
                            if note is not None:
                                note(error,f'native callback-result cleanup failed: {cleanup_error}')
                raise
            for arg, array in staged_states.items():
                np.copyto(originals[arg], array)
            for arg, array in outputs.items():
                if array.size and (arg not in optional_selected or optional_selected[arg] and status.value==0):
                    np.copyto(array, buffers[arg])
        for arg, scalar in scalars.items():
            outputs[arg] = (OwnedHandle(self._library, scalar, spec['opaque_handles'][arg])
                            if spec['metadata'][arg]['category'] == 'handle' and scalar.value
                            else scalar.value)
        for arg,selected in optional_selected.items():
            if not selected or status.value:outputs[arg]=None
        for arg,mapping in spec.get('logical_outputs',{}).items():
            if outputs[arg] is not None:outputs[arg]=outputs[arg]==mapping['true']
        for arg in spec['outputs']:
            info=spec['metadata'][arg]
            if info['category']=='complex' and not info['rank'] and outputs[arg] is not None:
                outputs[arg]=complex(outputs[arg].item())
        if 'result_argument' in spec:
            if status.value:
                raise RuntimeError(f'C ABI returned unexpected status {status.value}')
            return outputs[spec['result_argument']]
        return ArrayResult(status.value, outputs)


class Library:
    """Load a caller-selected shared library; never search the working directory."""
    def __init__(self, path, *, dll_directories=()):
        library_path = Path(path).expanduser().resolve(strict=True)
        # add_dll_directory handles must remain live through library loading on Windows.
        handles = []
        try:
            if os.name == 'nt':
                handles = [os.add_dll_directory(str(Path(p).resolve(strict=True)))
                           for p in dll_directories]
            self._library = C.CDLL(str(library_path))
        finally:
            for handle in handles:
                handle.close()
        self.path = library_path
