# SPDX-License-Identifier: MIT
"""Owned rotation objects over generated interfaces; numerical work stays native."""
from contextlib import ExitStack
from operator import index
import warnings
import numpy as np
SPATIAL_TRANSFORM_GROUPS = (
    'spatial_transform_ownership', 'spatial_rotation',
    'spatial_rotation_stack', 'spatial_rotation_rng')

def _real(value, rank=None):
    if np.iscomplexobj(value):
        raise TypeError('rotation data must be real')
    array = np.asarray(value, dtype=np.float64)
    if rank is not None and array.ndim != rank:
        raise ValueError('unexpected array rank')
    return array

def _count(value):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError('count must be an integer')
    value = index(value)
    if not 0 <= value <= np.iinfo(np.intc).max:
        raise ValueError('count outside native range')
    return value

def _finish(result):
    if result.status:
        raise ValueError('native spatial call failed: status ' + str(result.status))
    return result.outputs

class _OwnedValue:

    def __init__(self, interface, handle):
        self._interface = interface
        self._handle = handle

    @property
    def closed(self):
        return self._handle.closed

    def close(self):
        self._handle.close()

    def __enter__(self):
        if self.closed:
            raise ValueError('native object is closed')
        return self

    def __exit__(self, *exc):
        self.close()

    def __copy__(self):
        raise TypeError('use an explicit native representation to copy ownership')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('native objects cannot be pickled')

class RotationRNG(_OwnedValue):
    """Caller-owned Park-Miller stream, distinct from NumPy and distribution RNGs."""

    def reseed(self, seed):
        _finish(self._interface._rng.from_seed(seed, destination=self._handle))

    def uniform(self):
        return float(_finish(self._interface._rng.uniform(self._handle))['values'])

class Rotation(_OwnedValue):
    """One rotation or a native one-dimensional stack, with explicit ownership."""

    def __init__(self, interface, handle, single):
        super().__init__(interface, handle)
        self.single = single

    @property
    def _raw(self):
        return self._interface._rotation if self.single else self._interface._stack

    @property
    def _size(self):
        if self.closed:
            raise ValueError('native rotation is closed')
        return 1 if self.single else int(_finish(self._raw.get_size(self._handle))['values'])

    def __len__(self):
        if self.single:
            raise TypeError('a scalar rotation has no len()')
        return self._size

    def _array(self, name, tail, **options):
        if not self.single:
            options.update({'n_values' + str(i + 1): n for i, n in enumerate((self._size,) + tail)})
        return _finish(getattr(self._raw, name)(self._handle, **options))['values']

    def as_quat(self, canonical=None, scalar_first=None):
        return self._array('as_quat', (4,), canonical=canonical, scalar_first=scalar_first)

    def as_matrix(self):
        return self._array('as_matrix', (3, 3))

    def as_rotvec(self, degrees=None):
        return self._array('as_rotvec', (3,), degrees=degrees)

    def as_mrp(self):
        return self._array('as_mrp', (3,))

    def _angles(self, name, options, return_gimbal_lock):
        if not self.single:
            options.update(n_values1=self._size, n_values2=3, n_gimbal_lock1=self._size)
        out = _finish(getattr(self._raw, name)(self._handle, **options))
        locked = out['gimbal_lock']
        if np.any(locked) and (not return_gimbal_lock):
            warnings.warn('Gimbal lock: the third angle is set to zero.', UserWarning, stacklevel=3)
        return (out['values'], locked) if return_gimbal_lock else out['values']

    def as_euler(self, seq, degrees=None, *, return_gimbal_lock=False):
        """Euler angles; return_gimbal_lock is a SciFort extension."""
        return self._angles('as_euler', dict(seq=seq, degrees=degrees), return_gimbal_lock)

    def as_davenport(self, axes, order, degrees=None, *, return_gimbal_lock=False):
        """Davenport angles; return_gimbal_lock is a SciFort extension."""
        options = dict(axes=_real(axes, 2), order=order, degrees=degrees)
        return self._angles('as_davenport', options, return_gimbal_lock)

    def copy(self):
        return self._interface.rotation.from_quat(self.as_quat())

    def inv(self):
        return self._interface._new(self.single, 'inverse', self._handle)

    def magnitude(self):
        return self._array('magnitude', ())

    def mean(self, weights=None):
        options = dict(weights=None if weights is None else _real(weights, 1))
        if self.single:
            return self._interface._new(True, 'mean', [self._handle], **options)
        return self._interface._new(True, 'mean', self._handle, raw=self._raw, **options)

    def _as_stack(self, context):
        if not self.single:
            return self
        return context.enter_context(self._interface.rotation.from_quat(self.as_quat()[None, :]))

    def apply(self, vectors, inverse=None):
        vectors = _real(vectors)
        if vectors.ndim not in (1, 2) or vectors.shape[-1] != 3:
            raise ValueError('vectors need shape (3) or (n,3)')
        if self.single and vectors.ndim == 1:
            return _finish(self._raw.apply(self._handle, vectors, inverse=inverse))['values']
        with ExitStack() as context:
            value = self._as_stack(context)
            n = value._size
            if vectors.ndim == 1:
                out = value._raw.apply_vector(
                    value._handle, vectors, inverse=inverse, n_values1=n, n_values2=3)
            else:
                out = value._raw.apply_vectors(
                    value._handle, vectors, inverse=inverse,
                    n_values1=max(n, len(vectors)), n_values2=3)
            return _finish(out)['values']

    def __mul__(self, other):
        self._interface._accept(other)
        with ExitStack() as context:
            if self is other:
                other = context.enter_context(other.copy())
            if self.single and other.single:
                return self._interface._new(True, 'compose', self._handle, other._handle)
            left = self._as_stack(context)
            if other.single:
                return self._interface._new(False, 'compose_rotation', left._handle, other._handle)
            return self._interface._new(False, 'compose_stack', left._handle, other._handle)

    def __pow__(self, exponent):
        with ExitStack() as context:
            source = self._as_stack(context)
            result = self._interface._new(False, 'power', source._handle, exponent)
            if not self.single:
                return result
            context.enter_context(result)
            return result[0]

    def approx_equal(self, other, atol=None, degrees=None):
        self._interface._accept(other)
        with ExitStack() as context:
            if self is other:
                other = context.enter_context(other.copy())
            left = self._as_stack(context)
            right = other._as_stack(context)
            out = _finish(left._raw.approx_equal(
                left._handle, right._handle, atol=atol, degrees=degrees,
                n_values1=max(left._size, right._size)))['values']
            return bool(out[0]) if self.single and other.single else out

    def __getitem__(self, key):
        if self.single:
            raise TypeError('a scalar rotation cannot be indexed')
        n = self._size
        if isinstance(key, (int, np.integer)) and (not isinstance(key, (bool, np.bool_))):
            i = index(key)
            i = i + n if i < 0 else i
            if not 0 <= i < n:
                raise IndexError('rotation index out of range')
            return self._interface._new(True, 'at', self._handle, i + 1, raw=self._raw)
        selected = np.arange(n, dtype=np.intc)[key]
        if selected.ndim != 1:
            raise IndexError('rotation selection must be one-dimensional')
        return self._interface._new(
            False, 'slice', self._handle, np.asarray(selected + 1, dtype=np.intc))

class _RotationFactory:

    def __init__(self, interface):
        self._interface = interface

    def identity(self, num=None):
        return self._interface._new(num is None, 'identity', *(() if num is None else (_count(num),)))

    def _representation(self, name, value, single_rank, **options):
        value = _real(value)
        if value.ndim not in (single_rank, single_rank + 1):
            raise ValueError('unexpected rotation data rank')
        return self._interface._new(value.ndim == single_rank, name, value, **options)

    def from_quat(self, quat, scalar_first=None):
        return self._representation('from_quat', quat, 1, scalar_first=scalar_first)

    def from_rotvec(self, rotvec, degrees=None):
        return self._representation('from_rotvec', rotvec, 1, degrees=degrees)

    def from_matrix(self, matrix):
        return self._representation('from_matrix', matrix, 2)

    def from_mrp(self, mrp):
        return self._representation('from_mrp', mrp, 1)

    def from_euler(self, seq, angles, degrees=None):
        if not isinstance(seq, str) or not 1 <= len(seq) <= 3:
            raise ValueError('expected one to three Euler axes')
        angles = _real(angles)
        if len(seq) == 1:
            single = angles.ndim == 0
            angles = angles.reshape(1) if single else angles[:, None] if angles.ndim == 1 else angles
        else:
            single = angles.ndim == 1
        if angles.ndim != (1 if single else 2):
            raise ValueError('unexpected angle rank')
        return self._interface._new(single, 'from_euler', seq, angles, degrees=degrees)

    def from_davenport(self, axes, order, angles, degrees=None):
        axes = _real(axes)
        angles = _real(angles)
        if axes.ndim not in (1, 2):
            raise ValueError('axes need rank one or two')
        count = 1 if axes.ndim == 1 else len(axes)
        if count == 1 and angles.ndim == 0:
            if axes.ndim == 1:
                return self._interface._new(
                    True, 'from_davenport_axis', axes, order, float(angles), degrees=degrees)
            return self._interface._new(
                True, 'from_davenport_axes', axes, order, angles.reshape(1), degrees=degrees)
        if count > 1 and angles.ndim == 1:
            return self._interface._new(
                True, 'from_davenport_axes', axes, order, angles, degrees=degrees)
        axes = axes[None, :] if axes.ndim == 1 else axes
        if count == 1 and angles.ndim == 1:
            angles = angles[:, None]
        if angles.ndim != 2:
            raise ValueError('unexpected angle rank')
        return self._interface._new(False, 'from_davenport', axes, order, angles, degrees=degrees)

    def random(self, num=None, *, state):
        if not isinstance(state, RotationRNG) or state._interface is not self._interface:
            raise TypeError("random rotations require this interface's explicit rotation RNG")
        if num is None:
            return self._interface._new(True, 'random_rotation', state._handle, raw=self._interface._rng)
        return self._interface._new(
            False, 'random_stack', _count(num), state._handle, raw=self._interface._rng)

    def concatenate(self, rotations):
        with ExitStack() as context:
            values = []
            for rotation in rotations:
                self._interface._accept(rotation)
                values.append(rotation._as_stack(context)._handle)
            return self._interface._new(False, 'concatenate', values)

class RotationSlerp:
    """Native piecewise Slerp with independently owned keyframes and results."""

    def __init__(self, interface, times, rotations):
        interface._accept(rotations)
        self._interface = interface
        self._keys = []
        self._times = _real(times, 1).copy()
        if rotations.single or len(rotations) != len(self._times) or len(self._times) < 2:
            raise ValueError('Slerp needs at least two matching keyframes')
        if not np.all(np.isfinite(self._times)) or np.any(np.diff(self._times) <= 0):
            raise ValueError('keyframe times must be finite and strictly increasing')
        try:
            for i in range(len(rotations)):
                self._keys.append(rotations[i])
        except Exception:
            self.close()
            raise

    @property
    def closed(self):
        return not self._keys

    def close(self):
        for key in self._keys:
            key.close()
        self._keys = []

    def __enter__(self):
        if self.closed:
            raise ValueError('Slerp is closed')
        return self

    def __exit__(self, *exc):
        self.close()

    def __copy__(self):
        raise TypeError('Slerp ownership cannot be copied')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('Slerp cannot be pickled')

    def __call__(self, times):
        if self.closed:
            raise ValueError('Slerp is closed')
        query = _real(times)
        single = query.ndim == 0
        if query.ndim > 1:
            raise ValueError('query times must be scalar or a vector')
        query = query.reshape(1) if single else query
        with ExitStack() as context:
            outputs = [context.enter_context(self._interface.rotation.identity()) for _ in query]
            result = _finish(self._interface._rotation.slerp_path(
                self._times, [r._handle for r in self._keys], query,
                [r._handle for r in outputs]))
            if result['used_values'] != len(query):
                raise RuntimeError('native Slerp returned an unexpected result count')
            if single:
                return outputs[0].copy()
            return self._interface._from_rotations(outputs)

class SpatialTransforms:
    """Library-bound rotation factories, explicit streams and Slerp."""

    def __init__(self, groups):
        self._owner = groups['spatial_transform_ownership']
        self._rotation = groups['spatial_rotation']
        self._stack = groups['spatial_rotation_stack']
        self._rng = groups['spatial_rotation_rng']
        self.rotation = _RotationFactory(self)

    def _accept(self, value):
        if not isinstance(value, Rotation) or value._interface is not self:
            raise TypeError('rotation belongs to another interface')
        if value.closed:
            raise ValueError('rotation is closed')

    def _new(self, single, method, *args, raw=None, **options):
        factory = self._owner.rotation_create if single else self._owner.rotation_stack_create
        handle = _finish(factory())['handle']
        try:
            provider = raw or (self._rotation if single else self._stack)
            _finish(getattr(provider, method)(*args, destination=handle, **options))
            return Rotation(self, handle, single)
        except Exception:
            handle.close()
            raise

    def _from_rotations(self, values):
        if not values:
            return self.rotation.identity(0)
        return self._new(False, 'from_rotations', [v._handle for v in values])

    def rng(self, seed):
        handle = _finish(self._owner.rotation_rng_create())['handle']
        try:
            _finish(self._rng.from_seed(seed, destination=handle))
            return RotationRNG(self, handle)
        except Exception:
            handle.close()
            raise

    def slerp(self, times, rotations):
        return RotationSlerp(self, times, rotations)
