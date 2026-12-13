# SPDX-License-Identifier: MIT
"""Shape and ownership conveniences for generated spline and tensor interfaces."""
from contextlib import ExitStack
from math import prod
from operator import index
import numpy as np
from ._spatial_transforms import _OwnedValue, _count, _finish, _real

EXTENDED_TRANSFORM_GROUPS = ('spatial_rotation_spline', 'spatial_rotation_nd', 'spatial_rigid_nd')


def _shape(values):
    return np.array([_count(value) for value in values], dtype=np.intc)


def _packed(values):
    values = _real(values)
    if not 1 <= values.ndim <= 15:
        raise ValueError('native inputs require rank one through fifteen')
    _count(values.size)
    return values.ravel(order='F'), _shape(values.shape)


class TransformArray(_OwnedValue):
    """Owned native rotation/rigid tensor; shape excludes representation axes."""

    def __init__(self, factory, handle):
        super().__init__(factory._interface, handle)
        self._factory = factory

    @property
    def shape(self):
        out = _finish(self._factory._raw.get_shape(self._handle, n_values1=14))
        return tuple(int(v) for v in out['values'][:out['used_values1']])

    @property
    def size(self):
        return int(_finish(self._factory._raw.get_size(self._handle))['values'])

    @property
    def ndim(self):
        return len(self.shape)

    def __len__(self):
        shape = self.shape
        if not shape:
            raise TypeError('a scalar transform array has no len()')
        return shape[0]

    def _array(self, name, tail, **options):
        shape = self.shape
        options.update({'n_values'+str(i+1):n for i, n in enumerate((self.size,)+tail)})
        result = _finish(getattr(self._factory._raw, name)(self._handle, **options))
        return result['values'].reshape(shape+tail, order='F')

    def as_matrix(self):
        n = 3 if self._factory._label=='rotation_nd' else 4
        return self._array('as_matrix', (n, n))

    def as_quat(self, scalar_first=None):
        if self._factory._label!='rotation_nd':
            raise AttributeError('quaternions describe rotation arrays')
        return self._array('as_quat', (4,), scalar_first=scalar_first)

    def as_rotvec(self, degrees=None):
        if self._factory._label!='rotation_nd':
            raise AttributeError('rotation vectors describe rotation arrays')
        return self._array('as_rotvec', (3,), degrees=degrees)

    def as_exp_coords(self):
        if self._factory._label!='rigid_nd':
            raise AttributeError('SE(3) coordinates describe rigid arrays')
        return self._array('as_exp_coords', (6,))

    def as_dual_quat(self, scalar_first=None):
        if self._factory._label!='rigid_nd':
            raise AttributeError('dual quaternions describe rigid arrays')
        return self._array('as_dual_quat', (8,), scalar_first=scalar_first)

    @property
    def translation(self):
        if self._factory._label!='rigid_nd':
            raise AttributeError('translations describe rigid arrays')
        return self._array('translation', (3,))

    @property
    def rotation(self):
        if self._factory._label=='rotation_nd':
            return self.copy()
        # The real quaternion is the rotation; selecting it also keeps the
        # native input within rank fifteen for fourteen batch dimensions.
        return self._interface.rotation_array.from_quat(self.as_dual_quat()[..., :4])

    def copy(self):
        if self._factory._label=='rotation_nd':
            return self._factory.from_quat(self.as_quat())
        return self._factory.from_dual_quat(self.as_dual_quat())

    def inv(self):
        return self._factory._new('inverse', self._handle)

    def __mul__(self, other):
        self._factory._accept(other)
        with ExitStack() as context:
            if self is other:
                other = context.enter_context(other.copy())
            return self._factory._new('compose', self._handle, other._handle)

    def __pow__(self, exponent):
        if self._factory._label!='rigid_nd':
            raise TypeError('the native arbitrary-rank API defines power for rigid transforms')
        return self._factory._new('power', self._handle, exponent)

    def apply(self, points, inverse=None):
        points = _real(points)
        flat, extents = _packed(points)
        shape = np.broadcast_shapes(self.shape, points.shape[:-1])
        count = _count(prod(shape))
        out = _finish(self._factory._raw.apply(**{self._factory._label:self._handle},
            points=flat, points_shape=extents,
            inverse=inverse, n_values1=count, n_values2=3, n_result_shape1=len(shape)))
        actual_shape = tuple(int(v) for v in out['result_shape'][:out['used_result_shape1']])
        if actual_shape != shape or out['used_values1'] != count:
            raise RuntimeError('native broadcast result dimensions disagree with the requested shape')
        return out['values'].reshape(shape+(3,), order='F')

    def __getitem__(self, key):
        shape = self.shape
        key = key if isinstance(key, tuple) else (key,)
        if len(key)!=len(shape):
            raise IndexError('supply one integer coordinate for every batch axis')
        coordinates = []
        for item, extent in zip(key, shape):
            if isinstance(item, (bool, np.bool_)):
                raise TypeError('coordinates must be integers')
            coordinate = index(item)
            coordinate = coordinate+extent if coordinate<0 else coordinate
            if not 0 <= coordinate < extent:
                raise IndexError('transform coordinate out of range')
            coordinates.append(coordinate+1)
        raw = self._factory._raw
        if self._factory._label=='rotation_nd':
            return self._interface._new(True, 'at', self._handle, _shape(coordinates), raw=raw)
        return self._interface.rigid._new(True, 'at', self._handle, _shape(coordinates), raw=raw)


class _ArrayFactory:
    def __init__(self, interface, raw, label):
        self._interface, self._raw, self._label = interface, raw, label

    def _accept(self, value):
        if not isinstance(value, TransformArray) or value._factory is not self:
            raise TypeError('transform array belongs to another family or interface')
        if value.closed:
            raise ValueError('transform array is closed')

    def _new(self, method, *args, **options):
        handle = _finish(getattr(self._interface._owner, self._label+'_create')())['handle']
        try:
            _finish(getattr(self._raw, method)(*args, destination=handle, **options))
            return TransformArray(self, handle)
        except Exception:
            handle.close()
            raise

    def identity(self, shape=()):
        """Construct an array with up to fourteen positive batch axes; () is scalar."""
        return self._new('identity', _shape(shape))

    def _representation(self, method, argument, values, **options):
        if method not in self._raw._specs:
            raise AttributeError('representation is unavailable for this transform family')
        flat, shape = _packed(values)
        return self._new(method, **{argument:flat, argument+'_shape':shape}, **options)

    def from_matrix(self, matrices):
        return self._representation('from_matrix', 'matrices', matrices)

    def from_quat(self, quats, scalar_first=None):
        return self._representation('from_quat', 'quats', quats, scalar_first=scalar_first)

    def from_rotvec(self, rotvecs, degrees=None):
        return self._representation('from_rotvec', 'rotvecs', rotvecs, degrees=degrees)

    def from_exp_coords(self, coords):
        return self._representation('from_exp_coords', 'coords', coords)

    def from_dual_quat(self, dual_quats, scalar_first=None):
        return self._representation('from_dual_quat', 'dual_quats', dual_quats, scalar_first=scalar_first)

    def from_components(self, translations, rotations):
        if self._label!='rigid_nd':
            raise AttributeError('components construct rigid arrays')
        self._interface.rotation_array._accept(rotations)
        flat, shape = _packed(translations)
        return self._new('from_components', translations=flat, translations_shape=shape,
                         rotations=rotations._handle)

    def from_values(self, values, shape):
        """Construct from scalar owners listed in column-major batch order."""
        values = tuple(values)
        rotation = self._label=='rotation_nd'
        for value in values:
            (self._interface._accept if rotation else self._interface.rigid._accept)(value)
            if not value.single:
                raise TypeError('from_values requires scalar owners')
        name = 'rotations' if rotation else 'transforms'
        return self._new('from_'+name, **{name:[v._handle for v in values]}, batch_shape=_shape(shape))


class RotationSpline(_OwnedValue):
    """Owned native cubic attitude spline with extrapolation and body derivatives."""

    def __init__(self, interface, times, rotations):
        interface._accept(rotations)
        if rotations.single:
            raise ValueError('a rotation spline needs a keyframe stack')
        raw = interface._spline_raw
        if raw is None:
            raise RuntimeError('rotation-spline interfaces were not supplied')
        handle = _finish(interface._owner.rotation_spline_create())['handle']
        try:
            with ExitStack() as context:
                keys = [context.enter_context(rotations[i]) for i in range(len(rotations))]
                _finish(raw.from_rotations(_real(times, 1), [r._handle for r in keys], destination=handle))
            super().__init__(interface, handle)
        except Exception:
            handle.close()
            raise

    def __call__(self, times, order=0):
        if isinstance(order, (bool, np.bool_)) or index(order) not in (0, 1, 2):
            raise ValueError('order must be 0, 1 or 2')
        query = _real(times)
        if query.ndim>1:
            raise ValueError('times must be scalar or a vector')
        raw = self._interface._spline_raw
        if query.ndim==0:
            if order==0:
                return self._interface._new(True, 'at', self._handle, float(query), raw=raw)
            method = raw.angular_rate if order==1 else raw.angular_acceleration
            return _finish(method(self._handle, float(query)))['values']
        with ExitStack() as context:
            slots = [context.enter_context(self._interface.rotation.identity()) for _ in query]
            handles = [slot._handle for slot in slots]
            if order==0:
                out = _finish(raw.evaluate_path(self._handle, query, handles))
            else:
                out = _finish(raw.evaluate_path_derivatives(self._handle, query, handles,
                    n_angular_rates1=len(query), n_angular_rates2=3,
                    n_angular_accelerations1=len(query), n_angular_accelerations2=3))
            if out['used_values']!=len(query):
                raise RuntimeError('native spline returned an unexpected orientation count')
            if order:
                return out['angular_rates' if order==1 else 'angular_accelerations']
            return self._interface._from_rotations(slots)


def attach_extended(interface, groups):
    interface._spline_raw = groups.get('spatial_rotation_spline')
    for attribute, label in (('rotation_array', 'rotation_nd'), ('rigid_array', 'rigid_nd')):
        raw = groups.get('spatial_'+label)
        if raw is not None:
            setattr(interface, attribute, _ArrayFactory(interface, raw, label))
