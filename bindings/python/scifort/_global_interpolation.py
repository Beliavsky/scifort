# SPDX-License-Identifier: MIT
"""Owned real/complex global interpolators over generated native adapters."""
from operator import index
import numpy as np
from ._piecewise import _PolynomialOwner
from ._spatial_transforms import _real
from .interpolate import _checked, _capacity

GLOBAL_INTERPOLATION_GROUPS = (
    'interpolate_global_ownership', 'interpolate_barycentric', 'interpolate_global',
    'interpolate_barycentric_real', 'interpolate_barycentric_complex',
    'interpolate_krogh_real', 'interpolate_krogh_complex',
    'interpolate_floater_real', 'interpolate_floater_complex')


def _data(y, *, complex_data=None):
    values = np.asarray(y)
    if values.ndim < 1:
        raise ValueError('data requires a node axis')
    shape = values.shape[1:]
    channels = int(np.prod(shape, dtype=object))
    if channels < 1:
        raise ValueError('at least one data channel is required')
    if complex_data is None:
        complex_data = np.iscomplexobj(values)
    values = (np.asarray(values, dtype=np.complex128) if complex_data else _real(values))
    return values.reshape((values.shape[0], channels), order='F'), shape, complex_data


def _order(value, *, name='derivative order'):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(name+' must be an integer')
    value = index(value)
    if value < 0:
        raise ValueError(name+' must be nonnegative')
    return value


class _GlobalInterpolator(_PolynomialOwner):
    _family = ''

    def __init__(self, groups, x, y, **options):
        x = _real(x, 1)
        values, shape, complex_data = _data(y)
        if len(x) != len(values):
            raise ValueError('one data row per node is required')
        label = self._family + ('_complex' if complex_data else '_real')
        handle = _checked(getattr(groups['interpolate_global_ownership'],label+'_create')())['handle']
        self._adopt(groups, label, handle, shape)
        self._n = len(x)
        try:
            group = 'interpolate_barycentric' if self._family == 'barycentric' else 'interpolate_global'
            _checked(getattr(groups[group], label+'_matrix')(
                x, values, destination=handle, **options))
        except BaseException:
            handle.close()
            raise

    def __enter__(self):
        if self.closed:
            raise ValueError('interpolator is closed')
        return self

    def __copy__(self):
        raise TypeError('construct an independent interpolator explicitly')

    def __reduce_ex__(self, protocol):
        raise TypeError('native interpolator owners cannot be pickled')

    @property
    def nodes(self):
        with self._handle._lock:
            return _capacity(self._raw, 'nodes', self._handle)['values']

    @property
    def channels(self):
        return int(_checked(self._raw.channels(self._handle))['values'])

    def __call__(self, q, nu=None):
        q = _real(q)
        options = {}
        if nu is not None:
            nu = _order(nu)
            if self._family == 'floater':
                if nu:
                    raise TypeError('native Floater-Hormann evaluation has no derivative option')
            else:
                options['nu'] = nu
        with self._handle._lock:
            channels = int(np.prod(self._data_shape, dtype=object))
            values = _checked(self._raw.evaluate(
                self._handle, q.ravel(order='F'), n_values1=q.size,
                n_values2=channels, **options))['values']
            return values.reshape(q.shape+self._data_shape, order='F')


class BarycentricInterpolator(_GlobalInterpolator):
    """Polynomial interpolation with transactional replacement/insertion of data."""
    _family = 'barycentric'

    @property
    def weights(self):
        with self._handle._lock:
            return _capacity(self._raw, 'weights', self._handle)['values']

    def derivative(self, q, nu=None):
        return self(q, 1 if nu is None else nu)

    def set_values(self, y):
        with self._handle._lock:
            values, shape, _ = _data(y, complex_data=self._label.endswith('_complex'))
            if len(values) != self._n:
                raise ValueError('replacement data must retain the node count')
            _checked(self._raw.set_values(self._handle, values))
            self._data_shape = shape

    def add_nodes(self, xnew, ynew):
        xnew = _real(xnew, 1)
        with self._handle._lock:
            values, shape, _ = _data(ynew, complex_data=self._label.endswith('_complex'))
            if shape != self._data_shape or len(xnew) != len(values):
                raise ValueError('new data must match the added nodes and existing channel shape')
            _checked(self._raw.add_nodes(self._handle, xnew, values))
            self._n += len(xnew)


class KroghInterpolator(_GlobalInterpolator):
    """Confluent polynomial interpolation; repeated nodes supply successive derivatives."""
    _family = 'krogh'

    def derivative(self, q, nu=None):
        return self(q, 1 if nu is None else nu)

    def derivatives(self, q, der=None):
        q = _real(q)
        with self._handle._lock:
            count = self._n if der is None else _order(der, name='derivative count')
            values = _checked(self._raw.derivatives(
                self._handle, q.ravel(order='F'), der=der,
                n_values1=count, n_values2=q.size,
                n_values3=int(np.prod(self._data_shape,dtype=object))))['values']
            return values.reshape((count,)+q.shape+self._data_shape, order='F')


class FloaterHormannInterpolator(_GlobalInterpolator):
    """Rational barycentric interpolation; native default local degree is three."""
    _family = 'floater'

    @property
    def weights(self):
        with self._handle._lock:
            return _capacity(self._raw, 'weights', self._handle)['values']

    @property
    def degree(self):
        return int(_checked(self._raw.degree(self._handle))['values'])


def interpolate(groups, family, x, y, q, nu=None):
    q = _real(q)
    y = np.asarray(y)
    if y.ndim != 1:
        raise ValueError('native interpolation convenience requires vector data')
    kind = 'complex' if np.iscomplexobj(y) else 'real'
    group = 'interpolate_barycentric' if family == 'barycentric' else 'interpolate_global'
    options = {} if nu is None else {'nu': _order(nu)}
    values = _capacity(groups[group], family+'_interpolate_'+kind,
                       _real(x,1), y, q.ravel(order='F'), **options)['values']
    return values.reshape(q.shape, order='F')
