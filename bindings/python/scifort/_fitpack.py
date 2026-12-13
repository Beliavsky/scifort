# SPDX-License-Identifier: MIT
"""Owned native FITPACK tuples and explicit caller-owned fitting history."""
from operator import index
import numpy as np
from ._piecewise import _PolynomialOwner, _owner
from ._bspline import BSpline
from ._spatial_transforms import _real
from .interpolate import _checked, _capacity

FITPACK_GROUPS = ('interpolate_fitpack', 'interpolate_tck_scalar',
                  'interpolate_tck_parametric', 'interpolate_tck_state')


def _integer(value, meaning):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(meaning+' must be an integer')
    return index(value)


def _coordinates(x):
    x = _real(x)
    if x.ndim < 2:
        raise ValueError('coordinates need a sample axis and at least one channel axis')
    shape = x.shape[1:]
    channels = int(np.prod(shape, dtype=object))
    if channels < 1:
        raise ValueError('at least one coordinate channel is required')
    return x.reshape((len(x), channels), order='F'), shape


class FitpackContinuation(_PolynomialOwner):
    """Explicit fitting history; share only when native task=1 matching permits it."""
    def __init__(self, groups):
        self._adopt(groups, 'tck_state', _owner(groups, 'tck_state'), ())

    def reset(self):
        _checked(self._raw.reset(self._handle))


class FitpackTCK(_PolynomialOwner):
    """Copied scalar or parametric (t,c,k) storage with native validity checks."""
    def __init__(self, groups, t, c, k, *, parameters=None):
        c, t = _real(c), _real(t, 1)
        k = _integer(k, 'spline degree')
        if c.ndim < 1:
            raise ValueError('coefficients need a coefficient axis')
        shape = c.shape[1:]
        label = 'tck_parametric' if shape else 'tck_scalar'
        if shape:
            channels = int(np.prod(shape, dtype=object))
            if channels < 1 or parameters is None:
                raise ValueError('parametric tuples need nonempty channels and parameter sites')
            data = c.reshape((len(c), channels), order='F')
            extra = dict(u=_real(parameters, 1))
        else:
            if parameters is not None:
                raise ValueError('scalar tuples do not store parameter sites')
            data, extra = c, {}
        self._adopt(groups, label, _owner(groups, label), shape)
        try:
            _checked(self._raw.from_values(t, data, k=k, destination=self._handle, **extra))
        except BaseException:
            self.close()
            raise

    @property
    def t(self):
        with self._handle._lock:
            return _capacity(self._raw, 'knots', self._handle)['values']

    @property
    def c(self):
        with self._handle._lock:
            values = _capacity(self._raw, 'coefficients', self._handle)['values']
            return values.reshape((len(values),)+self._data_shape, order='F')

    @property
    def k(self):
        return _checked(self._raw.degree(self._handle))['values']

    @property
    def parameters(self):
        if self._label != 'tck_parametric':
            raise TypeError('parameter sites belong to parametric tuples')
        with self._handle._lock:
            return _capacity(self._raw, 'parameters', self._handle)['values']

    def as_tuple(self):
        with self._handle._lock:
            return self.t, self.c, self.k

    def __call__(self, x, der=None, *, ext=None):
        query = _real(x)
        if der is not None:
            der = _integer(der, 'derivative order')
        if ext is not None:
            ext = _integer(ext, 'outside-domain policy')
        options = {}
        if self._data_shape:
            options.update(n_values1=query.size,
                           n_values2=int(np.prod(self._data_shape, dtype=object)))
        values = _checked(self._raw.evaluate_array(
            query.ravel(order='F'), self._handle, der=der, ext=ext, **options))['values']
        return values.reshape(query.shape+self._data_shape, order='F')

    def _scalar(self):
        if self._label != 'tck_scalar':
            raise TypeError('this native operation requires a scalar spline tuple')

    def integrate(self, a, b):
        self._scalar()
        return _checked(self._raw.integral(a, b, self._handle))['values']

    def derivatives(self, x):
        self._scalar()
        with self._handle._lock:
            return _capacity(self._raw, 'derivatives', x, self._handle)['values']

    def _derived(self, method, n):
        self._scalar()
        if n is not None:
            n = _integer(n, 'calculus order')
        handle = _owner(self._groups, self._label)
        try:
            _checked(getattr(self._raw, method)(self._handle, n=n, destination=handle))
            return FitpackTCK.__new__(FitpackTCK)._adopt(self._groups, self._label, handle, ())
        except BaseException:
            handle.close()
            raise

    def derivative(self, n=None):
        return self._derived('derivative', n)

    def antiderivative(self, n=None):
        return self._derived('antiderivative', n)

    def to_bspline(self):
        with self._handle._lock:
            return BSpline(self._groups, self.t, self.c, self.k)


def fit_tuple(groups, parametric, x, y=None, *, state=None, **options):
    if state is not None and not isinstance(state, FitpackContinuation):
        raise TypeError('state must be explicit FitpackContinuation history')
    if parametric:
        data, shape = _coordinates(x)
        arguments, label, name = (data,), 'tck_parametric', 'splprep'
    else:
        arguments = (_real(x, 1), _real(y, 1))
        shape, label, name = (), 'tck_scalar', 'splrep'
    handle = _owner(groups, label)
    try:
        name += '_stateless' if state is None else '_stateful'
        if state is not None:
            options['state'] = state._handle
        _checked(getattr(groups['interpolate_fitpack'], name)(
            *arguments, destination=handle, **options))
        return FitpackTCK.__new__(FitpackTCK)._adopt(groups, label, handle, shape)
    except BaseException:
        handle.close()
        raise


def modern_fit(groups, parametric, x, y=None, **options):
    if parametric:
        data, shape = _coordinates(x)
        arguments, label, name = (data,), 'bspline_channels', 'make_splprep'
    else:
        arguments, shape = (_real(x, 1), _real(y, 1)), ()
        label, name = 'bspline_scalar', 'make_splrep'
    handle = _owner(groups, label)
    try:
        raw = groups['interpolate_fitpack']
        outputs = (_capacity(raw, name, *arguments, destination=handle, **options) if parametric
                   else _checked(getattr(raw, name)(*arguments, destination=handle, **options)))
        result = BSpline.__new__(BSpline)._attach(groups, handle, shape, None, True, False)
        # Native modern interpolation wraps periodic degree > 1 fits only at s=0.
        result._periodic = (options.get('bc_type') in ('periodic', 1) and result.k > 1
                            and options.get('s') in (None, 0))
        if parametric:
            count = int(outputs['used_parameters1'])
            return result, outputs['parameters'][:count].copy()
        return result
    except BaseException:
        handle.close()
        raise
