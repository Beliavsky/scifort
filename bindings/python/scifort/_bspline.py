# SPDX-License-Identifier: MIT
"""Owned real B-splines backed by generated native interfaces."""
from operator import index
import numpy as np
from ._spatial_transforms import _real
from ._piecewise import _PolynomialOwner, _owner, PPoly
from .interpolate import _checked, _capacity

BSPLINE_GROUPS = ('interpolate_bspline', 'interpolate_bspline_scalar',
                  'interpolate_bspline_channels', 'interpolate_bspline_conversion')


class BSpline(_PolynomialOwner):
    """Real coefficients with their coefficient axis first and owned native storage."""

    def _attach(self, groups, handle, shape, k, extrapolate, periodic):
        label = 'bspline_channels' if shape else 'bspline_scalar'
        self._adopt(groups, label, handle, shape)
        self._k = k
        self._extrapolate = bool(extrapolate)
        self._periodic = bool(periodic)
        if k is None:
            self._k = (len(self.t)-self.c.shape[0]-1 if shape else
                       _checked(self._raw.degree(handle))['values'])
        return self

    def __init__(self, groups, t, c, k, *, extrapolate=None, periodic=None):
        if isinstance(k, (bool, np.bool_)):
            raise TypeError('spline degree must be an integer')
        k = index(k)
        c = _real(c)
        if c.ndim < 1:
            raise ValueError('coefficients require a coefficient axis')
        shape = c.shape[1:]
        channels = int(np.prod(shape, dtype=object))
        if channels < 1:
            raise ValueError('at least one data channel is required')
        label = 'bspline_channels' if shape else 'bspline_scalar'
        handle = _owner(groups, label)
        self._attach(groups, handle, shape, k,
                     True if extrapolate is None else extrapolate,
                     False if periodic is None else periodic)
        try:
            data = c.reshape((c.shape[0], channels), order='F') if shape else c
            method = 'from_coefficients_' + ('channels' if shape else 'scalar')
            _checked(getattr(groups['interpolate_bspline'], method)(
                _real(t, 1), data, k, extrapolate=extrapolate, periodic=periodic,
                destination=handle))
        except BaseException:
            self.close()
            raise

    @classmethod
    def from_samples(cls, groups, fit_kind, x, y, **options):
        x, y = _real(x, 1), _real(y)
        if y.ndim < 1 or y.shape[0] != len(x):
            raise ValueError('one observation row per sample site is required')
        shape = y.shape[1:]
        channels = int(np.prod(shape, dtype=object))
        if channels < 1:
            raise ValueError('at least one observation channel is required')
        label = 'bspline_channels' if shape else 'bspline_scalar'
        handle = _owner(groups, label)
        result = cls.__new__(cls)
        try:
            data = y.reshape((len(x), channels), order='F') if shape else y
            name = fit_kind + ('_channels' if shape else '_scalar')
            _checked(getattr(groups['interpolate_bspline'], name)(
                x, data, destination=handle, **options))
            result._attach(groups, handle, shape, None, True, False)
            ext = options.get('extrapolate')
            periodic = (fit_kind == 'make_interp_spline' and result.k > 1 and
                        options.get('bc_type') in ('periodic', 3))
            result._periodic = periodic and (True if ext is None else bool(ext))
            result._extrapolate = False if periodic else (True if ext is None else bool(ext))
            return result
        except BaseException:
            handle.close()
            raise

    @property
    def k(self):
        if self.closed:
            raise ValueError('spline is closed')
        return self._k

    @property
    def t(self):
        with self._handle._lock:
            return _capacity(self._raw, 'knots', self._handle)['values']

    @property
    def c(self):
        with self._handle._lock:
            values = _capacity(self._raw, 'coefficients', self._handle)['values']
        return values.reshape((values.shape[0],) + self._data_shape, order='F')

    def __call__(self, x, nu=0):
        if isinstance(nu, (bool, np.bool_)):
            raise TypeError('derivative order must be an integer')
        nu = index(nu)
        if nu < 0:
            raise ValueError('derivative order must be nonnegative')
        x = _real(x)
        options = {}
        if self._data_shape:
            options.update(n_values1=x.size,
                           n_values2=int(np.prod(self._data_shape, dtype=object)))
        method = 'evaluate_vector' if nu == 0 else 'derivative_values_vector'
        if nu:
            options['nu'] = nu
        values = _checked(getattr(self._raw, method)(
            self._handle, x.ravel(order='F'), **options))['values']
        return values.reshape(x.shape + self._data_shape, order='F')

    def integrate(self, a, b):
        options = {'n_values1': int(np.prod(self._data_shape, dtype=object))} if self._data_shape else {}
        values = _checked(self._raw.integrate(self._handle, a, b, **options))['values']
        return np.asarray(values).reshape(self._data_shape, order='F')

    def _transform(self, method, nu):
        # The native multichannel type has no owned calculus methods. Apply the
        # scalar native transform per channel, then construct a shared-basis owner.
        if self._data_shape:
            coefficients, knots = self.c, self.t
            matrix = coefficients.reshape((len(coefficients), -1), order='F')
            transformed = []
            for column in matrix.T:
                with BSpline(self._groups, knots, column, self.k,
                             extrapolate=self._extrapolate, periodic=self._periodic) as source:
                    with source._transform(method, nu) as derived:
                        transformed.append(derived.c)
                        new_knots, new_degree = derived.t, derived.k
                        ext, per = derived._extrapolate, derived._periodic
            data = np.stack(transformed, axis=1).reshape(
                (len(transformed[0]),) + self._data_shape, order='F')
            return BSpline(self._groups, new_knots, data, new_degree, extrapolate=ext, periodic=per)
        handle = _owner(self._groups, self._label)
        try:
            _checked(getattr(self._raw, method)(self._handle, nu=nu, destination=handle))
            ext, per = self._extrapolate, self._periodic
            if method == 'antiderivative':
                ext, per = ext and not per, False
            return BSpline.__new__(BSpline)._attach(
                self._groups, handle, (), None, ext, per)
        except BaseException:
            handle.close()
            raise

    def derivative(self, nu=None):
        return self._transform('derivative_spline', nu)

    def antiderivative(self, nu=None):
        return self._transform('antiderivative', nu)

    def insert_knot(self, x, m=None):
        handle = _owner(self._groups, self._label)
        try:
            _checked(self._raw.insert_knot(self._handle, x, m=m, destination=handle))
            return BSpline.__new__(BSpline)._attach(
                self._groups, handle, self._data_shape, self.k,
                self._extrapolate, self._periodic)
        except BaseException:
            handle.close()
            raise

    def to_ppoly(self, *, extrapolate=None, periodic=None):
        ext = self._extrapolate if extrapolate is None else extrapolate
        per = self._periodic if periodic is None else periodic
        handle = _owner(self._groups, 'ppoly_real')
        try:
            method = 'ppoly_from_channels' if self._data_shape else 'ppoly_from_scalar'
            _checked(getattr(self._groups['interpolate_bspline_conversion'], method)(
                self._handle, extrapolate=ext, periodic=per, destination=handle))
            full = PPoly.__new__(PPoly)._adopt(
                self._groups, 'ppoly_real', handle, self._data_shape)
            # Native conversion exposes every knot interval. Trim exterior knot
            # spans so Python periodic evaluation retains the B-spline base span.
            with full:
                section = slice(self.k, -self.k) if self.k else slice(None)
                return PPoly(self._groups, full.c[:, section], full.x[section],
                             extrapolate=ext, periodic=per)
        except BaseException:
            handle.close()
            raise
