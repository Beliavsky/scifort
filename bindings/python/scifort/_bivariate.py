# SPDX-License-Identifier: MIT
"""Owned tensor-product and spherical splines over generated C interfaces."""
import warnings
import numpy as np
from ._piecewise import _PolynomialOwner, _owner
from ._fitpack import _integer
from ._spatial_transforms import _real
from .interpolate import _checked, _capacity

BIVARIATE_GROUPS = ('interpolate_tck_bivariate', 'interpolate_sphere')


def _disjoint(*arrays):
    """Copy only aliased inputs before the conservative raw buffer checks."""
    result = []
    for array in arrays:
        if any(np.may_share_memory(array, other) for other in result):
            array = np.array(array, copy=True, order='F')
        result.append(array)
    return result


def _orders(dx, dy, spherical):
    names = ('dtheta', 'dphi') if spherical else ('dx', 'dy')
    return {name: None if value is None else _integer(value, 'derivative order')
            for name, value in zip(names, (dx, dy))}


class _SurfaceQueries(_PolynomialOwner):
    _spherical = False

    def __call__(self, x, y, *, dx=None, dy=None, grid=True):
        """Evaluate independent vectors as a grid, or broadcast paired coordinates.

        Grid results always have shape (size(x),size(y)), including scalar
        coordinates. With grid=False, return the broadcast coordinate shape.
        Spherical derivative axes are colatitude then longitude, in radians.
        """
        options = _orders(dx, dy, self._spherical)
        x, y = _real(x), _real(y)
        if grid:
            if x.ndim > 1 or y.ndim > 1:
                raise ValueError('grid coordinates must be scalars or vectors')
            shape = (x.size, y.size)
            name = 'evaluate_grid'
            options.update(n_values1=x.size, n_values2=y.size)
        else:
            x, y = np.broadcast_arrays(x, y)
            shape = x.shape
            name = 'evaluate_points'
            options['n_values1'] = x.size
        x, y = _disjoint(x.ravel(order='F'), y.ravel(order='F'))
        args = (self._handle, x, y) if self._spherical else (x, y, self._handle)
        values = _checked(getattr(self._raw, name)(*args, **options))['values']
        values = values.reshape(shape, order='F')
        return float(values) if not shape else values

    def ev(self, x, y, *, dx=None, dy=None):
        """Evaluate paired coordinates using NumPy broadcasting."""
        return self(x, y, dx=dx, dy=dy, grid=False)


class BivariateTCK(_SurfaceQueries):
    """Copied FITPACK (tx,ty,c,kx,ky); flattened coefficients vary fastest in y."""

    def __init__(self, groups, tx, ty, c, kx, ky):
        self._adopt(groups, 'tck_bivariate', _owner(groups, 'tck_bivariate'), ())
        try:
            tx, ty, c = _disjoint(_real(tx, 1), _real(ty, 1), _real(c, 1))
            _checked(self._raw.from_values(tx, ty, c,
                kx=_integer(kx, 'x degree'), ky=_integer(ky, 'y degree'),
                destination=self._handle))
        except BaseException:
            self.close()
            raise

    @classmethod
    def from_grid(cls, groups, x, y, z, *, kx=None, ky=None):
        handle = _owner(groups, 'tck_bivariate')
        try:
            options = {name: None if degree is None else _integer(degree, name)
                       for name, degree in (('kx', kx), ('ky', ky))}
            x, y, z = _disjoint(_real(x, 1), _real(y, 1), _real(z, 2))
            _checked(groups['interpolate_tck_bivariate'].rect_fit(
                x, y, z, destination=handle, **options))
            return cls.__new__(cls)._adopt(groups, 'tck_bivariate', handle, ())
        except BaseException:
            handle.close()
            raise

    def _field(self, name):
        with self._handle._lock:
            return _capacity(self._raw, name, self._handle)['values']

    @property
    def tx(self):
        return self._field('knots_x')

    @property
    def ty(self):
        return self._field('knots_y')

    @property
    def c(self):
        return self._field('coefficients')

    @property
    def kx(self):
        return _checked(self._raw.degree_x(self._handle))['values']

    @property
    def ky(self):
        return _checked(self._raw.degree_y(self._handle))['values']

    def get_knots(self):
        with self._handle._lock:
            return self.tx, self.ty

    def get_coeffs(self):
        return self.c

    def as_tuple(self):
        with self._handle._lock:
            return self.tx, self.ty, self.c, self.kx, self.ky

    def integral(self, xa, xb, ya, yb):
        """Exact rectangle integral; clip to the domain and preserve bound orientation."""
        return _checked(self._raw.integral(xa, xb, ya, yb, self._handle))['values']

    def _transform(self, name, *args, **options):
        handle = _owner(self._groups, 'tck_bivariate')
        try:
            _checked(getattr(self._raw, name)(self._handle, *args,
                                             destination=handle, **options))
            return BivariateTCK.__new__(BivariateTCK)._adopt(
                self._groups, 'tck_bivariate', handle, ())
        except BaseException:
            handle.close()
            raise

    def partial_derivative(self, dx, dy):
        return self._transform('derivative', _integer(dx, 'x derivative order'),
                               _integer(dy, 'y derivative order'))

    def insert_knot(self, axis, x, *, m=None):
        """Refine native axis 1=x or 2=y without refitting the represented surface."""
        return self._transform('insert_knot', _integer(axis, 'axis'), x,
                               m=None if m is None else _integer(m, 'multiplicity'))


def _pole_flags(value):
    flags = np.asarray(value)
    if flags.dtype.kind not in 'biu' or np.any((flags != 0) & (flags != 1)):
        raise TypeError('pole flags must be booleans or integers zero/one')
    if flags.ndim == 0:
        flags = np.repeat(flags, 2)
    if flags.shape != (2,):
        raise ValueError('pole flags need north and south entries')
    return flags.astype(np.intc)


class SphereSpline(_SurfaceQueries):
    """Cubic spherical fit with explicit ownership and native rank diagnostics."""
    _spherical = True

    @classmethod
    def fit(cls, groups, method, *args, **options):
        for name in ('w', 'pole_values'):
            if options.get(name) is not None:
                options[name] = _real(options[name], 1)
        for name in ('pole_continuity', 'pole_exact', 'pole_flat'):
            if options.get(name) is not None:
                options[name] = _pole_flags(options[name])
        for name in ('ntest', 'npest'):
            if options.get(name) is not None:
                options[name] = _integer(options[name], name)
        array_options = [name for name, value in options.items() if isinstance(value, np.ndarray)]
        packed = _disjoint(*args, *(options[name] for name in array_options))
        args = packed[:len(args)]
        options.update(zip(array_options, packed[len(args):]))
        handle = _owner(groups, 'sphere')
        try:
            outputs = _checked(getattr(groups['interpolate_sphere'], method)(
                *args, destination=handle, **options))
            obj = cls.__new__(cls)._adopt(groups, 'sphere', handle, ())
            obj.native_code = int(outputs.get('native_code', 0))
            if obj.native_code == 2:
                warnings.warn('spherical spline fit is rank deficient; a usable fit was retained',
                              RuntimeWarning, stacklevel=3)
            return obj
        except BaseException:
            handle.close()
            raise

    def get_knots(self):
        with self._handle._lock:
            values = _capacity(self._raw, 'knots', self._handle)
            return values['tt'], values['tp']

    def get_coeffs(self):
        with self._handle._lock:
            return _capacity(self._raw, 'coefficients', self._handle)['values']

    @property
    def rank(self):
        """Numerical rank, or -1 when the native grid solver did not estimate it."""
        return _checked(self._raw.rank(self._handle))['values']

    @property
    def degrees_of_freedom(self):
        return _checked(self._raw.dimension(self._handle))['values']

    @property
    def residual(self):
        return _checked(self._raw.residual(self._handle))['values']

    def get_residual(self):
        return self.residual
