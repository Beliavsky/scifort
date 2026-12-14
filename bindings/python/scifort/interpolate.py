# SPDX-License-Identifier: MIT
"""Interpolation conveniences over generated C interfaces."""
import numpy as np
import warnings
from ._spatial_transforms import _real

RBF_GROUPS = ('interpolate_scattered_ownership', 'interpolate_rbf_real', 'interpolate_rbf_complex')
SCATTERED_GROUPS = tuple('interpolate_'+family+'_'+kind
                        for family in ('nearest','linear','clough') for kind in ('real','complex'))+(
    'interpolate_griddata','interpolate_griddata_cubic','interpolate_delaunay')
INTERPOLATE_GROUPS = RBF_GROUPS+SCATTERED_GROUPS


def _checked(result):
    if result.status:
        raise ValueError('native interpolation call failed: status '+str(result.status))
    return result.outputs


def _capacity(raw, name, *args, **options):
    method = getattr(raw, name)
    result = method(*args, **options)
    if result.status == 9:
        sizes = {key.replace('used_', 'n_', 1):int(value)
                 for key,value in result.outputs.items() if key.startswith('used_')}
        if sizes:
            result = method(*args, **options, **sizes)
    return _checked(result)


def _data(points, data):
    points = _real(points, 2)
    data = np.asarray(data)
    if points.shape[1] < 1 or data.ndim < 1 or data.shape[0] != len(points):
        raise ValueError('data needs one row per observation and at least one coordinate')
    shape = data.shape[1:]
    channels = int(np.prod(shape, dtype=object))
    if channels < 1:
        raise ValueError('data needs at least one channel')
    return points, data.reshape((len(data),channels), order='F'), shape


def _queries(x, dimension):
    x = _real(x)
    if x.ndim < 1 or x.shape[-1] != dimension:
        raise ValueError('query trailing extent must match the coordinate dimension')
    return x.reshape((-1,dimension), order='F'), x.shape[:-1]


class _OwnedInterpolator:
    """Shared lifetime and shape handling for generated interpolation owners."""
    def __init__(self, groups, family, y, d, **options):
        y, values, self._data_shape = _data(y,d)
        self._dimension = y.shape[1]
        kind = 'complex' if np.iscomplexobj(values) else 'real'
        label = family+'_'+kind
        self._raw = groups['interpolate_'+label]
        owner = groups['interpolate_scattered_ownership']
        self._handle = _checked(getattr(owner, label+'_create')())['handle']
        try:
            result = _checked(self._raw.from_matrix(y, values, destination=self._handle, **options))
            self._construction_status = int(result.get('native_code',0))
        except BaseException:
            self.close()
            raise

    @property
    def closed(self):
        return self._handle.closed

    @property
    def valid(self):
        return False if self.closed else bool(_checked(self._raw.valid(self._handle))['values'])

    @property
    def construction_status(self):
        return self._construction_status

    def close(self):
        self._handle.close()

    def __enter__(self):
        if self.closed:
            raise ValueError('interpolator is closed')
        return self

    def __exit__(self, *args):
        self.close()

    def __copy__(self):
        raise TypeError('construct an independent interpolator explicitly')

    def __deepcopy__(self, memo):
        return self.__copy__()

    def __reduce_ex__(self, protocol):
        raise TypeError('native interpolators cannot be pickled')

    def __call__(self, x):
        points, batch = _queries(x,self._dimension)
        channels = int(np.prod(self._data_shape, dtype=object))
        result = _checked(self._raw.evaluate_many(
            self._handle, points, n_values1=len(points), n_values2=channels))
        return result['values'].reshape(batch+self._data_shape, order='F')


class RBFInterpolator(_OwnedInterpolator):
    """Owned native RBF fit; construct with lib.interpolate.rbf_interpolator.

    Sites are rows; queries have a trailing coordinate dimension. Results
    preserve query and data batch shapes. Native degrees range from -1 to 5.
    Use close() or a context manager to release the fit.
    """
    def __init__(self, groups, y, d, **options):
        super().__init__(groups,'rbf',y,d,**options)


class NearestNDInterpolator(_OwnedInterpolator):
    """Owned nearest-neighbor fit in any positive coordinate dimension."""
    def __init__(self, groups, points, values, **options):
        super().__init__(groups,'nearest',points,values,**options)


class _SimplicialInterpolator(_OwnedInterpolator):
    @property
    def simplices(self):
        """Copied simplex rows with zero-based observation indices."""
        return _capacity(self._raw,'simplices',self._handle)['values'].T-1


class LinearNDInterpolator(_SimplicialInterpolator):
    """Owned linear fit; supplied simplex rows use zero-based site indices."""
    def __init__(self, groups, points, values, **options):
        if options.get('simplices') is not None:
            simplices = np.asarray(options['simplices'])
            if simplices.ndim != 2 or simplices.dtype.kind not in 'iu':
                raise TypeError('simplices must be an integer matrix of vertex rows')
            if np.any(simplices < 0) or np.any(simplices >= len(points)):
                raise ValueError('simplex vertex outside the observation range')
            if len(points) > np.iinfo(np.intc).max:
                raise ValueError('observation count exceeds native index range')
            options['simplices'] = np.asarray(simplices.T,dtype=np.intc)+1
        super().__init__(groups,'linear',points,values,**options)


class CloughTocher2DInterpolator(_SimplicialInterpolator):
    """Owned planar cubic fit; construction_status=3 preserves a usable fit."""
    def __init__(self, groups, points, values, **options):
        super().__init__(groups,'clough',points,values,**options)

    @property
    def converged(self):
        return bool(_checked(self._raw.converged(self._handle))['values'])


class Interpolation:
    def __init__(self, groups):
        self._groups = groups

    def interp1d(self, x, y, **options):
        return Interp1D(self._groups, x, y, **options)

    def make_smoothing_spline(self, x, y, *, w=None, lam=None, return_penalty=False):
        return smoothing_spline(self._groups, x, y, w=w, lam=lam,
                                return_penalty=return_penalty)

    def fitpack_tck(self, t, c, k, *, parameters=None):
        return FitpackTCK(self._groups, t, c, k, parameters=parameters)

    def fitpack_continuation(self):
        return FitpackContinuation(self._groups)

    def splrep(self, x, y, *, state=None, **options):
        return fit_tuple(self._groups, False, x, y, state=state, **options)

    def splprep(self, x, *, state=None, **options):
        return fit_tuple(self._groups, True, x, state=state, **options)

    def make_splrep(self, x, y, **options):
        return modern_fit(self._groups, False, x, y, **options)

    def make_splprep(self, x, **options):
        return modern_fit(self._groups, True, x, **options)

    def splev(self, x, tck, *, der=None, ext=None):
        return tck(x, der=der, ext=ext)

    def splint(self, a, b, tck):
        return tck.integrate(a, b)

    def splder(self, tck, n=None):
        return tck.derivative(n)

    def splantider(self, tck, n=None):
        return tck.antiderivative(n)

    def spalde(self, x, tck):
        return tck.derivatives(x)

    def barycentric_interpolator(self, x, y):
        return BarycentricInterpolator(self._groups, x, y)

    def bivariate_tck(self, tx, ty, c, kx, ky):
        return BivariateTCK(self._groups, tx, ty, c, kx, ky)

    def aaa(self, x, y, **options):
        return AAA(self._groups, x, y, **options)

    def regular_grid_interpolator(self, axes, values, **options):
        return RegularGridInterpolator(self._groups, axes, values, **options)

    def interpn(self, axes, values, x, **options):
        return regular_interpn(self._groups, axes, values, x, **options)

    def rect_bivariate_spline(self, x, y, z, **options):
        """Native exact rectangular-grid fit; no smoothing parameter is accepted."""
        return BivariateTCK.from_grid(self._groups, x, y, z, **options)

    def bisplev(self, x, y, tck, *, dx=None, dy=None, grid=True):
        return tck(x, y, dx=dx, dy=dy, grid=grid)

    def bisplev_points(self, x, y, tck, *, dx=None, dy=None):
        return tck.ev(x, y, dx=dx, dy=dy)

    def bispline_integral(self, xa, xb, ya, yb, tck):
        return tck.integral(xa, xb, ya, yb)

    def smooth_sphere_bivariate_spline(self, theta, phi, r, **options):
        return SphereSpline.fit(self._groups, 'smooth_fit',
                                _real(theta, 1), _real(phi, 1), _real(r, 1), **options)

    def lsq_sphere_bivariate_spline(self, theta, phi, r, tt, tp, **options):
        return SphereSpline.fit(self._groups, 'lsq_fit', _real(theta, 1), _real(phi, 1),
                                _real(r, 1), _real(tt, 1), _real(tp, 1), **options)

    def rect_sphere_bivariate_spline(self, u, v, r, **options):
        return SphereSpline.fit(self._groups, 'rect_fit',
                                _real(u, 1), _real(v, 1), _real(r, 2), **options)

    def krogh_interpolator(self, x, y):
        return KroghInterpolator(self._groups, x, y)

    def floater_hormann_interpolator(self, x, y, *, d=None):
        return FloaterHormannInterpolator(self._groups, x, y, d=d)

    def barycentric_interpolate(self, x, y, q, *, nu=None):
        return global_interpolate(self._groups, 'barycentric', x, y, q, nu)

    def krogh_interpolate(self, x, y, q, *, nu=None):
        return global_interpolate(self._groups, 'krogh', x, y, q, nu)

    def bspline(self, t, c, k, **options):
        return BSpline(self._groups, t, c, k, **options)

    def make_interp_spline(self, x, y, **options):
        return BSpline.from_samples(self._groups, 'make_interp_spline', x, y, **options)

    def make_lsq_spline(self, x, y, t, **options):
        return BSpline.from_samples(self._groups, 'make_lsq_spline', x, y, t=t, **options)

    def lsq_univariate_spline(self, x, y, t, **options):
        return BSpline.from_samples(self._groups, 'lsq_univariate_spline', x, y, t=t, **options)

    def interpolated_univariate_spline(self, x, y, **options):
        return BSpline.from_samples(self._groups, 'interpolated', x, y, **options)

    def bspline_design_matrix(self, x, t, k, *, extrapolate=None):
        return _capacity(self._groups['interpolate_bspline'], 'design_matrix',
                         _real(x, 1), _real(t, 1), k, extrapolate=extrapolate)['values']

    def rbf_interpolator(self, y, d, **options):
        """Fit real/complex RBF data; options are kernel, epsilon, degree,
        smoothing or smoothing_values, and neighbors. Matern kernels are
        SciFort extensions. Default thin_plate_spline needs no epsilon.
        """
        return RBFInterpolator(self._groups, y, d, **options)

    def cubic_spline(self,x,y,**options):
        return CubicInterpolator(self._groups,'spline',x,y,**options)

    def pchip_interpolator(self,x,y,**options):
        return CubicInterpolator(self._groups,'pchip',x,y,**options)

    def akima1d_interpolator(self,x,y,**options):
        return CubicInterpolator(self._groups,'akima',x,y,**options)

    def cubic_hermite_spline(self,x,y,dydx,**options):
        return CubicInterpolator(self._groups,'hermite',x,y,dydx=dydx,**options)

    def pchip_interpolate(self,x,y,z,*,order=None,extrapolate=None):
        z=_real(z)
        values=_checked(self._groups['interpolate_cubic'].pchip_interpolate_array(
            x,y,z.ravel(order='F'),order=order,extrapolate=extrapolate))['values']
        return values.reshape(z.shape,order='F')

    def ppoly(self,c,x,**options):return PPoly(self._groups,c,x,**options)

    def bpoly(self,c,x,**options):return BPoly(self._groups,c,x,**options)

    def bpoly_from_derivatives(self,x,derivatives,**options):
        return from_derivatives(self._groups,x,derivatives,**options)

    def nearest_nd_interpolator(self, points, values, **options):
        return NearestNDInterpolator(self._groups,points,values,**options)

    def linear_nd_interpolator(self, points, values, **options):
        return LinearNDInterpolator(self._groups,points,values,**options)

    def clough_tocher_2d_interpolator(self, points, values, **options):
        return CloughTocher2DInterpolator(self._groups,points,values,**options)

    def delaunay(self, points):
        """Native 2D-5D Delaunay simplex rows with zero-based site indices."""
        return _capacity(self._groups['interpolate_delaunay'],'delaunay_nd',
                         _real(points,2))['simplices'].T-1

    def griddata(self, points, values, xi, *, method='linear', fill_value=None, rescale=None):
        """Nearest, linear or planar cubic grid interpolation preserving channel shapes.

        A usable cubic result with unconverged gradient estimation emits a
        RuntimeWarning; flat group calls expose its native_code instead.
        """
        points, data, shape = _data(points,values)
        queries, batch = _queries(xi,points.shape[1])
        kind = 'complex' if np.iscomplexobj(data) else 'real'
        raw = self._groups['interpolate_griddata_cubic']
        result = _checked(getattr(raw,kind+'_matrix')(
            points,data,queries,method=method,fill_value=fill_value,rescale=rescale,
            n_values1=len(queries),n_values2=data.shape[1]))
        if result['native_code'] == 3:
            warnings.warn('cubic interpolation gradient estimation did not converge',
                          RuntimeWarning,stacklevel=2)
        return result['values'].reshape(batch+shape,order='F')


from ._piecewise import POLYNOMIAL_GROUPS, PPoly, BPoly, CubicInterpolator, from_derivatives
INTERPOLATE_GROUPS += POLYNOMIAL_GROUPS
from ._bspline import BSPLINE_GROUPS, BSpline
INTERPOLATE_GROUPS += BSPLINE_GROUPS
from ._global_interpolation import (
    GLOBAL_INTERPOLATION_GROUPS, BarycentricInterpolator, KroghInterpolator,
    FloaterHormannInterpolator, interpolate as global_interpolate)
INTERPOLATE_GROUPS += GLOBAL_INTERPOLATION_GROUPS
from ._legacy_interpolation import LEGACY_INTERPOLATION_GROUPS, Interp1D, smoothing_spline
INTERPOLATE_GROUPS += LEGACY_INTERPOLATION_GROUPS
from ._fitpack import FITPACK_GROUPS, FitpackTCK, FitpackContinuation, fit_tuple, modern_fit
INTERPOLATE_GROUPS += FITPACK_GROUPS
from ._bivariate import BIVARIATE_GROUPS, BivariateTCK, SphereSpline
INTERPOLATE_GROUPS += BIVARIATE_GROUPS
from ._aaa import AAA_GROUPS, AAA
INTERPOLATE_GROUPS += AAA_GROUPS
from ._regular_grid import REGULAR_GRID_GROUPS, RegularGridInterpolator, interpn as regular_interpn
INTERPOLATE_GROUPS += REGULAR_GRID_GROUPS
