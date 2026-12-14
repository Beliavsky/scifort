# SPDX-License-Identifier: MIT
"""Owned rectilinear interpolation using generated axis and grid adapters."""
from contextlib import contextmanager, ExitStack
import numpy as np
from ._piecewise import _PolynomialOwner, _owner
from ._spatial_transforms import _real
from ._fitpack import _integer
from ._bivariate import _disjoint
from .interpolate import _checked

REGULAR_GRID_GROUPS = ('interpolate_grid_axis', 'interpolate_regular_grid_real',
                       'interpolate_regular_grid_complex', 'interpolate_interpn')


def _samples(axes, values):
    axes = tuple(_real(axis, 1) for axis in axes)
    data = np.asarray(values, dtype=np.complex128 if np.iscomplexobj(values) else np.float64)
    dimension = len(axes)
    if not 1 <= dimension <= 6:
        raise ValueError('regular grids require one through six axes')
    if data.ndim not in (dimension, dimension+1):
        raise ValueError('grid data needs one axis per dimension and optionally one channel axis')
    if data.shape[:dimension] != tuple(len(a) for a in axes):
        raise ValueError('grid data extents must match coordinate lengths')
    shape = data.shape[dimension:]
    if shape and shape[0] < 1:
        raise ValueError('channel extent must be positive')
    return axes, data, shape


@contextmanager
def _axis_handles(groups, axes):
    # Axis records are raw copied data. The native grid constructor validates
    # finiteness, monotonicity, minimum lengths and the cell product.
    with ExitStack() as stack:
        handles = []
        for points in axes:
            handle = _owner(groups, 'grid_axis')
            stack.callback(handle.close)
            _checked(groups['interpolate_grid_axis'].from_values(points, destination=handle))
            handles.append(handle)
        yield handles


def _queries(x, dimension):
    query = _real(x)
    if query.ndim < 1 or query.shape[-1] != dimension:
        raise ValueError('query last extent must equal the grid dimension')
    return query.reshape((-1, dimension), order='F'), query.shape[:-1]


def _outcome(values, code, return_status):
    if return_status:
        return values, int(code)
    if code:
        raise ValueError('regular-grid calculation returned native status '+str(code))
    return values


class RegularGridInterpolator(_PolynomialOwner):
    """Copied real/complex rectilinear samples with explicit native controls.

    Data has one extent per grid axis and optionally one trailing channel extent.
    Query results preserve the leading query shape and that channel extent.
    Use extrapolate=True for edge-cell extrapolation; omitted fill_value retains
    the native NaN default. Native query failures raise unless return_status=True.
    """
    def __init__(self, groups, axes, values, *, method=None, bounds_error=None,
                 fill_value=None, extrapolate=None):
        axes, data, shape = _samples(axes, values)
        family = 'complex' if np.iscomplexobj(data) else 'real'
        label = 'regular_grid_'+family
        self._adopt(groups, label, _owner(groups, label), shape)
        try:
            with _axis_handles(groups, axes) as handles:
                result = self._raw.construct(axes=handles, values=data.ravel(order='F'),
                    values_shape=np.asarray(data.shape, dtype=np.intc), method=method,
                    bounds_error=bounds_error, fill_value=fill_value, extrapolate=extrapolate,
                    destination=self._handle)
            if result.status == 1:
                raise ValueError('invalid grid; native status '+str(result.outputs['native_code']))
            outputs = _checked(result)
            if outputs['native_code']:
                raise ValueError('grid construction returned native status '+str(outputs['native_code']))
        except BaseException:
            self.close()
            raise

    @property
    def dimensions(self):
        return int(_checked(self._raw.dimensions(self._handle))['values'])

    @property
    def channels(self):
        return int(_checked(self._raw.channels(self._handle))['values'])

    def __call__(self, x, *, method=None, nu=None, return_status=False):
        with self._handle._lock:
            points, shape = _queries(x, self.dimensions)
            if nu is not None:
                derivative = np.asarray(nu)
                if derivative.ndim != 1:
                    raise ValueError('nu must be a vector of per-axis derivative orders')
                nu = np.asarray([_integer(v, 'derivative order') for v in derivative], dtype=np.intc)
            outputs = _checked(self._raw.evaluate_many(self._handle, points,
                method=method, nu=nu, n_result1=len(points), n_result2=self.channels))
            values = outputs['values'].reshape(shape+self._data_shape, order='F')
            if not values.shape:
                values = values.item()
            return _outcome(values, outputs['native_code'], return_status)


def interpn(groups, axes, values, x, *, method=None, bounds_error=None,
            fill_value=None, extrapolate=None, return_status=False):
    """Construct/evaluate a temporary native grid; retain partial results on request."""
    axes, data, channel_shape = _samples(axes, values)
    points, shape = _queries(x, len(axes))
    flat, points = _disjoint(data.ravel(order='F'), points)
    family = 'complex' if np.iscomplexobj(data) else 'real'
    channels = channel_shape[0] if channel_shape else 1
    with _axis_handles(groups, axes) as handles:
        outputs = _checked(getattr(groups['interpolate_interpn'], family)(
            axes=handles, values=flat, values_shape=np.asarray(data.shape,dtype=np.intc),
            x=points, method=method, bounds_error=bounds_error, fill_value=fill_value,
            extrapolate=extrapolate, n_result1=len(points), n_result2=channels))
    values = outputs['result'][:int(outputs['used_result1']), :int(outputs['used_result2'])].copy()
    # Failed temporary construction retains the native (nquery,0) result.
    # Do not invent successful channel values or discard its diagnostic.
    if values.shape[1] == channels:
        values = values.reshape(shape+channel_shape, order='F')
        if not values.shape:
            values = values.item()
    return _outcome(values, outputs['native_code'], return_status)
