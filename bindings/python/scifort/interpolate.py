# SPDX-License-Identifier: MIT
"""Interpolation conveniences over generated C interfaces."""
import numpy as np
from ._spatial_transforms import _real

INTERPOLATE_GROUPS = ('interpolate_scattered_ownership',
                      'interpolate_rbf_real', 'interpolate_rbf_complex')


def _checked(result):
    if result.status:
        raise ValueError('native interpolation call failed: status '+str(result.status))
    return result.outputs


class RBFInterpolator:
    """Owned native RBF fit with row-oriented sites and arbitrary data channels.

    Construct with ``lib.interpolate.rbf_interpolator(y, d, ...)``. Query arrays
    have trailing coordinate dimension; results preserve query and data batch
    shapes. Close explicitly or use a context manager. Kernels and polynomial
    degrees follow the native RBF contract (degrees -1 through 5).
    """
    def __init__(self, groups, y, d, **options):
        y = _real(y, 2)
        d = np.asarray(d)
        if d.ndim < 1 or d.shape[0] != y.shape[0]:
            raise ValueError('data needs one row per observation')
        self._dimension = y.shape[1]
        self._data_shape = d.shape[1:]
        channels = int(np.prod(self._data_shape, dtype=object))
        if channels < 1:
            raise ValueError('data needs at least one channel')
        kind = 'complex' if np.iscomplexobj(d) else 'real'
        self._raw = groups['interpolate_rbf_'+kind]
        owner = groups['interpolate_scattered_ownership']
        self._handle = _checked(getattr(owner, 'rbf_'+kind+'_create')())['handle']
        try:
            # Keep Fortran column-major ordering consistent when flattening channels.
            values = d.reshape((len(d), channels), order='F')
            _checked(self._raw.from_matrix(y, values, destination=self._handle, **options))
        except BaseException:
            self.close()
            raise

    @property
    def closed(self):
        return self._handle.closed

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
        x = _real(x)
        if x.ndim < 1 or x.shape[-1] != self._dimension:
            raise ValueError('query trailing extent must match the coordinate dimension')
        batch = x.shape[:-1]
        points = x.reshape((-1, self._dimension), order='F')
        channels = int(np.prod(self._data_shape, dtype=object))
        result = _checked(self._raw.evaluate_many(
            self._handle, points, n_values1=len(points), n_values2=channels))
        return result['values'].reshape(batch+self._data_shape, order='F')


class Interpolation:
    def __init__(self, groups):
        self._groups = groups

    def rbf_interpolator(self, y, d, **options):
        """Fit real/complex RBF data; options are kernel, epsilon, degree,
        smoothing or smoothing_values, and neighbors. Matern kernels are
        SciFort extensions. Default thin_plate_spline needs no epsilon.
        """
        return RBFInterpolator(self._groups, y, d, **options)
