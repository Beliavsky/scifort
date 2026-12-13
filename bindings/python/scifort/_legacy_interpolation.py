# SPDX-License-Identifier: MIT
"""Legacy interpolation and smoothing over generated native adapters."""
import numpy as np
from ._spatial_transforms import _real
from ._piecewise import _PolynomialOwner, _owner, PPoly
from .interpolate import _checked

LEGACY_INTERPOLATION_GROUPS = ('interpolate_legacy', 'interpolate_legacy_real',
                               'interpolate_legacy_complex', 'interpolate_smoothing',
                               'interpolate_piecewise_callbacks')


def _observations(x, y):
    x, y = _real(x, 1), np.asarray(y)
    if y.ndim < 1 or y.shape[0] != len(x):
        raise ValueError('one observation row per sample site is required')
    shape = y.shape[1:]
    channels = int(np.prod(shape, dtype=object))
    if channels < 1:
        raise ValueError('at least one observation channel is required')
    return x, y, shape, channels


class Interp1D(_PolynomialOwner):
    """Owned real/complex interpolation with the observation axis first."""
    def __init__(self, groups, x, y, **options):
        x, y, shape, channels = _observations(x, y)
        kind = 'complex' if np.iscomplexobj(y) else 'real'
        label = 'legacy_' + kind
        self._adopt(groups, label, _owner(groups, label), shape)
        try:
            data = y.reshape((len(x), channels), order='F') if shape else y
            name = 'from_' + kind + ('_matrix' if shape else '_vector')
            _checked(getattr(groups['interpolate_legacy'], name)(
                x, data, destination=self._handle, **options))
        except BaseException:
            self.close()
            raise

    def __call__(self, x):
        query = _real(x)
        channels = int(np.prod(self._data_shape, dtype=object))
        values = _checked(self._raw.evaluate_many(
            self._handle, query.ravel(order='F'), n_values1=query.size,
            n_values2=channels))['values']
        return values.reshape(query.shape + self._data_shape, order='F')


def smoothing_spline(groups, x, y, *, w=None, lam=None, return_penalty=False):
    """Return an owned PPoly and optionally the supplied/GCV penalty per channel."""
    x, y, shape, channels = _observations(x, _real(y))
    data = y.reshape((len(x), channels), order='F') if shape else y
    handle = _owner(groups, 'ppoly_real')
    try:
        name = 'channels' if shape else 'scalar'
        outputs = _checked(getattr(groups['interpolate_smoothing'], name)(
            x, data, w=w, lam=lam, destination=handle))
        result = PPoly.__new__(PPoly)._adopt(groups, 'ppoly_real', handle, shape)
        penalty = outputs['selected_lam']
        if shape:
            penalty = penalty.reshape(shape, order='F')
        return (result, penalty) if return_penalty else result
    except BaseException:
        handle.close()
        raise
