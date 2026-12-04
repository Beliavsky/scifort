# SPDX-License-Identifier: MIT
"""Batched native normal fitting and normal/Student t marginal parameters."""
import numpy as np

from ._batch import apply_batch


class MultivariateParameters:
    """SciFort extension: broadcast batch axes with trailing observation/event axes.

    Return per-slice native statuses alongside parameters. A successful call
    status means all slices were processed; inspect point_status before use.
    """

    def __init__(self, api):
        self._bridge = api.multivariate_parameters_batch

    def _apply(self, name, parameters, out):
        return apply_batch(self._bridge, name, parameters, out, dimension_order=(('m', 'n'),))

    def normal_fit(self, data, *, fixed_mean=None, fixed_cov=None, out=None):
        """Fit row observations: data has trailing shape (observations, variables).

        Optional fixed parameters broadcast with data batches. Covariance uses
        the maximum-likelihood divisor, including when the mean is fixed.
        """
        data = np.asarray(data)
        if data.ndim < 2:
            raise ValueError('data needs trailing observation and variable axes')
        return self._apply('normal_fit', dict(data=np.swapaxes(data, -1, -2),
                           fixed_mean=fixed_mean, fixed_cov=fixed_cov), out)

    def normal_marginal(self, dimensions, mean, cov, *, out=None):
        """Select normal parameters with trailing zero-based integer index lists."""
        return self._apply('normal_marginal', dict(dimensions=dimensions, mean=mean, cov=cov), out)

    def t_marginal(self, dimensions, loc, shape, *, out=None):
        """Select Student t location/shape; retain the original degrees of freedom."""
        return self._apply('t_marginal', dict(dimensions=dimensions, loc=loc, shape=shape), out)
