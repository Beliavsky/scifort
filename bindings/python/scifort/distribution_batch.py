# SPDX-License-Identifier: MIT
"""Parameter batches for Poisson-binomial and normal-inverse-gamma families."""
import math

import numpy as np

from ._batch import apply_batch


class PoissonBinomialBatch:
    """SciFort extension: trailing trial axes and broadcast probability/observation batches."""

    def __init__(self, api):
        self._bridge = api.distribution_batch

    def _call(self, method, observation, p, loc, out):
        shape = np.shape(p)
        if shape and shape[-1] >= np.iinfo(np.intc).max:
            raise ValueError('trial count plus probability-table workspace must fit C int')
        name = 'count' if method == 'logpmf_derivative_p' else 'probability' if method in ('ppf', 'isf') else 'k'
        parameters = {name: observation, 'p': p}
        if method != 'logpmf_derivative_p':
            parameters['loc'] = loc
        return apply_batch(self._bridge, 'poisson_binom_'+method, parameters, out)

    def pmf(self, k, p, loc=0., *, out=None):
        """Probability masses; noninteger observations retain the native support convention."""
        return self._call('pmf', k, p, loc, out)

    def logpmf(self, k, p, loc=0., *, out=None):
        """Log probability masses without exponentiating the native log table."""
        return self._call('logpmf', k, p, loc, out)

    def cdf(self, k, p, loc=0., *, out=None):
        """Lower tails; native flooring applies after subtracting loc."""
        return self._call('cdf', k, p, loc, out)

    def sf(self, k, p, loc=0., *, out=None):
        """Upper tails computed by the existing native tail routine."""
        return self._call('sf', k, p, loc, out)

    def logcdf(self, k, p, loc=0., *, out=None):
        """Native logarithmic lower tails."""
        return self._call('logcdf', k, p, loc, out)

    def logsf(self, k, p, loc=0., *, out=None):
        """Native logarithmic upper tails."""
        return self._call('logsf', k, p, loc, out)

    def ppf(self, probability, p, loc=0., *, out=None):
        """Lower-tail quantiles, including the native loc-1 convention at probability zero."""
        return self._call('ppf', probability, p, loc, out)

    def isf(self, probability, p, loc=0., *, out=None):
        """Upper-tail quantiles with the existing native endpoint and jump decisions."""
        return self._call('isf', probability, p, loc, out)

    def logpmf_derivative_p(self, count, p, *, out=None):
        """Unshifted log mass and probability-vector score, with a trailing trial axis."""
        return self._call('logpmf_derivative_p', count, p, None, out)


class NormalInverseGammaBatch:
    """SciFort extension: joint densities and one paired draw per parameter slice."""

    def __init__(self, api):
        self._bridge = api.distribution_batch

    def pdf(self, x, s2, mu=0., lmbda=1., a=1., b=1., *, out=None):
        """Joint density with NumPy broadcasting over both components and parameters."""
        return apply_batch(self._bridge, 'normal_inverse_gamma_pdf',
                           dict(x=x, s2=s2, mu=mu, lmbda=lmbda, a=a, b=b), out)

    def logpdf(self, x, s2, mu=0., lmbda=1., a=1., b=1., *, out=None):
        """Joint log density; native support endpoints and numerical limitations apply."""
        return apply_batch(self._bridge, 'normal_inverse_gamma_logpdf',
                           dict(x=x, s2=s2, mu=mu, lmbda=lmbda, a=a, b=b), out)

    def rvs(self, state, mu=0., lmbda=1., a=1., b=1., *, size=None, out=None):
        """Draw paired x/s2 in Fortran batch order using explicit state.

        size specifies the complete output shape; absent size infers the broadcast
        parameter shape. Invalid parameter slices retain native stream behavior.
        """
        parameters = dict(mu=mu, lmbda=lmbda, a=a, b=b)
        if size is not None:
            if isinstance(size, (bool, np.bool_)):
                raise TypeError('size must be an integer or tuple of integers')
            shape = (size,) if isinstance(size, (int, np.integer)) else size
            if not isinstance(shape, tuple) or len(shape) > 15:
                raise TypeError('size must be an integer or tuple with at most 15 extents')
            maximum = np.iinfo(np.intc).max
            if any(isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) for n in shape):
                raise TypeError('size extents must be integers')
            shape = tuple(int(n) for n in shape)
            if any(n < 0 or n > maximum for n in shape) or math.prod(shape) > maximum:
                raise ValueError('size extents and product must fit nonnegative C int')
            parameters = {name: np.broadcast_to(value, shape) for name, value in parameters.items()}
        return apply_batch(self._bridge, 'normal_inverse_gamma_rvs', parameters, out, state=state)
