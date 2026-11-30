# SPDX-License-Identifier: MIT
"""SciPy spelling for the exponentially modified normal shape parameter."""
from ._generated import Exponnorm as GeneratedExponnorm


class Exponnorm(GeneratedExponnorm):
    """Expose required shape K while retaining the generated native k interface."""

    def pdf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate density with broadcastable exponential-to-normal scale ratio K."""
        return super().pdf(x, k=K, loc=loc, scale=scale, out=out)

    def logpdf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate log density with broadcastable positive shape K."""
        return super().logpdf(x, k=K, loc=loc, scale=scale, out=out)

    def cdf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate the lower-tail probability with broadcastable positive shape K."""
        return super().cdf(x, k=K, loc=loc, scale=scale, out=out)

    def sf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate the upper-tail probability with broadcastable positive shape K."""
        return super().sf(x, k=K, loc=loc, scale=scale, out=out)

    def logcdf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate the lower log tail with broadcastable positive shape K."""
        return super().logcdf(x, k=K, loc=loc, scale=scale, out=out)

    def logsf(self, x, K, loc=0.0, scale=1.0, *, out=None):
        """Evaluate the upper log tail with broadcastable positive shape K."""
        return super().logsf(x, k=K, loc=loc, scale=scale, out=out)

    def ppf(self, q, K, loc=0.0, scale=1.0, *, out=None):
        """Invert a lower-tail probability with broadcastable positive shape K."""
        return super().ppf(q, k=K, loc=loc, scale=scale, out=out)

    def isf(self, q, K, loc=0.0, scale=1.0, *, out=None):
        """Invert an upper-tail probability with broadcastable positive shape K."""
        return super().isf(q, k=K, loc=loc, scale=scale, out=out)
