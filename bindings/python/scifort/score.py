# SPDX-License-Identifier: MIT
"""SciFort extension: native standardized distribution scores with NumPy broadcasting."""
from ._batch import apply_batch
from .aggregate_scores import AggregateScores


class Scores:
    """Log densities/masses and their derivatives; parameter names follow native routines."""

    def __init__(self, api):
        self._bridge = api.score_batch
        bridge = getattr(api, 'aggregate_scores', None)
        self._aggregate = None if bridge is None else AggregateScores(bridge)

    @property
    def aggregate(self):
        """Native summed log-likelihood gradients for all implemented families."""
        if self._aggregate is None:
            raise AttributeError('This library has no aggregate-score interface')
        return self._aggregate

    def ncf(self, x, dfn, dfd, nc, *, out=None):
        """Standardized noncentral F log density and dfn/dfd/nc/x derivatives."""
        return apply_batch(self._bridge, 'ncf_logpdf_derivatives',
                           dict(x=x, dfn=dfn, dfd=dfd, nc=nc), out)

    def nct(self, z, df, nc, *, out=None):
        """Standardized noncentral t log density and df/nc/z derivatives."""
        return apply_batch(self._bridge, 'nct_logpdf_derivatives',
                           dict(z=z, df=df, nc=nc), out)

    def ncx2(self, x, df, nc, *, out=None):
        """Standardized noncentral chi-square log density and df/nc/x derivatives."""
        return apply_batch(self._bridge, 'ncx2_logpdf_derivatives',
                           dict(x=x, df=df, nc=nc), out)

    def skellam(self, k, mu1, mu2, *, out=None):
        """Unshifted Skellam log mass and derivatives in both Poisson means."""
        return apply_batch(self._bridge, 'skellam_logpmf_derivatives',
                           dict(k=k, mu1=mu1, mu2=mu2), out)

    def nchypergeom_fisher(self, count, m, n, draws, odds, *, out=None):
        """Fisher noncentral hypergeometric log mass and its odds derivative."""
        return apply_batch(self._bridge, 'nchypergeom_fisher_logpmf_derivative_odds',
                           dict(count=count, m=m, n=n, draws=draws, odds=odds), out)

    def nchypergeom_wallenius(self, count, m, n, draws, odds, *, out=None):
        """Wallenius noncentral hypergeometric log mass and its odds derivative."""
        return apply_batch(self._bridge, 'nchypergeom_wallenius_logpmf_derivative_odds',
                           dict(count=count, m=m, n=n, draws=draws, odds=odds), out)

    def gausshyper(self, q, a, b, c, z, *, out=None):
        """Standardized gausshyper log density and native score derivatives."""
        return apply_batch(self._bridge, 'gausshyper_logpdf_derivatives',
                           dict(q=q, a=a, b=b, c=c, z=z), out)

    def genhyperbolic(self, z, p, a, b, *, out=None):
        """Standardized genhyperbolic log density and native score derivatives."""
        return apply_batch(self._bridge, 'genhyperbolic_logpdf_derivatives',
                           dict(z=z, p=p, a=a, b=b), out)

    def geninvgauss(self, z, p, b, *, out=None):
        """Standardized geninvgauss log density and native score derivatives."""
        return apply_batch(self._bridge, 'geninvgauss_logpdf_derivatives',
                           dict(z=z, p=p, b=b), out)

    def norminvgauss(self, z, a, b, *, out=None):
        """Standardized norminvgauss log density and native score derivatives."""
        return apply_batch(self._bridge, 'norminvgauss_logpdf_derivatives',
                           dict(z=z, a=a, b=b), out)

    def landau(self, z, *, out=None):
        """Standardized landau log density and native score derivatives."""
        return apply_batch(self._bridge, 'landau_logpdf_derivatives',
                           dict(z=z), out)

    def ksone(self, x, n, *, out=None):
        """Standardized ksone log density and native score derivatives."""
        return apply_batch(self._bridge, 'ksone_logpdf_derivative',
                           dict(x=x, n=n), out)

    def kstwo(self, z, n, *, out=None):
        """Standardized kstwo log density and native score derivatives."""
        return apply_batch(self._bridge, 'kstwo_logpdf_derivative',
                           dict(z=z, n=n), out)

    def kstwobign(self, z, *, out=None):
        """Standardized kstwobign log density and native score derivatives."""
        return apply_batch(self._bridge, 'kstwobign_logpdf_derivative',
                           dict(z=z), out)

    def irwinhall(self, x, n, *, out=None):
        """Standardized irwinhall log density and native score derivatives."""
        return apply_batch(self._bridge, 'irwinhall_logpdf_derivative',
                           dict(x=x, n=n), out)
