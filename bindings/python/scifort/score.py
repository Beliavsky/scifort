# SPDX-License-Identifier: MIT
"""SciFort extension: native standardized distribution scores with NumPy broadcasting."""
from ._batch import apply_batch


class Scores:
    """Log densities/masses and their derivatives; parameter names follow native routines."""

    def __init__(self, api):
        self._bridge = api.score_batch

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
