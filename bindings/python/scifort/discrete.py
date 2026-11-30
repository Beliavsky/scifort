# SPDX-License-Identifier: MIT
"""SciPy parameter spelling for discrete generated probability groups."""
from . import _generated as native


class Hypergeom(native.Hypergeom):
    """Native hypergeom probabilities with SciPy shape parameter names."""

    def pmf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate pmf; real inputs broadcast and numerical NaNs are retained."""
        return super().pmf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def logpmf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate logpmf; real inputs broadcast and numerical NaNs are retained."""
        return super().logpmf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def cdf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate cdf; real inputs broadcast and numerical NaNs are retained."""
        return super().cdf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def sf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate sf; real inputs broadcast and numerical NaNs are retained."""
        return super().sf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def logcdf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate logcdf; real inputs broadcast and numerical NaNs are retained."""
        return super().logcdf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def logsf(self, k, M, n, N, loc=0.0, *, out=None):
        """Evaluate logsf; real inputs broadcast and numerical NaNs are retained."""
        return super().logsf(k, m=M, n=n, draws=N, loc=loc, out=out)

    def ppf(self, q, M, n, N, loc=0.0, *, out=None):
        """Evaluate ppf; real inputs broadcast and numerical NaNs are retained."""
        return super().ppf(q, m=M, n=n, draws=N, loc=loc, out=out)

    def isf(self, q, M, n, N, loc=0.0, *, out=None):
        """Evaluate isf; real inputs broadcast and numerical NaNs are retained."""
        return super().isf(q, m=M, n=n, draws=N, loc=loc, out=out)


class Nhypergeom(native.Nhypergeom):
    """Native nhypergeom probabilities with SciPy shape parameter names."""

    def pmf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate pmf; real inputs broadcast and numerical NaNs are retained."""
        return super().pmf(k, m=M, n=n, r=r, loc=loc, out=out)

    def logpmf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate logpmf; real inputs broadcast and numerical NaNs are retained."""
        return super().logpmf(k, m=M, n=n, r=r, loc=loc, out=out)

    def cdf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate cdf; real inputs broadcast and numerical NaNs are retained."""
        return super().cdf(k, m=M, n=n, r=r, loc=loc, out=out)

    def sf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate sf; real inputs broadcast and numerical NaNs are retained."""
        return super().sf(k, m=M, n=n, r=r, loc=loc, out=out)

    def logcdf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate logcdf; real inputs broadcast and numerical NaNs are retained."""
        return super().logcdf(k, m=M, n=n, r=r, loc=loc, out=out)

    def logsf(self, k, M, n, r, loc=0.0, *, out=None):
        """Evaluate logsf; real inputs broadcast and numerical NaNs are retained."""
        return super().logsf(k, m=M, n=n, r=r, loc=loc, out=out)

    def ppf(self, q, M, n, r, loc=0.0, *, out=None):
        """Evaluate ppf; real inputs broadcast and numerical NaNs are retained."""
        return super().ppf(q, m=M, n=n, r=r, loc=loc, out=out)

    def isf(self, q, M, n, r, loc=0.0, *, out=None):
        """Evaluate isf; real inputs broadcast and numerical NaNs are retained."""
        return super().isf(q, m=M, n=n, r=r, loc=loc, out=out)


class Boltzmann(native.Boltzmann):
    """Native boltzmann probabilities with SciPy shape parameter names."""

    def pmf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate pmf; real inputs broadcast and numerical NaNs are retained."""
        return super().pmf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def logpmf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate logpmf; real inputs broadcast and numerical NaNs are retained."""
        return super().logpmf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def cdf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate cdf; real inputs broadcast and numerical NaNs are retained."""
        return super().cdf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def sf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate sf; real inputs broadcast and numerical NaNs are retained."""
        return super().sf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def logcdf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate logcdf; real inputs broadcast and numerical NaNs are retained."""
        return super().logcdf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def logsf(self, k, lambda_, N, loc=0.0, *, out=None):
        """Evaluate logsf; real inputs broadcast and numerical NaNs are retained."""
        return super().logsf(k, lambda_=lambda_, n=N, loc=loc, out=out)

    def ppf(self, q, lambda_, N, loc=0.0, *, out=None):
        """Evaluate ppf; real inputs broadcast and numerical NaNs are retained."""
        return super().ppf(q, lambda_=lambda_, n=N, loc=loc, out=out)

    def isf(self, q, lambda_, N, loc=0.0, *, out=None):
        """Evaluate isf; real inputs broadcast and numerical NaNs are retained."""
        return super().isf(q, lambda_=lambda_, n=N, loc=loc, out=out)


class Nchypergeom_fisher(native.Nchypergeom_fisher):
    """Native nchypergeom_fisher probabilities with SciPy shape parameter names."""

    def pmf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate pmf; real inputs broadcast and numerical NaNs are retained."""
        return super().pmf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logpmf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logpmf; real inputs broadcast and numerical NaNs are retained."""
        return super().logpmf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def cdf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate cdf; real inputs broadcast and numerical NaNs are retained."""
        return super().cdf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def sf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate sf; real inputs broadcast and numerical NaNs are retained."""
        return super().sf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logcdf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logcdf; real inputs broadcast and numerical NaNs are retained."""
        return super().logcdf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logsf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logsf; real inputs broadcast and numerical NaNs are retained."""
        return super().logsf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def ppf(self, q, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate ppf; real inputs broadcast and numerical NaNs are retained."""
        return super().ppf(q, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def isf(self, q, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate isf; real inputs broadcast and numerical NaNs are retained."""
        return super().isf(q, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)


class Nchypergeom_wallenius(native.Nchypergeom_wallenius):
    """Native nchypergeom_wallenius probabilities with SciPy shape parameter names."""

    def pmf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate pmf; real inputs broadcast and numerical NaNs are retained."""
        return super().pmf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logpmf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logpmf; real inputs broadcast and numerical NaNs are retained."""
        return super().logpmf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def cdf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate cdf; real inputs broadcast and numerical NaNs are retained."""
        return super().cdf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def sf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate sf; real inputs broadcast and numerical NaNs are retained."""
        return super().sf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logcdf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logcdf; real inputs broadcast and numerical NaNs are retained."""
        return super().logcdf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def logsf(self, k, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate logsf; real inputs broadcast and numerical NaNs are retained."""
        return super().logsf(k, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def ppf(self, q, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate ppf; real inputs broadcast and numerical NaNs are retained."""
        return super().ppf(q, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)

    def isf(self, q, M, n, N, odds, loc=0.0, *, out=None):
        """Evaluate isf; real inputs broadcast and numerical NaNs are retained."""
        return super().isf(q, m=M, n=n, draws=N, odds=odds, loc=loc, out=out)


def configure_discrete(api):
    """Install parameter-name adapters on this library owner."""
    api.hypergeom = Hypergeom(api._library)
    api.nhypergeom = Nhypergeom(api._library)
    api.boltzmann = Boltzmann(api._library)
    api.nchypergeom_fisher = Nchypergeom_fisher(api._library)
    api.nchypergeom_wallenius = Nchypergeom_wallenius(api._library)
