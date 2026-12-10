# SPDX-License-Identifier: MIT
"""Named and caller-PPF probability plots above generated interfaces."""


class ProbabilityPlots:
    """Probability plots and PPCC searches/grids with optional scalar PPF callbacks.

    ppf(probability, params) returns a real scalar. params is an owned read-only
    vector: caller-defined for probplot, one candidate shape for PPCC methods.
    Named methods retain their existing integer IDs, results and status codes.
    """

    def __init__(self, named, callbacks):
        self._named = named
        self._callbacks = callbacks
        self._library = named._library

    def _callback(self, name, function, *args, **kwargs):
        if not callable(function):
            raise TypeError('ppf must be callable')
        return getattr(self._callbacks,name)(*args,ppf_func=function,**kwargs)

    def probplot(self, x, params=(), distribution=1, fit=1, *, ppf=None, out=None):
        """Return quantiles, sorted observations and optional line-fit summaries.

        params has unrestricted length for a custom PPF. distribution is ignored
        when ppf is supplied; otherwise the existing named-family contract applies.
        """
        if ppf is None:
            return self._named.probplot(x,params,distribution=distribution,fit=fit,out=out)
        return self._callback('probplot',ppf,x,params,fit=fit,out=out)

    def ppcc_max(self, x, bracket=(), distribution=6, *, ppf=None, out=None):
        """Search a shape maximizing native probability-plot correlation.

        An empty/two-point bracket expands; a three-point bracket fixes the outer
        limits. Native search behavior and convergence limitations are retained.
        """
        if ppf is None:
            return self._named.ppcc_max(x,bracket,distribution=distribution,out=out)
        return self._callback('ppcc_max',ppf,x,bracket,out=out)

    def ppcc_plot(self, x, lower, upper, distribution=6, *, g=80, ppf=None, out=None):
        """Evaluate native correlations on g shape points, including empty grids."""
        if ppf is None:
            return self._named.ppcc_plot(x,lower,upper,distribution=distribution,g=g,out=out)
        return self._callback('ppcc_plot',ppf,x,lower,upper,g=g,out=out)

    def boxcox_normplot(self, x, lower, upper, *, g=80, out=None):
        """Delegate to the existing named Box-Cox normality-plot interface."""
        return self._named.boxcox_normplot(x,lower,upper,g=g,out=out)

    def yeojohnson_normplot(self, x, lower, upper, *, g=80, out=None):
        """Delegate to the existing named Yeo-Johnson normality-plot interface."""
        return self._named.yeojohnson_normplot(x,lower,upper,g=g,out=out)
