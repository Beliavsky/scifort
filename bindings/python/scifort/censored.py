# SPDX-License-Identifier: MIT
"""Copied-data likelihoods with the native SciFort censoring conventions."""
import numpy as np
from ._runtime import Distribution


class CensoredLikelihoods:
    """Censored likelihoods for 29 reviewed distribution families."""

    def __init__(self, api):
        self._bridge = api.censored_bridge

    def _evaluate(self, method, uncensored, left, right, interval, parameters):
        arrays = []
        for name, values in (('uncensored', uncensored), ('left', left), ('right', right)):
            array = Distribution._real_array([] if values is None else values, name)
            if array.ndim != 1:
                raise ValueError(f'{name} must be a vector')
            arrays.append(array)
        bounds = Distribution._real_array(np.empty((0, 2)) if interval is None else interval,
                                          'interval')
        if bounds.shape == (0,):
            bounds = bounds.reshape(0, 2)
        if bounds.ndim != 2 or bounds.shape[1] != 2:
            raise ValueError('interval must have shape (n_interval, 2)')
        arrays.extend((bounds[:, 0], bounds[:, 1]))
        # Read-only aliases are harmless mathematically; supply disjoint C buffers.
        for index, array in enumerate(arrays):
            if any(np.may_share_memory(array, previous) for previous in arrays[:index]):
                arrays[index] = array.copy()
        result = getattr(self._bridge, method)(*arrays, **parameters)
        if result.status:
            raise ValueError(f'Censored likelihood failed: status {result.status}')
        return float(result.outputs['value'])

    def normal_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate normal log likelihood; empty data contributes zero."""
        return self._evaluate('normal_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def normal_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate normal negative log likelihood; empty data contributes zero."""
        return self._evaluate('normal_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def exponential_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponential log likelihood; empty data contributes zero."""
        return self._evaluate('exponential_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def exponential_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponential negative log likelihood; empty data contributes zero."""
        return self._evaluate('exponential_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def weibull_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate weibull log likelihood; empty data contributes zero."""
        return self._evaluate('weibull_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def weibull_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate weibull negative log likelihood; empty data contributes zero."""
        return self._evaluate('weibull_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def lognormal_loglikelihood(self, uncensored=None, *, s, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate lognormal log likelihood; empty data contributes zero."""
        return self._evaluate('lognormal_loglikelihood', uncensored, left, right, interval,
                              dict(s=s, loc=loc, scale=scale))

    def lognormal_nnlf(self, uncensored=None, *, s, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate lognormal negative log likelihood; empty data contributes zero."""
        return self._evaluate('lognormal_nnlf', uncensored, left, right, interval,
                              dict(s=s, loc=loc, scale=scale))

    def gamma_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gamma log likelihood; empty data contributes zero."""
        return self._evaluate('gamma_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def gamma_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gamma negative log likelihood; empty data contributes zero."""
        return self._evaluate('gamma_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def beta_loglikelihood(self, uncensored=None, *, a, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate beta log likelihood; empty data contributes zero."""
        return self._evaluate('beta_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def beta_nnlf(self, uncensored=None, *, a, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate beta negative log likelihood; empty data contributes zero."""
        return self._evaluate('beta_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def logistic_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate logistic log likelihood; empty data contributes zero."""
        return self._evaluate('logistic_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def logistic_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate logistic negative log likelihood; empty data contributes zero."""
        return self._evaluate('logistic_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def laplace_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate laplace log likelihood; empty data contributes zero."""
        return self._evaluate('laplace_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def laplace_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate laplace negative log likelihood; empty data contributes zero."""
        return self._evaluate('laplace_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def cauchy_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate cauchy log likelihood; empty data contributes zero."""
        return self._evaluate('cauchy_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def cauchy_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate cauchy negative log likelihood; empty data contributes zero."""
        return self._evaluate('cauchy_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def rayleigh_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rayleigh log likelihood; empty data contributes zero."""
        return self._evaluate('rayleigh_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def rayleigh_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rayleigh negative log likelihood; empty data contributes zero."""
        return self._evaluate('rayleigh_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halfnorm_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfnorm log likelihood; empty data contributes zero."""
        return self._evaluate('halfnorm_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halfnorm_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfnorm negative log likelihood; empty data contributes zero."""
        return self._evaluate('halfnorm_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halfcauchy_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfcauchy log likelihood; empty data contributes zero."""
        return self._evaluate('halfcauchy_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halfcauchy_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfcauchy negative log likelihood; empty data contributes zero."""
        return self._evaluate('halfcauchy_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halflogistic_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halflogistic log likelihood; empty data contributes zero."""
        return self._evaluate('halflogistic_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def halflogistic_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halflogistic negative log likelihood; empty data contributes zero."""
        return self._evaluate('halflogistic_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gumbel_r_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gumbel_r log likelihood; empty data contributes zero."""
        return self._evaluate('gumbel_r_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gumbel_r_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gumbel_r negative log likelihood; empty data contributes zero."""
        return self._evaluate('gumbel_r_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gumbel_l_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gumbel_l log likelihood; empty data contributes zero."""
        return self._evaluate('gumbel_l_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gumbel_l_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gumbel_l negative log likelihood; empty data contributes zero."""
        return self._evaluate('gumbel_l_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def levy_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate levy log likelihood; empty data contributes zero."""
        return self._evaluate('levy_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def levy_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate levy negative log likelihood; empty data contributes zero."""
        return self._evaluate('levy_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def levy_l_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate levy_l log likelihood; empty data contributes zero."""
        return self._evaluate('levy_l_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def levy_l_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate levy_l negative log likelihood; empty data contributes zero."""
        return self._evaluate('levy_l_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def landau_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate landau log likelihood; empty data contributes zero."""
        return self._evaluate('landau_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def landau_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate landau negative log likelihood; empty data contributes zero."""
        return self._evaluate('landau_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def uniform_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate uniform log likelihood; empty data contributes zero."""
        return self._evaluate('uniform_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def uniform_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate uniform negative log likelihood; empty data contributes zero."""
        return self._evaluate('uniform_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def arcsine_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate arcsine log likelihood; empty data contributes zero."""
        return self._evaluate('arcsine_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def arcsine_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate arcsine negative log likelihood; empty data contributes zero."""
        return self._evaluate('arcsine_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def cosine_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate cosine log likelihood; empty data contributes zero."""
        return self._evaluate('cosine_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def cosine_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate cosine negative log likelihood; empty data contributes zero."""
        return self._evaluate('cosine_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def anglit_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate anglit log likelihood; empty data contributes zero."""
        return self._evaluate('anglit_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def anglit_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate anglit negative log likelihood; empty data contributes zero."""
        return self._evaluate('anglit_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def semicircular_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate semicircular log likelihood; empty data contributes zero."""
        return self._evaluate('semicircular_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def semicircular_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate semicircular negative log likelihood; empty data contributes zero."""
        return self._evaluate('semicircular_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def maxwell_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate maxwell log likelihood; empty data contributes zero."""
        return self._evaluate('maxwell_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def maxwell_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate maxwell negative log likelihood; empty data contributes zero."""
        return self._evaluate('maxwell_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def moyal_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate moyal log likelihood; empty data contributes zero."""
        return self._evaluate('moyal_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def moyal_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate moyal negative log likelihood; empty data contributes zero."""
        return self._evaluate('moyal_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def hypsecant_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate hypsecant log likelihood; empty data contributes zero."""
        return self._evaluate('hypsecant_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def hypsecant_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate hypsecant negative log likelihood; empty data contributes zero."""
        return self._evaluate('hypsecant_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gibrat_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gibrat log likelihood; empty data contributes zero."""
        return self._evaluate('gibrat_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def gibrat_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gibrat negative log likelihood; empty data contributes zero."""
        return self._evaluate('gibrat_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def wald_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate wald log likelihood; empty data contributes zero."""
        return self._evaluate('wald_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def wald_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate wald negative log likelihood; empty data contributes zero."""
        return self._evaluate('wald_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def kstwobign_loglikelihood(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kstwobign log likelihood; empty data contributes zero."""
        return self._evaluate('kstwobign_loglikelihood', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

    def kstwobign_nnlf(self, uncensored=None, *, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kstwobign negative log likelihood; empty data contributes zero."""
        return self._evaluate('kstwobign_nnlf', uncensored, left, right, interval,
                              dict(loc=loc, scale=scale))

