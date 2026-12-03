# SPDX-License-Identifier: MIT
"""Copied-data likelihoods with the native SciFort censoring conventions."""
import numpy as np
from ._runtime import Distribution
from ._censored_nd import CensoredNDMethods


class CensoredLikelihoods(CensoredNDMethods):
    """Censored likelihoods for 109 reviewed distribution families."""

    def __init__(self, api):
        self._bridge = api.censored_bridge
        self._censored_nd = getattr(api, 'censored_nd', None)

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

    def erlang_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate erlang log likelihood; empty data contributes zero."""
        return self._evaluate('erlang_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def erlang_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate erlang negative log likelihood; empty data contributes zero."""
        return self._evaluate('erlang_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def invgamma_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invgamma log likelihood; empty data contributes zero."""
        return self._evaluate('invgamma_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def invgamma_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invgamma negative log likelihood; empty data contributes zero."""
        return self._evaluate('invgamma_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def invgauss_loglikelihood(self, uncensored=None, *, mu_shape, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invgauss log likelihood; empty data contributes zero."""
        return self._evaluate('invgauss_loglikelihood', uncensored, left, right, interval,
                              dict(mu_shape=mu_shape, loc=loc, scale=scale))

    def invgauss_nnlf(self, uncensored=None, *, mu_shape, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invgauss negative log likelihood; empty data contributes zero."""
        return self._evaluate('invgauss_nnlf', uncensored, left, right, interval,
                              dict(mu_shape=mu_shape, loc=loc, scale=scale))

    def recipinvgauss_loglikelihood(self, uncensored=None, *, mu_shape, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate recipinvgauss log likelihood; empty data contributes zero."""
        return self._evaluate('recipinvgauss_loglikelihood', uncensored, left, right, interval,
                              dict(mu_shape=mu_shape, loc=loc, scale=scale))

    def recipinvgauss_nnlf(self, uncensored=None, *, mu_shape, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate recipinvgauss negative log likelihood; empty data contributes zero."""
        return self._evaluate('recipinvgauss_nnlf', uncensored, left, right, interval,
                              dict(mu_shape=mu_shape, loc=loc, scale=scale))

    def dgamma_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate dgamma log likelihood; empty data contributes zero."""
        return self._evaluate('dgamma_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def dgamma_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate dgamma negative log likelihood; empty data contributes zero."""
        return self._evaluate('dgamma_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def dweibull_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate dweibull log likelihood; empty data contributes zero."""
        return self._evaluate('dweibull_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def dweibull_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate dweibull negative log likelihood; empty data contributes zero."""
        return self._evaluate('dweibull_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def loggamma_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate loggamma log likelihood; empty data contributes zero."""
        return self._evaluate('loggamma_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def loggamma_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate loggamma negative log likelihood; empty data contributes zero."""
        return self._evaluate('loggamma_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def gennorm_loglikelihood(self, uncensored=None, *, beta, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gennorm log likelihood; empty data contributes zero."""
        return self._evaluate('gennorm_loglikelihood', uncensored, left, right, interval,
                              dict(beta=beta, loc=loc, scale=scale))

    def gennorm_nnlf(self, uncensored=None, *, beta, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gennorm negative log likelihood; empty data contributes zero."""
        return self._evaluate('gennorm_nnlf', uncensored, left, right, interval,
                              dict(beta=beta, loc=loc, scale=scale))

    def halfgennorm_loglikelihood(self, uncensored=None, *, beta, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfgennorm log likelihood; empty data contributes zero."""
        return self._evaluate('halfgennorm_loglikelihood', uncensored, left, right, interval,
                              dict(beta=beta, loc=loc, scale=scale))

    def halfgennorm_nnlf(self, uncensored=None, *, beta, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate halfgennorm negative log likelihood; empty data contributes zero."""
        return self._evaluate('halfgennorm_nnlf', uncensored, left, right, interval,
                              dict(beta=beta, loc=loc, scale=scale))

    def laplace_asymmetric_loglikelihood(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate laplace_asymmetric log likelihood; empty data contributes zero."""
        return self._evaluate('laplace_asymmetric_loglikelihood', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def laplace_asymmetric_nnlf(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate laplace_asymmetric negative log likelihood; empty data contributes zero."""
        return self._evaluate('laplace_asymmetric_nnlf', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def genlogistic_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genlogistic log likelihood; empty data contributes zero."""
        return self._evaluate('genlogistic_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genlogistic_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genlogistic negative log likelihood; empty data contributes zero."""
        return self._evaluate('genlogistic_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def gompertz_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gompertz log likelihood; empty data contributes zero."""
        return self._evaluate('gompertz_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def gompertz_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate gompertz negative log likelihood; empty data contributes zero."""
        return self._evaluate('gompertz_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def invweibull_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invweibull log likelihood; empty data contributes zero."""
        return self._evaluate('invweibull_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def invweibull_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate invweibull negative log likelihood; empty data contributes zero."""
        return self._evaluate('invweibull_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def weibull_max_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate weibull_max log likelihood; empty data contributes zero."""
        return self._evaluate('weibull_max_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def weibull_max_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate weibull_max negative log likelihood; empty data contributes zero."""
        return self._evaluate('weibull_max_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def fatiguelife_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate fatiguelife log likelihood; empty data contributes zero."""
        return self._evaluate('fatiguelife_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def fatiguelife_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate fatiguelife negative log likelihood; empty data contributes zero."""
        return self._evaluate('fatiguelife_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def powerlaw_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate powerlaw log likelihood; empty data contributes zero."""
        return self._evaluate('powerlaw_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def powerlaw_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate powerlaw negative log likelihood; empty data contributes zero."""
        return self._evaluate('powerlaw_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def fisk_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate fisk log likelihood; empty data contributes zero."""
        return self._evaluate('fisk_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def fisk_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate fisk negative log likelihood; empty data contributes zero."""
        return self._evaluate('fisk_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def lomax_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate lomax log likelihood; empty data contributes zero."""
        return self._evaluate('lomax_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def lomax_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate lomax negative log likelihood; empty data contributes zero."""
        return self._evaluate('lomax_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def pareto_loglikelihood(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate pareto log likelihood; empty data contributes zero."""
        return self._evaluate('pareto_loglikelihood', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def pareto_nnlf(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate pareto negative log likelihood; empty data contributes zero."""
        return self._evaluate('pareto_nnlf', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def loglaplace_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate loglaplace log likelihood; empty data contributes zero."""
        return self._evaluate('loglaplace_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def loglaplace_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate loglaplace negative log likelihood; empty data contributes zero."""
        return self._evaluate('loglaplace_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def kappa3_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kappa3 log likelihood; empty data contributes zero."""
        return self._evaluate('kappa3_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def kappa3_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kappa3 negative log likelihood; empty data contributes zero."""
        return self._evaluate('kappa3_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def exponpow_loglikelihood(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponpow log likelihood; empty data contributes zero."""
        return self._evaluate('exponpow_loglikelihood', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def exponpow_nnlf(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponpow negative log likelihood; empty data contributes zero."""
        return self._evaluate('exponpow_nnlf', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def powernorm_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate powernorm log likelihood; empty data contributes zero."""
        return self._evaluate('powernorm_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def powernorm_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate powernorm negative log likelihood; empty data contributes zero."""
        return self._evaluate('powernorm_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genhalflogistic_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genhalflogistic log likelihood; empty data contributes zero."""
        return self._evaluate('genhalflogistic_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genhalflogistic_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genhalflogistic negative log likelihood; empty data contributes zero."""
        return self._evaluate('genhalflogistic_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def truncexpon_loglikelihood(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate truncexpon log likelihood; empty data contributes zero."""
        return self._evaluate('truncexpon_loglikelihood', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def truncexpon_nnlf(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate truncexpon negative log likelihood; empty data contributes zero."""
        return self._evaluate('truncexpon_nnlf', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def bradford_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate bradford log likelihood; empty data contributes zero."""
        return self._evaluate('bradford_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def bradford_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate bradford negative log likelihood; empty data contributes zero."""
        return self._evaluate('bradford_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))


    def t_loglikelihood(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate t log likelihood; see the censored contract for native limits."""
        return self._evaluate('t_loglikelihood', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def t_nnlf(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate t negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('t_nnlf', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def chi2_loglikelihood(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate chi2 log likelihood; see the censored contract for native limits."""
        return self._evaluate('chi2_loglikelihood', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def chi2_nnlf(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate chi2 negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('chi2_nnlf', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def chi_loglikelihood(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate chi log likelihood; see the censored contract for native limits."""
        return self._evaluate('chi_loglikelihood', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def chi_nnlf(self, uncensored=None, *, df, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate chi negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('chi_nnlf', uncensored, left, right, interval,
                              dict(df=df, loc=loc, scale=scale))

    def nakagami_loglikelihood(self, uncensored=None, *, nu, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate nakagami log likelihood; see the censored contract for native limits."""
        return self._evaluate('nakagami_loglikelihood', uncensored, left, right, interval,
                              dict(nu_shape=nu, loc=loc, scale=scale))

    def nakagami_nnlf(self, uncensored=None, *, nu, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate nakagami negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('nakagami_nnlf', uncensored, left, right, interval,
                              dict(nu_shape=nu, loc=loc, scale=scale))

    def rdist_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rdist log likelihood; see the censored contract for native limits."""
        return self._evaluate('rdist_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def rdist_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rdist negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('rdist_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def skewnorm_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate skewnorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('skewnorm_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def skewnorm_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate skewnorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('skewnorm_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def pearson3_loglikelihood(self, uncensored=None, *, skew, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate pearson3 log likelihood; see the censored contract for native limits."""
        return self._evaluate('pearson3_loglikelihood', uncensored, left, right, interval,
                              dict(skew=skew, loc=loc, scale=scale))

    def pearson3_nnlf(self, uncensored=None, *, skew, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate pearson3 negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('pearson3_nnlf', uncensored, left, right, interval,
                              dict(skew=skew, loc=loc, scale=scale))

    def genextreme_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genextreme log likelihood; see the censored contract for native limits."""
        return self._evaluate('genextreme_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genextreme_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genextreme negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('genextreme_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genpareto_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genpareto log likelihood; see the censored contract for native limits."""
        return self._evaluate('genpareto_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def genpareto_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate genpareto negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('genpareto_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def skewcauchy_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate skewcauchy log likelihood; see the censored contract for native limits."""
        return self._evaluate('skewcauchy_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def skewcauchy_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate skewcauchy negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('skewcauchy_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def foldnorm_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate foldnorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('foldnorm_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def foldnorm_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate foldnorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('foldnorm_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def foldcauchy_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate foldcauchy log likelihood; see the censored contract for native limits."""
        return self._evaluate('foldcauchy_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def foldcauchy_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate foldcauchy negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('foldcauchy_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def tukeylambda_loglikelihood(self, uncensored=None, *, lam, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate tukeylambda log likelihood; see the censored contract for native limits."""
        return self._evaluate('tukeylambda_loglikelihood', uncensored, left, right, interval,
                              dict(lam=lam, loc=loc, scale=scale))

    def tukeylambda_nnlf(self, uncensored=None, *, lam, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate tukeylambda negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('tukeylambda_nnlf', uncensored, left, right, interval,
                              dict(lam=lam, loc=loc, scale=scale))

    def kstwo_loglikelihood(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kstwo log likelihood; see the censored contract for native limits."""
        return self._evaluate('kstwo_loglikelihood', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def kstwo_nnlf(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate kstwo negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('kstwo_nnlf', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def ksone_loglikelihood(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate ksone log likelihood; see the censored contract for native limits."""
        return self._evaluate('ksone_loglikelihood', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def ksone_nnlf(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate ksone negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('ksone_nnlf', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def irwinhall_loglikelihood(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate irwinhall log likelihood; see the censored contract for native limits."""
        return self._evaluate('irwinhall_loglikelihood', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def irwinhall_nnlf(self, uncensored=None, *, n, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate irwinhall negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('irwinhall_nnlf', uncensored, left, right, interval,
                              dict(n=n, loc=loc, scale=scale))

    def triang_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate triang log likelihood; see the censored contract for native limits."""
        return self._evaluate('triang_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def triang_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate triang negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('triang_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def vonmises_loglikelihood(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate vonmises log likelihood; see the censored contract for native limits."""
        return self._evaluate('vonmises_loglikelihood', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def vonmises_nnlf(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate vonmises negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('vonmises_nnlf', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def vonmises_line_loglikelihood(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate vonmises_line log likelihood; see the censored contract for native limits."""
        return self._evaluate('vonmises_line_loglikelihood', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def vonmises_line_nnlf(self, uncensored=None, *, kappa, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate vonmises_line negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('vonmises_line_nnlf', uncensored, left, right, interval,
                              dict(kappa=kappa, loc=loc, scale=scale))

    def wrapcauchy_loglikelihood(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate wrapcauchy log likelihood; see the censored contract for native limits."""
        return self._evaluate('wrapcauchy_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def wrapcauchy_nnlf(self, uncensored=None, *, c, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate wrapcauchy negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('wrapcauchy_nnlf', uncensored, left, right, interval,
                              dict(c=c, loc=loc, scale=scale))

    def rice_loglikelihood(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rice log likelihood; see the censored contract for native limits."""
        return self._evaluate('rice_loglikelihood', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def rice_nnlf(self, uncensored=None, *, b, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rice negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('rice_nnlf', uncensored, left, right, interval,
                              dict(b=b, loc=loc, scale=scale))

    def exponnorm_loglikelihood(self, uncensored=None, *, k, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponnorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('exponnorm_loglikelihood', uncensored, left, right, interval,
                              dict(k=k, loc=loc, scale=scale))

    def exponnorm_nnlf(self, uncensored=None, *, k, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate exponnorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('exponnorm_nnlf', uncensored, left, right, interval,
                              dict(k=k, loc=loc, scale=scale))

    def rel_breitwigner_loglikelihood(self, uncensored=None, *, rho, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rel_breitwigner log likelihood; see the censored contract for native limits."""
        return self._evaluate('rel_breitwigner_loglikelihood', uncensored, left, right, interval,
                              dict(rho=rho, loc=loc, scale=scale))

    def rel_breitwigner_nnlf(self, uncensored=None, *, rho, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate rel_breitwigner negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('rel_breitwigner_nnlf', uncensored, left, right, interval,
                              dict(rho=rho, loc=loc, scale=scale))

    def argus_loglikelihood(self, uncensored=None, *, chi, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate argus log likelihood; see the censored contract for native limits."""
        return self._evaluate('argus_loglikelihood', uncensored, left, right, interval,
                              dict(chi=chi, loc=loc, scale=scale))

    def argus_nnlf(self, uncensored=None, *, chi, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate argus negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('argus_nnlf', uncensored, left, right, interval,
                              dict(chi=chi, loc=loc, scale=scale))

    def alpha_loglikelihood(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate alpha log likelihood; see the censored contract for native limits."""
        return self._evaluate('alpha_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def alpha_nnlf(self, uncensored=None, *, a, left=None, right=None,
            interval=None, loc=0.0, scale=1.0):
        """Evaluate alpha negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('alpha_nnlf', uncensored, left, right, interval,
                              dict(a=a, loc=loc, scale=scale))

    def levy_stable_loglikelihood(self, uncensored=None, *, alpha, beta,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate levy_stable log likelihood; see the censored contract for native limits."""
        return self._evaluate('levy_stable_loglikelihood', uncensored, left, right, interval,
                              dict(alpha=alpha, beta=beta, loc=loc, scale=scale))

    def levy_stable_nnlf(self, uncensored=None, *, alpha, beta,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate levy_stable negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('levy_stable_nnlf', uncensored, left, right, interval,
                              dict(alpha=alpha, beta=beta, loc=loc, scale=scale))

    def studentized_range_loglikelihood(self, uncensored=None, *, k, df,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate studentized_range log likelihood; see the censored contract for native limits."""
        return self._evaluate('studentized_range_loglikelihood', uncensored, left, right, interval,
                              dict(k=k, df=df, loc=loc, scale=scale))

    def studentized_range_nnlf(self, uncensored=None, *, k, df,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate studentized_range negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('studentized_range_nnlf', uncensored, left, right, interval,
                              dict(k=k, df=df, loc=loc, scale=scale))

    def nct_loglikelihood(self, uncensored=None, *, df, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate nct log likelihood; see the censored contract for native limits."""
        return self._evaluate('nct_loglikelihood', uncensored, left, right, interval,
                              dict(df=df, nc=nc, loc=loc, scale=scale))

    def nct_nnlf(self, uncensored=None, *, df, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate nct negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('nct_nnlf', uncensored, left, right, interval,
                              dict(df=df, nc=nc, loc=loc, scale=scale))

    def geninvgauss_loglikelihood(self, uncensored=None, *, p, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate geninvgauss log likelihood; see the censored contract for native limits."""
        return self._evaluate('geninvgauss_loglikelihood', uncensored, left, right, interval,
                              dict(p=p, b=b, loc=loc, scale=scale))

    def geninvgauss_nnlf(self, uncensored=None, *, p, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate geninvgauss negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('geninvgauss_nnlf', uncensored, left, right, interval,
                              dict(p=p, b=b, loc=loc, scale=scale))

    def norminvgauss_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate norminvgauss log likelihood; see the censored contract for native limits."""
        return self._evaluate('norminvgauss_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def norminvgauss_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate norminvgauss negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('norminvgauss_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def genhyperbolic_loglikelihood(self, uncensored=None, *, p, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate genhyperbolic log likelihood; see the censored contract for native limits."""
        return self._evaluate('genhyperbolic_loglikelihood', uncensored, left, right, interval,
                              dict(p=p, a=a, b=b, loc=loc, scale=scale))

    def genhyperbolic_nnlf(self, uncensored=None, *, p, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate genhyperbolic negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('genhyperbolic_nnlf', uncensored, left, right, interval,
                              dict(p=p, a=a, b=b, loc=loc, scale=scale))

    def ncx2_loglikelihood(self, uncensored=None, *, df, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate ncx2 log likelihood; see the censored contract for native limits."""
        return self._evaluate('ncx2_loglikelihood', uncensored, left, right, interval,
                              dict(df=df, nc=nc, loc=loc, scale=scale))

    def ncx2_nnlf(self, uncensored=None, *, df, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate ncx2 negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('ncx2_nnlf', uncensored, left, right, interval,
                              dict(df=df, nc=nc, loc=loc, scale=scale))

    def ncf_loglikelihood(self, uncensored=None, *, dfn, dfd, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate ncf log likelihood; see the censored contract for native limits."""
        return self._evaluate('ncf_loglikelihood', uncensored, left, right, interval,
                              dict(dfn=dfn, dfd=dfd, nc=nc, loc=loc, scale=scale))

    def ncf_nnlf(self, uncensored=None, *, dfn, dfd, nc,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate ncf negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('ncf_nnlf', uncensored, left, right, interval,
                              dict(dfn=dfn, dfd=dfd, nc=nc, loc=loc, scale=scale))

    def dpareto_lognorm_loglikelihood(self, uncensored=None, *, u, s, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate dpareto_lognorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('dpareto_lognorm_loglikelihood', uncensored, left, right, interval,
                              dict(u=u, s=s, a=a, b=b, loc=loc, scale=scale))

    def dpareto_lognorm_nnlf(self, uncensored=None, *, u, s, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate dpareto_lognorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('dpareto_lognorm_nnlf', uncensored, left, right, interval,
                              dict(u=u, s=s, a=a, b=b, loc=loc, scale=scale))

    def gausshyper_loglikelihood(self, uncensored=None, *, a, b, c, z,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate gausshyper log likelihood; see the censored contract for native limits."""
        return self._evaluate('gausshyper_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, c=c, z=z, loc=loc, scale=scale))

    def gausshyper_nnlf(self, uncensored=None, *, a, b, c, z,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate gausshyper negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('gausshyper_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, c=c, z=z, loc=loc, scale=scale))

    def kappa4_loglikelihood(self, uncensored=None, *, h, k,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate kappa4 log likelihood; see the censored contract for native limits."""
        return self._evaluate('kappa4_loglikelihood', uncensored, left, right, interval,
                              dict(h=h, k=k, loc=loc, scale=scale))

    def kappa4_nnlf(self, uncensored=None, *, h, k,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate kappa4 negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('kappa4_nnlf', uncensored, left, right, interval,
                              dict(h=h, k=k, loc=loc, scale=scale))

    def crystalball_loglikelihood(self, uncensored=None, *, beta, m,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate crystalball log likelihood; see the censored contract for native limits."""
        return self._evaluate('crystalball_loglikelihood', uncensored, left, right, interval,
                              dict(beta=beta, m=m, loc=loc, scale=scale))

    def crystalball_nnlf(self, uncensored=None, *, beta, m,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate crystalball negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('crystalball_nnlf', uncensored, left, right, interval,
                              dict(beta=beta, m=m, loc=loc, scale=scale))

    def gengamma_loglikelihood(self, uncensored=None, *, a, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate gengamma log likelihood; see the censored contract for native limits."""
        return self._evaluate('gengamma_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, c=c, loc=loc, scale=scale))

    def gengamma_nnlf(self, uncensored=None, *, a, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate gengamma negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('gengamma_nnlf', uncensored, left, right, interval,
                              dict(a=a, c=c, loc=loc, scale=scale))

    def truncnorm_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncnorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('truncnorm_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def truncnorm_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncnorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('truncnorm_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def truncweibull_min_loglikelihood(self, uncensored=None, *, c, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncweibull_min log likelihood; see the censored contract for native limits."""
        return self._evaluate('truncweibull_min_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, a=a, b=b, loc=loc, scale=scale))

    def truncweibull_min_nnlf(self, uncensored=None, *, c, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncweibull_min negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('truncweibull_min_nnlf', uncensored, left, right, interval,
                              dict(c=c, a=a, b=b, loc=loc, scale=scale))

    def f_loglikelihood(self, uncensored=None, *, dfn, dfd,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate f log likelihood; see the censored contract for native limits."""
        return self._evaluate('f_loglikelihood', uncensored, left, right, interval,
                              dict(dfn=dfn, dfd=dfd, loc=loc, scale=scale))

    def f_nnlf(self, uncensored=None, *, dfn, dfd,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate f negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('f_nnlf', uncensored, left, right, interval,
                              dict(dfn=dfn, dfd=dfd, loc=loc, scale=scale))

    def jf_skew_t_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate jf_skew_t log likelihood; see the censored contract for native limits."""
        return self._evaluate('jf_skew_t_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def jf_skew_t_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate jf_skew_t negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('jf_skew_t_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def loguniform_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate loguniform log likelihood; see the censored contract for native limits."""
        return self._evaluate('loguniform_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def loguniform_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate loguniform negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('loguniform_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def truncpareto_loglikelihood(self, uncensored=None, *, b, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncpareto; negative b is a SciFort extension. See native limits."""
        return self._evaluate('truncpareto_loglikelihood', uncensored, left, right, interval,
                              dict(b=b, c=c, loc=loc, scale=scale))

    def truncpareto_nnlf(self, uncensored=None, *, b, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate truncpareto; negative b is a SciFort extension. See native limits."""
        return self._evaluate('truncpareto_nnlf', uncensored, left, right, interval,
                              dict(b=b, c=c, loc=loc, scale=scale))

    def johnsonsb_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate johnsonsb log likelihood; see the censored contract for native limits."""
        return self._evaluate('johnsonsb_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def johnsonsb_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate johnsonsb negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('johnsonsb_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def johnsonsu_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate johnsonsu log likelihood; see the censored contract for native limits."""
        return self._evaluate('johnsonsu_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def johnsonsu_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate johnsonsu negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('johnsonsu_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def genexpon_loglikelihood(self, uncensored=None, *, a, b, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate genexpon log likelihood; see the censored contract for native limits."""
        return self._evaluate('genexpon_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, c=c, loc=loc, scale=scale))

    def genexpon_nnlf(self, uncensored=None, *, a, b, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate genexpon negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('genexpon_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, c=c, loc=loc, scale=scale))

    def exponweib_loglikelihood(self, uncensored=None, *, a, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate exponweib log likelihood; see the censored contract for native limits."""
        return self._evaluate('exponweib_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, c=c, loc=loc, scale=scale))

    def exponweib_nnlf(self, uncensored=None, *, a, c,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate exponweib negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('exponweib_nnlf', uncensored, left, right, interval,
                              dict(a=a, c=c, loc=loc, scale=scale))

    def mielke_loglikelihood(self, uncensored=None, *, k, s,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate mielke log likelihood; see the censored contract for native limits."""
        return self._evaluate('mielke_loglikelihood', uncensored, left, right, interval,
                              dict(k=k, s=s, loc=loc, scale=scale))

    def mielke_nnlf(self, uncensored=None, *, k, s,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate mielke negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('mielke_nnlf', uncensored, left, right, interval,
                              dict(k=k, s=s, loc=loc, scale=scale))

    def powerlognorm_loglikelihood(self, uncensored=None, *, c, s,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate powerlognorm log likelihood; see the censored contract for native limits."""
        return self._evaluate('powerlognorm_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, s=s, loc=loc, scale=scale))

    def powerlognorm_nnlf(self, uncensored=None, *, c, s,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate powerlognorm negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('powerlognorm_nnlf', uncensored, left, right, interval,
                              dict(c=c, s=s, loc=loc, scale=scale))

    def betaprime_loglikelihood(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate betaprime log likelihood; see the censored contract for native limits."""
        return self._evaluate('betaprime_loglikelihood', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def betaprime_nnlf(self, uncensored=None, *, a, b,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate betaprime negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('betaprime_nnlf', uncensored, left, right, interval,
                              dict(a=a, b=b, loc=loc, scale=scale))

    def trapezoid_loglikelihood(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate trapezoid log likelihood; see the censored contract for native limits."""
        return self._evaluate('trapezoid_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))

    def trapezoid_nnlf(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate trapezoid negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('trapezoid_nnlf', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))

    def burr_loglikelihood(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate burr log likelihood; see the censored contract for native limits."""
        return self._evaluate('burr_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))

    def burr_nnlf(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate burr negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('burr_nnlf', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))

    def burr12_loglikelihood(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate burr12 log likelihood; see the censored contract for native limits."""
        return self._evaluate('burr12_loglikelihood', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))

    def burr12_nnlf(self, uncensored=None, *, c, d,
            left=None, right=None, interval=None, loc=0.0, scale=1.0):
        """Evaluate burr12 negative log likelihood; see the censored contract for native limits."""
        return self._evaluate('burr12_nnlf', uncensored, left, right, interval,
                              dict(c=c, d=d, loc=loc, scale=scale))
