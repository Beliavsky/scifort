# SPDX-License-Identifier: MIT
"""Ordinary likelihoods through the native continuous/discrete public APIs."""
import numpy as np
from ._runtime import Distribution
from ._facades import LikelihoodNDMethods


class Likelihoods(LikelihoodNDMethods):
    """Ordinary log likelihood and NNLF for 109 continuous and 21 discrete families."""
    def __init__(self, api):
        self._bridge = api.likelihood_bridge
        self._nd = getattr(api, 'likelihood_nd', None)

    def _evaluate(self, method, data, parameters, integer_parameters=(), vector_p=False):
        # Check integer lists before NumPy can promote mixed signed/large values to float.
        if isinstance(data, (list, tuple)) and all(
                isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
                for v in data):
            limits = np.iinfo(np.intc)
            if any(int(v) < limits.min or int(v) > limits.max for v in data):
                raise ValueError('data is outside the supported C integer range')
            data = np.asarray(data, dtype=np.intc)
        data = Distribution._real_array(data, 'data')
        if data.ndim != 1:
            raise ValueError('data must be a vector')
        if data.dtype.kind in 'iu' and data.size:
            limits = np.iinfo(np.intc)
            if int(data.min()) < limits.min or int(data.max()) > limits.max:
                raise ValueError('data is outside the supported C integer range')
        use_integer = data.dtype.kind in 'iu' and all(
            isinstance(parameters[name], (int, np.integer)) and
            not isinstance(parameters[name], (bool, np.bool_)) for name in integer_parameters)
        if vector_p:
            p = Distribution._real_array(parameters['p'], 'p')
            if p.ndim != 1:
                raise ValueError('p must be a vector')
            parameters['p'] = p.copy() if np.may_share_memory(data, p) else p
        # Copy scalar array views too; the C boundary requires disjoint buffers.
        parameters = {k: v.copy() if isinstance(v, np.ndarray) and v.ndim == 0 else v
                      for k, v in parameters.items()}
        if not use_integer:
            data = np.asarray(data, dtype=np.float64)
        result = getattr(self._bridge, method + ('_int' if use_integer else ''))(
            data, **parameters)
        if result.status:
            raise ValueError(f'Likelihood adapter failed: status {result.status}')
        return float(result.outputs['value'])

    def bernoulli_loglikelihood(self, data, *, p, loc=0.0):
        """Evaluate native bernoulli loglikelihood; empty observations contribute zero."""
        return self._evaluate('bernoulli_loglikelihood', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def bernoulli_nnlf(self, data, *, p, loc=0.0):
        """Evaluate native bernoulli nnlf; empty observations contribute zero."""
        return self._evaluate('bernoulli_nnlf', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def poisson_loglikelihood(self, data, *, mu, loc=0.0):
        """Evaluate native poisson loglikelihood; empty observations contribute zero."""
        return self._evaluate('poisson_loglikelihood', data, {'mu': mu, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def poisson_nnlf(self, data, *, mu, loc=0.0):
        """Evaluate native poisson nnlf; empty observations contribute zero."""
        return self._evaluate('poisson_nnlf', data, {'mu': mu, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def geometric_loglikelihood(self, data, *, p, loc=0.0):
        """Evaluate native geometric loglikelihood; empty observations contribute zero."""
        return self._evaluate('geometric_loglikelihood', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def geometric_nnlf(self, data, *, p, loc=0.0):
        """Evaluate native geometric nnlf; empty observations contribute zero."""
        return self._evaluate('geometric_nnlf', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def binomial_loglikelihood(self, data, *, n, p, loc=0.0):
        """Evaluate native binomial loglikelihood; empty observations contribute zero."""
        return self._evaluate('binomial_loglikelihood', data, {'n': n, 'p': p, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def binomial_nnlf(self, data, *, n, p, loc=0.0):
        """Evaluate native binomial nnlf; empty observations contribute zero."""
        return self._evaluate('binomial_nnlf', data, {'n': n, 'p': p, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def negative_binomial_loglikelihood(self, data, *, n, p, loc=0.0):
        """Evaluate native negative_binomial loglikelihood; empty observations contribute zero."""
        return self._evaluate('negative_binomial_loglikelihood', data, {'n': n, 'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def negative_binomial_nnlf(self, data, *, n, p, loc=0.0):
        """Evaluate native negative_binomial nnlf; empty observations contribute zero."""
        return self._evaluate('negative_binomial_nnlf', data, {'n': n, 'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def randint_loglikelihood(self, data, *, low, high, loc=0.0):
        """Evaluate native randint loglikelihood; empty observations contribute zero."""
        return self._evaluate('randint_loglikelihood', data, {'low': low, 'high': high, 'loc': loc},
                              integer_parameters=('low', 'high'), vector_p=False)

    def randint_nnlf(self, data, *, low, high, loc=0.0):
        """Evaluate native randint nnlf; empty observations contribute zero."""
        return self._evaluate('randint_nnlf', data, {'low': low, 'high': high, 'loc': loc},
                              integer_parameters=('low', 'high'), vector_p=False)

    def planck_loglikelihood(self, data, *, lambda_, loc=0.0):
        """Evaluate native planck loglikelihood; empty observations contribute zero."""
        return self._evaluate('planck_loglikelihood', data, {'lambda_': lambda_, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def planck_nnlf(self, data, *, lambda_, loc=0.0):
        """Evaluate native planck nnlf; empty observations contribute zero."""
        return self._evaluate('planck_nnlf', data, {'lambda_': lambda_, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def dlaplace_loglikelihood(self, data, *, a, loc=0.0):
        """Evaluate native dlaplace loglikelihood; empty observations contribute zero."""
        return self._evaluate('dlaplace_loglikelihood', data, {'a': a, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def dlaplace_nnlf(self, data, *, a, loc=0.0):
        """Evaluate native dlaplace nnlf; empty observations contribute zero."""
        return self._evaluate('dlaplace_nnlf', data, {'a': a, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def logser_loglikelihood(self, data, *, p, loc=0.0):
        """Evaluate native logser loglikelihood; empty observations contribute zero."""
        return self._evaluate('logser_loglikelihood', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def logser_nnlf(self, data, *, p, loc=0.0):
        """Evaluate native logser nnlf; empty observations contribute zero."""
        return self._evaluate('logser_nnlf', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def betabinom_loglikelihood(self, data, *, n, a, b, loc=0.0):
        """Evaluate native betabinom loglikelihood; empty observations contribute zero."""
        return self._evaluate('betabinom_loglikelihood', data, {'n': n, 'a': a, 'b': b, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def betabinom_nnlf(self, data, *, n, a, b, loc=0.0):
        """Evaluate native betabinom nnlf; empty observations contribute zero."""
        return self._evaluate('betabinom_nnlf', data, {'n': n, 'a': a, 'b': b, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def hypergeom_loglikelihood(self, data, *, M, n, N, loc=0.0):
        """Evaluate native hypergeom loglikelihood; empty observations contribute zero."""
        return self._evaluate('hypergeom_loglikelihood', data, {'m': M, 'n': n, 'draws': N, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def hypergeom_nnlf(self, data, *, M, n, N, loc=0.0):
        """Evaluate native hypergeom nnlf; empty observations contribute zero."""
        return self._evaluate('hypergeom_nnlf', data, {'m': M, 'n': n, 'draws': N, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def nhypergeom_loglikelihood(self, data, *, M, n, r, loc=0.0):
        """Evaluate native nhypergeom loglikelihood; empty observations contribute zero."""
        return self._evaluate('nhypergeom_loglikelihood', data, {'m': M, 'n': n, 'r': r, 'loc': loc},
                              integer_parameters=('m', 'n', 'r'), vector_p=False)

    def nhypergeom_nnlf(self, data, *, M, n, r, loc=0.0):
        """Evaluate native nhypergeom nnlf; empty observations contribute zero."""
        return self._evaluate('nhypergeom_nnlf', data, {'m': M, 'n': n, 'r': r, 'loc': loc},
                              integer_parameters=('m', 'n', 'r'), vector_p=False)

    def boltzmann_loglikelihood(self, data, *, lambda_, N, loc=0.0):
        """Evaluate native boltzmann loglikelihood; empty observations contribute zero."""
        return self._evaluate('boltzmann_loglikelihood', data, {'lambda_': lambda_, 'n': N, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def boltzmann_nnlf(self, data, *, lambda_, N, loc=0.0):
        """Evaluate native boltzmann nnlf; empty observations contribute zero."""
        return self._evaluate('boltzmann_nnlf', data, {'lambda_': lambda_, 'n': N, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def betanbinom_loglikelihood(self, data, *, n, a, b, loc=0.0):
        """Evaluate native betanbinom loglikelihood; empty observations contribute zero."""
        return self._evaluate('betanbinom_loglikelihood', data, {'n': n, 'a': a, 'b': b, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def betanbinom_nnlf(self, data, *, n, a, b, loc=0.0):
        """Evaluate native betanbinom nnlf; empty observations contribute zero."""
        return self._evaluate('betanbinom_nnlf', data, {'n': n, 'a': a, 'b': b, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def yulesimon_loglikelihood(self, data, *, alpha, loc=0.0):
        """Evaluate native yulesimon loglikelihood; empty observations contribute zero."""
        return self._evaluate('yulesimon_loglikelihood', data, {'alpha': alpha, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def yulesimon_nnlf(self, data, *, alpha, loc=0.0):
        """Evaluate native yulesimon nnlf; empty observations contribute zero."""
        return self._evaluate('yulesimon_nnlf', data, {'alpha': alpha, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def zipf_loglikelihood(self, data, *, a, loc=0.0):
        """Evaluate native zipf loglikelihood; empty observations contribute zero."""
        return self._evaluate('zipf_loglikelihood', data, {'a': a, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def zipf_nnlf(self, data, *, a, loc=0.0):
        """Evaluate native zipf nnlf; empty observations contribute zero."""
        return self._evaluate('zipf_nnlf', data, {'a': a, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def zipfian_loglikelihood(self, data, *, a, n, loc=0.0):
        """Evaluate native zipfian loglikelihood; empty observations contribute zero."""
        return self._evaluate('zipfian_loglikelihood', data, {'a': a, 'n': n, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def zipfian_nnlf(self, data, *, a, n, loc=0.0):
        """Evaluate native zipfian nnlf; empty observations contribute zero."""
        return self._evaluate('zipfian_nnlf', data, {'a': a, 'n': n, 'loc': loc},
                              integer_parameters=('n',), vector_p=False)

    def skellam_loglikelihood(self, data, *, mu1, mu2, loc=0.0):
        """Evaluate native skellam loglikelihood; empty observations contribute zero."""
        return self._evaluate('skellam_loglikelihood', data, {'mu1': mu1, 'mu2': mu2, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def skellam_nnlf(self, data, *, mu1, mu2, loc=0.0):
        """Evaluate native skellam nnlf; empty observations contribute zero."""
        return self._evaluate('skellam_nnlf', data, {'mu1': mu1, 'mu2': mu2, 'loc': loc},
                              integer_parameters=(), vector_p=False)

    def nchypergeom_fisher_loglikelihood(self, data, *, M, n, N, odds, loc=0.0):
        """Evaluate native nchypergeom_fisher loglikelihood; empty observations contribute zero."""
        return self._evaluate('nchypergeom_fisher_loglikelihood', data, {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def nchypergeom_fisher_nnlf(self, data, *, M, n, N, odds, loc=0.0):
        """Evaluate native nchypergeom_fisher nnlf; empty observations contribute zero."""
        return self._evaluate('nchypergeom_fisher_nnlf', data, {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def nchypergeom_wallenius_loglikelihood(self, data, *, M, n, N, odds, loc=0.0):
        """Evaluate native nchypergeom_wallenius loglikelihood; empty observations contribute zero."""
        return self._evaluate('nchypergeom_wallenius_loglikelihood', data, {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def nchypergeom_wallenius_nnlf(self, data, *, M, n, N, odds, loc=0.0):
        """Evaluate native nchypergeom_wallenius nnlf; empty observations contribute zero."""
        return self._evaluate('nchypergeom_wallenius_nnlf', data, {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc},
                              integer_parameters=('m', 'n', 'draws'), vector_p=False)

    def poisson_binom_loglikelihood(self, data, *, p, loc=0.0):
        """Evaluate native poisson_binom loglikelihood; empty observations contribute zero."""
        return self._evaluate('poisson_binom_loglikelihood', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=True)

    def poisson_binom_nnlf(self, data, *, p, loc=0.0):
        """Evaluate native poisson_binom nnlf; empty observations contribute zero."""
        return self._evaluate('poisson_binom_nnlf', data, {'p': p, 'loc': loc},
                              integer_parameters=(), vector_p=True)


    def _continuous(self, method, data, parameters):
        data = Distribution._real_array(data, 'data')
        if data.ndim != 1:
            raise ValueError('data must be a vector')
        data = np.asarray(data, dtype=np.float64)
        parameters = {k: v.copy() if isinstance(v, np.ndarray) and v.ndim == 0 else v
                      for k, v in parameters.items()}
        result = getattr(self._bridge, method)(data, **parameters)
        if result.status:
            raise ValueError(f'Likelihood adapter failed: status {result.status}')
        return float(result.outputs['value'])

    def normal_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native normal loglikelihood; empty observations contribute zero."""
        return self._continuous('normal_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def normal_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native normal nnlf; empty observations contribute zero."""
        return self._continuous('normal_nnlf', data,
            {'loc': loc, 'scale': scale})

    def exponential_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native exponential loglikelihood; empty observations contribute zero."""
        return self._continuous('exponential_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def exponential_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native exponential nnlf; empty observations contribute zero."""
        return self._continuous('exponential_nnlf', data,
            {'loc': loc, 'scale': scale})

    def logistic_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native logistic loglikelihood; empty observations contribute zero."""
        return self._continuous('logistic_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def logistic_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native logistic nnlf; empty observations contribute zero."""
        return self._continuous('logistic_nnlf', data,
            {'loc': loc, 'scale': scale})

    def laplace_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native laplace loglikelihood; empty observations contribute zero."""
        return self._continuous('laplace_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def laplace_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native laplace nnlf; empty observations contribute zero."""
        return self._continuous('laplace_nnlf', data,
            {'loc': loc, 'scale': scale})

    def cauchy_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native cauchy loglikelihood; empty observations contribute zero."""
        return self._continuous('cauchy_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def cauchy_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native cauchy nnlf; empty observations contribute zero."""
        return self._continuous('cauchy_nnlf', data,
            {'loc': loc, 'scale': scale})

    def rayleigh_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native rayleigh loglikelihood; empty observations contribute zero."""
        return self._continuous('rayleigh_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def rayleigh_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native rayleigh nnlf; empty observations contribute zero."""
        return self._continuous('rayleigh_nnlf', data,
            {'loc': loc, 'scale': scale})

    def halfnorm_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halfnorm loglikelihood; empty observations contribute zero."""
        return self._continuous('halfnorm_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def halfnorm_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halfnorm nnlf; empty observations contribute zero."""
        return self._continuous('halfnorm_nnlf', data,
            {'loc': loc, 'scale': scale})

    def halfcauchy_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halfcauchy loglikelihood; empty observations contribute zero."""
        return self._continuous('halfcauchy_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def halfcauchy_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halfcauchy nnlf; empty observations contribute zero."""
        return self._continuous('halfcauchy_nnlf', data,
            {'loc': loc, 'scale': scale})

    def halflogistic_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halflogistic loglikelihood; empty observations contribute zero."""
        return self._continuous('halflogistic_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def halflogistic_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native halflogistic nnlf; empty observations contribute zero."""
        return self._continuous('halflogistic_nnlf', data,
            {'loc': loc, 'scale': scale})

    def gumbel_r_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gumbel_r loglikelihood; empty observations contribute zero."""
        return self._continuous('gumbel_r_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def gumbel_r_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gumbel_r nnlf; empty observations contribute zero."""
        return self._continuous('gumbel_r_nnlf', data,
            {'loc': loc, 'scale': scale})

    def gumbel_l_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gumbel_l loglikelihood; empty observations contribute zero."""
        return self._continuous('gumbel_l_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def gumbel_l_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gumbel_l nnlf; empty observations contribute zero."""
        return self._continuous('gumbel_l_nnlf', data,
            {'loc': loc, 'scale': scale})

    def uniform_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native uniform loglikelihood; empty observations contribute zero."""
        return self._continuous('uniform_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def uniform_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native uniform nnlf; empty observations contribute zero."""
        return self._continuous('uniform_nnlf', data,
            {'loc': loc, 'scale': scale})

    def weibull_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native weibull loglikelihood; empty observations contribute zero."""
        return self._continuous('weibull_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def weibull_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native weibull nnlf; empty observations contribute zero."""
        return self._continuous('weibull_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def lognormal_loglikelihood(self, data, *, s, loc=0.0, scale=1.0):
        """Evaluate native lognormal loglikelihood; empty observations contribute zero."""
        return self._continuous('lognormal_loglikelihood', data,
            {'s': s, 'loc': loc, 'scale': scale})

    def lognormal_nnlf(self, data, *, s, loc=0.0, scale=1.0):
        """Evaluate native lognormal nnlf; empty observations contribute zero."""
        return self._continuous('lognormal_nnlf', data,
            {'s': s, 'loc': loc, 'scale': scale})

    def gamma_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native gamma loglikelihood; empty observations contribute zero."""
        return self._continuous('gamma_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def gamma_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native gamma nnlf; empty observations contribute zero."""
        return self._continuous('gamma_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def beta_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native beta loglikelihood; empty observations contribute zero."""
        return self._continuous('beta_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def beta_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native beta nnlf; empty observations contribute zero."""
        return self._continuous('beta_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def invgamma_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native invgamma loglikelihood; empty observations contribute zero."""
        return self._continuous('invgamma_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def invgamma_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native invgamma nnlf; empty observations contribute zero."""
        return self._continuous('invgamma_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def betaprime_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native betaprime loglikelihood; empty observations contribute zero."""
        return self._continuous('betaprime_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def betaprime_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native betaprime nnlf; empty observations contribute zero."""
        return self._continuous('betaprime_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def burr_loglikelihood(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native burr loglikelihood; empty observations contribute zero."""
        return self._continuous('burr_loglikelihood', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def burr_nnlf(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native burr nnlf; empty observations contribute zero."""
        return self._continuous('burr_nnlf', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def burr12_loglikelihood(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native burr12 loglikelihood; empty observations contribute zero."""
        return self._continuous('burr12_loglikelihood', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def burr12_nnlf(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native burr12 nnlf; empty observations contribute zero."""
        return self._continuous('burr12_nnlf', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def chi2_loglikelihood(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native chi2 loglikelihood; empty observations contribute zero."""
        return self._continuous('chi2_loglikelihood', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def chi2_nnlf(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native chi2 nnlf; empty observations contribute zero."""
        return self._continuous('chi2_nnlf', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def t_loglikelihood(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native t loglikelihood; empty observations contribute zero."""
        return self._continuous('t_loglikelihood', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def t_nnlf(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native t nnlf; empty observations contribute zero."""
        return self._continuous('t_nnlf', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def pareto_loglikelihood(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native pareto loglikelihood; empty observations contribute zero."""
        return self._continuous('pareto_loglikelihood', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def pareto_nnlf(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native pareto nnlf; empty observations contribute zero."""
        return self._continuous('pareto_nnlf', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def f_loglikelihood(self, data, *, dfn, dfd, loc=0.0, scale=1.0):
        """Evaluate native f loglikelihood; empty observations contribute zero."""
        return self._continuous('f_loglikelihood', data,
            {'dfn': dfn, 'dfd': dfd, 'loc': loc, 'scale': scale})

    def f_nnlf(self, data, *, dfn, dfd, loc=0.0, scale=1.0):
        """Evaluate native f nnlf; empty observations contribute zero."""
        return self._continuous('f_nnlf', data,
            {'dfn': dfn, 'dfd': dfd, 'loc': loc, 'scale': scale})

    def powerlaw_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native powerlaw loglikelihood; empty observations contribute zero."""
        return self._continuous('powerlaw_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def powerlaw_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native powerlaw nnlf; empty observations contribute zero."""
        return self._continuous('powerlaw_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def triang_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native triang loglikelihood; empty observations contribute zero."""
        return self._continuous('triang_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def triang_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native triang nnlf; empty observations contribute zero."""
        return self._continuous('triang_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genpareto_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genpareto loglikelihood; empty observations contribute zero."""
        return self._continuous('genpareto_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genpareto_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genpareto nnlf; empty observations contribute zero."""
        return self._continuous('genpareto_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def arcsine_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native arcsine loglikelihood; empty observations contribute zero."""
        return self._continuous('arcsine_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def arcsine_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native arcsine nnlf; empty observations contribute zero."""
        return self._continuous('arcsine_nnlf', data,
            {'loc': loc, 'scale': scale})

    def lomax_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native lomax loglikelihood; empty observations contribute zero."""
        return self._continuous('lomax_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def lomax_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native lomax nnlf; empty observations contribute zero."""
        return self._continuous('lomax_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def chi_loglikelihood(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native chi loglikelihood; empty observations contribute zero."""
        return self._continuous('chi_loglikelihood', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def chi_nnlf(self, data, *, df, loc=0.0, scale=1.0):
        """Evaluate native chi nnlf; empty observations contribute zero."""
        return self._continuous('chi_nnlf', data,
            {'df': df, 'loc': loc, 'scale': scale})

    def maxwell_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native maxwell loglikelihood; empty observations contribute zero."""
        return self._continuous('maxwell_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def maxwell_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native maxwell nnlf; empty observations contribute zero."""
        return self._continuous('maxwell_nnlf', data,
            {'loc': loc, 'scale': scale})

    def cosine_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native cosine loglikelihood; empty observations contribute zero."""
        return self._continuous('cosine_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def cosine_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native cosine nnlf; empty observations contribute zero."""
        return self._continuous('cosine_nnlf', data,
            {'loc': loc, 'scale': scale})

    def semicircular_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native semicircular loglikelihood; empty observations contribute zero."""
        return self._continuous('semicircular_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def semicircular_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native semicircular nnlf; empty observations contribute zero."""
        return self._continuous('semicircular_nnlf', data,
            {'loc': loc, 'scale': scale})

    def anglit_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native anglit loglikelihood; empty observations contribute zero."""
        return self._continuous('anglit_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def anglit_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native anglit nnlf; empty observations contribute zero."""
        return self._continuous('anglit_nnlf', data,
            {'loc': loc, 'scale': scale})

    def moyal_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native moyal loglikelihood; empty observations contribute zero."""
        return self._continuous('moyal_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def moyal_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native moyal nnlf; empty observations contribute zero."""
        return self._continuous('moyal_nnlf', data,
            {'loc': loc, 'scale': scale})

    def hypsecant_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native hypsecant loglikelihood; empty observations contribute zero."""
        return self._continuous('hypsecant_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def hypsecant_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native hypsecant nnlf; empty observations contribute zero."""
        return self._continuous('hypsecant_nnlf', data,
            {'loc': loc, 'scale': scale})

    def invgauss_loglikelihood(self, data, *, mu, loc=0.0, scale=1.0):
        """Evaluate native invgauss loglikelihood; empty observations contribute zero."""
        return self._continuous('invgauss_loglikelihood', data,
            {'mu_shape': mu, 'loc': loc, 'scale': scale})

    def invgauss_nnlf(self, data, *, mu, loc=0.0, scale=1.0):
        """Evaluate native invgauss nnlf; empty observations contribute zero."""
        return self._continuous('invgauss_nnlf', data,
            {'mu_shape': mu, 'loc': loc, 'scale': scale})

    def levy_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native levy loglikelihood; empty observations contribute zero."""
        return self._continuous('levy_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def levy_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native levy nnlf; empty observations contribute zero."""
        return self._continuous('levy_nnlf', data,
            {'loc': loc, 'scale': scale})

    def loglaplace_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native loglaplace loglikelihood; empty observations contribute zero."""
        return self._continuous('loglaplace_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def loglaplace_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native loglaplace nnlf; empty observations contribute zero."""
        return self._continuous('loglaplace_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def bradford_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native bradford loglikelihood; empty observations contribute zero."""
        return self._continuous('bradford_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def bradford_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native bradford nnlf; empty observations contribute zero."""
        return self._continuous('bradford_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def truncexpon_loglikelihood(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native truncexpon loglikelihood; empty observations contribute zero."""
        return self._continuous('truncexpon_loglikelihood', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def truncexpon_nnlf(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native truncexpon nnlf; empty observations contribute zero."""
        return self._continuous('truncexpon_nnlf', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def fisk_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native fisk loglikelihood; empty observations contribute zero."""
        return self._continuous('fisk_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def fisk_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native fisk nnlf; empty observations contribute zero."""
        return self._continuous('fisk_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def dweibull_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native dweibull loglikelihood; empty observations contribute zero."""
        return self._continuous('dweibull_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def dweibull_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native dweibull nnlf; empty observations contribute zero."""
        return self._continuous('dweibull_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def alpha_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native alpha loglikelihood; empty observations contribute zero."""
        return self._continuous('alpha_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def alpha_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native alpha nnlf; empty observations contribute zero."""
        return self._continuous('alpha_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def fatiguelife_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native fatiguelife loglikelihood; empty observations contribute zero."""
        return self._continuous('fatiguelife_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def fatiguelife_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native fatiguelife nnlf; empty observations contribute zero."""
        return self._continuous('fatiguelife_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genlogistic_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genlogistic loglikelihood; empty observations contribute zero."""
        return self._continuous('genlogistic_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genlogistic_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genlogistic nnlf; empty observations contribute zero."""
        return self._continuous('genlogistic_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def gennorm_loglikelihood(self, data, *, beta, loc=0.0, scale=1.0):
        """Evaluate native gennorm loglikelihood; empty observations contribute zero."""
        return self._continuous('gennorm_loglikelihood', data,
            {'beta': beta, 'loc': loc, 'scale': scale})

    def gennorm_nnlf(self, data, *, beta, loc=0.0, scale=1.0):
        """Evaluate native gennorm nnlf; empty observations contribute zero."""
        return self._continuous('gennorm_nnlf', data,
            {'beta': beta, 'loc': loc, 'scale': scale})

    def nakagami_loglikelihood(self, data, *, nu, loc=0.0, scale=1.0):
        """Evaluate native nakagami loglikelihood; empty observations contribute zero."""
        return self._continuous('nakagami_loglikelihood', data,
            {'nu': nu, 'loc': loc, 'scale': scale})

    def nakagami_nnlf(self, data, *, nu, loc=0.0, scale=1.0):
        """Evaluate native nakagami nnlf; empty observations contribute zero."""
        return self._continuous('nakagami_nnlf', data,
            {'nu': nu, 'loc': loc, 'scale': scale})

    def powernorm_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native powernorm loglikelihood; empty observations contribute zero."""
        return self._continuous('powernorm_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def powernorm_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native powernorm nnlf; empty observations contribute zero."""
        return self._continuous('powernorm_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def loggamma_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native loggamma loglikelihood; empty observations contribute zero."""
        return self._continuous('loggamma_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def loggamma_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native loggamma nnlf; empty observations contribute zero."""
        return self._continuous('loggamma_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def wald_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native wald loglikelihood; empty observations contribute zero."""
        return self._continuous('wald_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def wald_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native wald nnlf; empty observations contribute zero."""
        return self._continuous('wald_nnlf', data,
            {'loc': loc, 'scale': scale})

    def gompertz_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native gompertz loglikelihood; empty observations contribute zero."""
        return self._continuous('gompertz_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def gompertz_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native gompertz nnlf; empty observations contribute zero."""
        return self._continuous('gompertz_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def invweibull_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native invweibull loglikelihood; empty observations contribute zero."""
        return self._continuous('invweibull_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def invweibull_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native invweibull nnlf; empty observations contribute zero."""
        return self._continuous('invweibull_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genhalflogistic_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genhalflogistic loglikelihood; empty observations contribute zero."""
        return self._continuous('genhalflogistic_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genhalflogistic_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genhalflogistic nnlf; empty observations contribute zero."""
        return self._continuous('genhalflogistic_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def exponpow_loglikelihood(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native exponpow loglikelihood; empty observations contribute zero."""
        return self._continuous('exponpow_loglikelihood', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def exponpow_nnlf(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native exponpow nnlf; empty observations contribute zero."""
        return self._continuous('exponpow_nnlf', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def exponweib_loglikelihood(self, data, *, a, c, loc=0.0, scale=1.0):
        """Evaluate native exponweib loglikelihood; empty observations contribute zero."""
        return self._continuous('exponweib_loglikelihood', data,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale})

    def exponweib_nnlf(self, data, *, a, c, loc=0.0, scale=1.0):
        """Evaluate native exponweib nnlf; empty observations contribute zero."""
        return self._continuous('exponweib_nnlf', data,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale})

    def powerlognorm_loglikelihood(self, data, *, c, s, loc=0.0, scale=1.0):
        """Evaluate native powerlognorm loglikelihood; empty observations contribute zero."""
        return self._continuous('powerlognorm_loglikelihood', data,
            {'c': c, 's': s, 'loc': loc, 'scale': scale})

    def powerlognorm_nnlf(self, data, *, c, s, loc=0.0, scale=1.0):
        """Evaluate native powerlognorm nnlf; empty observations contribute zero."""
        return self._continuous('powerlognorm_nnlf', data,
            {'c': c, 's': s, 'loc': loc, 'scale': scale})

    def levy_l_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native levy_l loglikelihood; empty observations contribute zero."""
        return self._continuous('levy_l_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def levy_l_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native levy_l nnlf; empty observations contribute zero."""
        return self._continuous('levy_l_nnlf', data,
            {'loc': loc, 'scale': scale})

    def weibull_max_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native weibull_max loglikelihood; empty observations contribute zero."""
        return self._continuous('weibull_max_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def weibull_max_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native weibull_max nnlf; empty observations contribute zero."""
        return self._continuous('weibull_max_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def rdist_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native rdist loglikelihood; empty observations contribute zero."""
        return self._continuous('rdist_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def rdist_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native rdist nnlf; empty observations contribute zero."""
        return self._continuous('rdist_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def skewcauchy_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native skewcauchy loglikelihood; empty observations contribute zero."""
        return self._continuous('skewcauchy_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def skewcauchy_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native skewcauchy nnlf; empty observations contribute zero."""
        return self._continuous('skewcauchy_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def dgamma_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native dgamma loglikelihood; empty observations contribute zero."""
        return self._continuous('dgamma_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def dgamma_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native dgamma nnlf; empty observations contribute zero."""
        return self._continuous('dgamma_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def laplace_asymmetric_loglikelihood(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native laplace_asymmetric loglikelihood; empty observations contribute zero."""
        return self._continuous('laplace_asymmetric_loglikelihood', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def laplace_asymmetric_nnlf(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native laplace_asymmetric nnlf; empty observations contribute zero."""
        return self._continuous('laplace_asymmetric_nnlf', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def truncnorm_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native truncnorm loglikelihood; empty observations contribute zero."""
        return self._continuous('truncnorm_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def truncnorm_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native truncnorm nnlf; empty observations contribute zero."""
        return self._continuous('truncnorm_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def loguniform_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native loguniform loglikelihood; empty observations contribute zero."""
        return self._continuous('loguniform_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def loguniform_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native loguniform nnlf; empty observations contribute zero."""
        return self._continuous('loguniform_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def foldnorm_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native foldnorm loglikelihood; empty observations contribute zero."""
        return self._continuous('foldnorm_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def foldnorm_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native foldnorm nnlf; empty observations contribute zero."""
        return self._continuous('foldnorm_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def foldcauchy_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native foldcauchy loglikelihood; empty observations contribute zero."""
        return self._continuous('foldcauchy_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def foldcauchy_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native foldcauchy nnlf; empty observations contribute zero."""
        return self._continuous('foldcauchy_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def recipinvgauss_loglikelihood(self, data, *, mu, loc=0.0, scale=1.0):
        """Evaluate native recipinvgauss loglikelihood; empty observations contribute zero."""
        return self._continuous('recipinvgauss_loglikelihood', data,
            {'mu_shape': mu, 'loc': loc, 'scale': scale})

    def recipinvgauss_nnlf(self, data, *, mu, loc=0.0, scale=1.0):
        """Evaluate native recipinvgauss nnlf; empty observations contribute zero."""
        return self._continuous('recipinvgauss_nnlf', data,
            {'mu_shape': mu, 'loc': loc, 'scale': scale})

    def truncpareto_loglikelihood(self, data, *, b, c, loc=0.0, scale=1.0):
        """Evaluate native truncpareto loglikelihood; empty observations contribute zero."""
        return self._continuous('truncpareto_loglikelihood', data,
            {'b': b, 'c': c, 'loc': loc, 'scale': scale})

    def truncpareto_nnlf(self, data, *, b, c, loc=0.0, scale=1.0):
        """Evaluate native truncpareto nnlf; empty observations contribute zero."""
        return self._continuous('truncpareto_nnlf', data,
            {'b': b, 'c': c, 'loc': loc, 'scale': scale})

    def exponnorm_loglikelihood(self, data, *, K, loc=0.0, scale=1.0):
        """Evaluate native exponnorm loglikelihood; empty observations contribute zero."""
        return self._continuous('exponnorm_loglikelihood', data,
            {'k': K, 'loc': loc, 'scale': scale})

    def exponnorm_nnlf(self, data, *, K, loc=0.0, scale=1.0):
        """Evaluate native exponnorm nnlf; empty observations contribute zero."""
        return self._continuous('exponnorm_nnlf', data,
            {'k': K, 'loc': loc, 'scale': scale})

    def johnsonsb_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native johnsonsb loglikelihood; empty observations contribute zero."""
        return self._continuous('johnsonsb_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def johnsonsb_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native johnsonsb nnlf; empty observations contribute zero."""
        return self._continuous('johnsonsb_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def johnsonsu_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native johnsonsu loglikelihood; empty observations contribute zero."""
        return self._continuous('johnsonsu_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def johnsonsu_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native johnsonsu nnlf; empty observations contribute zero."""
        return self._continuous('johnsonsu_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def trapezoid_loglikelihood(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native trapezoid loglikelihood; empty observations contribute zero."""
        return self._continuous('trapezoid_loglikelihood', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def trapezoid_nnlf(self, data, *, c, d, loc=0.0, scale=1.0):
        """Evaluate native trapezoid nnlf; empty observations contribute zero."""
        return self._continuous('trapezoid_nnlf', data,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale})

    def mielke_loglikelihood(self, data, *, k, s, loc=0.0, scale=1.0):
        """Evaluate native mielke loglikelihood; empty observations contribute zero."""
        return self._continuous('mielke_loglikelihood', data,
            {'k': k, 's': s, 'loc': loc, 'scale': scale})

    def mielke_nnlf(self, data, *, k, s, loc=0.0, scale=1.0):
        """Evaluate native mielke nnlf; empty observations contribute zero."""
        return self._continuous('mielke_nnlf', data,
            {'k': k, 's': s, 'loc': loc, 'scale': scale})

    def gibrat_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gibrat loglikelihood; empty observations contribute zero."""
        return self._continuous('gibrat_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def gibrat_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native gibrat nnlf; empty observations contribute zero."""
        return self._continuous('gibrat_nnlf', data,
            {'loc': loc, 'scale': scale})

    def wrapcauchy_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native wrapcauchy loglikelihood; empty observations contribute zero."""
        return self._continuous('wrapcauchy_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def wrapcauchy_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native wrapcauchy nnlf; empty observations contribute zero."""
        return self._continuous('wrapcauchy_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genextreme_loglikelihood(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genextreme loglikelihood; empty observations contribute zero."""
        return self._continuous('genextreme_loglikelihood', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def genextreme_nnlf(self, data, *, c, loc=0.0, scale=1.0):
        """Evaluate native genextreme nnlf; empty observations contribute zero."""
        return self._continuous('genextreme_nnlf', data,
            {'c': c, 'loc': loc, 'scale': scale})

    def kappa3_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native kappa3 loglikelihood; empty observations contribute zero."""
        return self._continuous('kappa3_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def kappa3_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native kappa3 nnlf; empty observations contribute zero."""
        return self._continuous('kappa3_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def kappa4_loglikelihood(self, data, *, h, k, loc=0.0, scale=1.0):
        """Evaluate native kappa4 loglikelihood; empty observations contribute zero."""
        return self._continuous('kappa4_loglikelihood', data,
            {'h': h, 'k': k, 'loc': loc, 'scale': scale})

    def kappa4_nnlf(self, data, *, h, k, loc=0.0, scale=1.0):
        """Evaluate native kappa4 nnlf; empty observations contribute zero."""
        return self._continuous('kappa4_nnlf', data,
            {'h': h, 'k': k, 'loc': loc, 'scale': scale})

    def truncweibull_min_loglikelihood(self, data, *, c, a, b, loc=0.0, scale=1.0):
        """Evaluate native truncweibull_min loglikelihood; empty observations contribute zero."""
        return self._continuous('truncweibull_min_loglikelihood', data,
            {'c': c, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def truncweibull_min_nnlf(self, data, *, c, a, b, loc=0.0, scale=1.0):
        """Evaluate native truncweibull_min nnlf; empty observations contribute zero."""
        return self._continuous('truncweibull_min_nnlf', data,
            {'c': c, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def gengamma_loglikelihood(self, data, *, a, c, loc=0.0, scale=1.0):
        """Evaluate native gengamma loglikelihood; empty observations contribute zero."""
        return self._continuous('gengamma_loglikelihood', data,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale})

    def gengamma_nnlf(self, data, *, a, c, loc=0.0, scale=1.0):
        """Evaluate native gengamma nnlf; empty observations contribute zero."""
        return self._continuous('gengamma_nnlf', data,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale})

    def halfgennorm_loglikelihood(self, data, *, beta, loc=0.0, scale=1.0):
        """Evaluate native halfgennorm loglikelihood; empty observations contribute zero."""
        return self._continuous('halfgennorm_loglikelihood', data,
            {'beta': beta, 'loc': loc, 'scale': scale})

    def halfgennorm_nnlf(self, data, *, beta, loc=0.0, scale=1.0):
        """Evaluate native halfgennorm nnlf; empty observations contribute zero."""
        return self._continuous('halfgennorm_nnlf', data,
            {'beta': beta, 'loc': loc, 'scale': scale})

    def argus_loglikelihood(self, data, *, chi, loc=0.0, scale=1.0):
        """Evaluate native argus loglikelihood; empty observations contribute zero."""
        return self._continuous('argus_loglikelihood', data,
            {'chi': chi, 'loc': loc, 'scale': scale})

    def argus_nnlf(self, data, *, chi, loc=0.0, scale=1.0):
        """Evaluate native argus nnlf; empty observations contribute zero."""
        return self._continuous('argus_nnlf', data,
            {'chi': chi, 'loc': loc, 'scale': scale})

    def erlang_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native erlang loglikelihood; empty observations contribute zero."""
        return self._continuous('erlang_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def erlang_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native erlang nnlf; empty observations contribute zero."""
        return self._continuous('erlang_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def crystalball_loglikelihood(self, data, *, beta, m, loc=0.0, scale=1.0):
        """Evaluate native crystalball loglikelihood; empty observations contribute zero."""
        return self._continuous('crystalball_loglikelihood', data,
            {'beta': beta, 'm': m, 'loc': loc, 'scale': scale})

    def crystalball_nnlf(self, data, *, beta, m, loc=0.0, scale=1.0):
        """Evaluate native crystalball nnlf; empty observations contribute zero."""
        return self._continuous('crystalball_nnlf', data,
            {'beta': beta, 'm': m, 'loc': loc, 'scale': scale})

    def jf_skew_t_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native jf_skew_t loglikelihood; empty observations contribute zero."""
        return self._continuous('jf_skew_t_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def jf_skew_t_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native jf_skew_t nnlf; empty observations contribute zero."""
        return self._continuous('jf_skew_t_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def pearson3_loglikelihood(self, data, *, skew, loc=0.0, scale=1.0):
        """Evaluate native pearson3 loglikelihood; empty observations contribute zero."""
        return self._continuous('pearson3_loglikelihood', data,
            {'skew': skew, 'loc': loc, 'scale': scale})

    def pearson3_nnlf(self, data, *, skew, loc=0.0, scale=1.0):
        """Evaluate native pearson3 nnlf; empty observations contribute zero."""
        return self._continuous('pearson3_nnlf', data,
            {'skew': skew, 'loc': loc, 'scale': scale})

    def rel_breitwigner_loglikelihood(self, data, *, rho, loc=0.0, scale=1.0):
        """Evaluate native rel_breitwigner loglikelihood; empty observations contribute zero."""
        return self._continuous('rel_breitwigner_loglikelihood', data,
            {'rho': rho, 'loc': loc, 'scale': scale})

    def rel_breitwigner_nnlf(self, data, *, rho, loc=0.0, scale=1.0):
        """Evaluate native rel_breitwigner nnlf; empty observations contribute zero."""
        return self._continuous('rel_breitwigner_nnlf', data,
            {'rho': rho, 'loc': loc, 'scale': scale})

    def genexpon_loglikelihood(self, data, *, a, b, c, loc=0.0, scale=1.0):
        """Evaluate native genexpon loglikelihood; empty observations contribute zero."""
        return self._continuous('genexpon_loglikelihood', data,
            {'a': a, 'b': b, 'c': c, 'loc': loc, 'scale': scale})

    def genexpon_nnlf(self, data, *, a, b, c, loc=0.0, scale=1.0):
        """Evaluate native genexpon nnlf; empty observations contribute zero."""
        return self._continuous('genexpon_nnlf', data,
            {'a': a, 'b': b, 'c': c, 'loc': loc, 'scale': scale})

    def skewnorm_loglikelihood(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native skewnorm loglikelihood; empty observations contribute zero."""
        return self._continuous('skewnorm_loglikelihood', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def skewnorm_nnlf(self, data, *, a, loc=0.0, scale=1.0):
        """Evaluate native skewnorm nnlf; empty observations contribute zero."""
        return self._continuous('skewnorm_nnlf', data,
            {'a': a, 'loc': loc, 'scale': scale})

    def tukeylambda_loglikelihood(self, data, *, lam, loc=0.0, scale=1.0):
        """Evaluate native tukeylambda loglikelihood; empty observations contribute zero."""
        return self._continuous('tukeylambda_loglikelihood', data,
            {'lam': lam, 'loc': loc, 'scale': scale})

    def tukeylambda_nnlf(self, data, *, lam, loc=0.0, scale=1.0):
        """Evaluate native tukeylambda nnlf; empty observations contribute zero."""
        return self._continuous('tukeylambda_nnlf', data,
            {'lam': lam, 'loc': loc, 'scale': scale})

    def rice_loglikelihood(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native rice loglikelihood; empty observations contribute zero."""
        return self._continuous('rice_loglikelihood', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def rice_nnlf(self, data, *, b, loc=0.0, scale=1.0):
        """Evaluate native rice nnlf; empty observations contribute zero."""
        return self._continuous('rice_nnlf', data,
            {'b': b, 'loc': loc, 'scale': scale})

    def dpareto_lognorm_loglikelihood(self, data, *, u, s, a, b, loc=0.0, scale=1.0):
        """Evaluate native dpareto_lognorm loglikelihood; empty observations contribute zero."""
        return self._continuous('dpareto_lognorm_loglikelihood', data,
            {'u': u, 's': s, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def dpareto_lognorm_nnlf(self, data, *, u, s, a, b, loc=0.0, scale=1.0):
        """Evaluate native dpareto_lognorm nnlf; empty observations contribute zero."""
        return self._continuous('dpareto_lognorm_nnlf', data,
            {'u': u, 's': s, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def vonmises_loglikelihood(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native vonmises loglikelihood; empty observations contribute zero."""
        return self._continuous('vonmises_loglikelihood', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def vonmises_nnlf(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native vonmises nnlf; empty observations contribute zero."""
        return self._continuous('vonmises_nnlf', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def vonmises_line_loglikelihood(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native vonmises_line loglikelihood; empty observations contribute zero."""
        return self._continuous('vonmises_line_loglikelihood', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def vonmises_line_nnlf(self, data, *, kappa, loc=0.0, scale=1.0):
        """Evaluate native vonmises_line nnlf; empty observations contribute zero."""
        return self._continuous('vonmises_line_nnlf', data,
            {'kappa': kappa, 'loc': loc, 'scale': scale})

    def kstwobign_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native kstwobign loglikelihood; empty observations contribute zero."""
        return self._continuous('kstwobign_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def kstwobign_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native kstwobign nnlf; empty observations contribute zero."""
        return self._continuous('kstwobign_nnlf', data,
            {'loc': loc, 'scale': scale})

    def irwinhall_loglikelihood(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native irwinhall loglikelihood; empty observations contribute zero."""
        return self._continuous('irwinhall_loglikelihood', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def irwinhall_nnlf(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native irwinhall nnlf; empty observations contribute zero."""
        return self._continuous('irwinhall_nnlf', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def ksone_loglikelihood(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native ksone loglikelihood; empty observations contribute zero."""
        return self._continuous('ksone_loglikelihood', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def ksone_nnlf(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native ksone nnlf; empty observations contribute zero."""
        return self._continuous('ksone_nnlf', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def kstwo_loglikelihood(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native kstwo loglikelihood; empty observations contribute zero."""
        return self._continuous('kstwo_loglikelihood', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def kstwo_nnlf(self, data, *, n, loc=0.0, scale=1.0):
        """Evaluate native kstwo nnlf; empty observations contribute zero."""
        return self._continuous('kstwo_nnlf', data,
            {'n': n, 'loc': loc, 'scale': scale})

    def levy_stable_loglikelihood(self, data, *, alpha, beta, loc=0.0, scale=1.0):
        """Evaluate native levy_stable loglikelihood; empty observations contribute zero."""
        return self._continuous('levy_stable_loglikelihood', data,
            {'alpha': alpha, 'beta': beta, 'loc': loc, 'scale': scale})

    def levy_stable_nnlf(self, data, *, alpha, beta, loc=0.0, scale=1.0):
        """Evaluate native levy_stable nnlf; empty observations contribute zero."""
        return self._continuous('levy_stable_nnlf', data,
            {'alpha': alpha, 'beta': beta, 'loc': loc, 'scale': scale})

    def studentized_range_loglikelihood(self, data, *, k, df, loc=0.0, scale=1.0):
        """Evaluate native studentized_range loglikelihood; empty observations contribute zero."""
        return self._continuous('studentized_range_loglikelihood', data,
            {'k': k, 'df': df, 'loc': loc, 'scale': scale})

    def studentized_range_nnlf(self, data, *, k, df, loc=0.0, scale=1.0):
        """Evaluate native studentized_range nnlf; empty observations contribute zero."""
        return self._continuous('studentized_range_nnlf', data,
            {'k': k, 'df': df, 'loc': loc, 'scale': scale})

    def ncx2_loglikelihood(self, data, *, df, nc, loc=0.0, scale=1.0):
        """Evaluate native ncx2 loglikelihood; empty observations contribute zero."""
        return self._continuous('ncx2_loglikelihood', data,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale})

    def ncx2_nnlf(self, data, *, df, nc, loc=0.0, scale=1.0):
        """Evaluate native ncx2 nnlf; empty observations contribute zero."""
        return self._continuous('ncx2_nnlf', data,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale})

    def ncf_loglikelihood(self, data, *, dfn, dfd, nc, loc=0.0, scale=1.0):
        """Evaluate native ncf loglikelihood; empty observations contribute zero."""
        return self._continuous('ncf_loglikelihood', data,
            {'dfn': dfn, 'dfd': dfd, 'nc': nc, 'loc': loc, 'scale': scale})

    def ncf_nnlf(self, data, *, dfn, dfd, nc, loc=0.0, scale=1.0):
        """Evaluate native ncf nnlf; empty observations contribute zero."""
        return self._continuous('ncf_nnlf', data,
            {'dfn': dfn, 'dfd': dfd, 'nc': nc, 'loc': loc, 'scale': scale})

    def geninvgauss_loglikelihood(self, data, *, p, b, loc=0.0, scale=1.0):
        """Evaluate native geninvgauss loglikelihood; empty observations contribute zero."""
        return self._continuous('geninvgauss_loglikelihood', data,
            {'p': p, 'b': b, 'loc': loc, 'scale': scale})

    def geninvgauss_nnlf(self, data, *, p, b, loc=0.0, scale=1.0):
        """Evaluate native geninvgauss nnlf; empty observations contribute zero."""
        return self._continuous('geninvgauss_nnlf', data,
            {'p': p, 'b': b, 'loc': loc, 'scale': scale})

    def norminvgauss_loglikelihood(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native norminvgauss loglikelihood; empty observations contribute zero."""
        return self._continuous('norminvgauss_loglikelihood', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def norminvgauss_nnlf(self, data, *, a, b, loc=0.0, scale=1.0):
        """Evaluate native norminvgauss nnlf; empty observations contribute zero."""
        return self._continuous('norminvgauss_nnlf', data,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def genhyperbolic_loglikelihood(self, data, *, p, a, b, loc=0.0, scale=1.0):
        """Evaluate native genhyperbolic loglikelihood; empty observations contribute zero."""
        return self._continuous('genhyperbolic_loglikelihood', data,
            {'p': p, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def genhyperbolic_nnlf(self, data, *, p, a, b, loc=0.0, scale=1.0):
        """Evaluate native genhyperbolic nnlf; empty observations contribute zero."""
        return self._continuous('genhyperbolic_nnlf', data,
            {'p': p, 'a': a, 'b': b, 'loc': loc, 'scale': scale})

    def nct_loglikelihood(self, data, *, df, nc, loc=0.0, scale=1.0):
        """Evaluate native nct loglikelihood; empty observations contribute zero."""
        return self._continuous('nct_loglikelihood', data,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale})

    def nct_nnlf(self, data, *, df, nc, loc=0.0, scale=1.0):
        """Evaluate native nct nnlf; empty observations contribute zero."""
        return self._continuous('nct_nnlf', data,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale})

    def gausshyper_loglikelihood(self, data, *, a, b, c, z, loc=0.0, scale=1.0):
        """Evaluate native gausshyper loglikelihood; empty observations contribute zero."""
        return self._continuous('gausshyper_loglikelihood', data,
            {'a': a, 'b': b, 'c': c, 'z': z, 'loc': loc, 'scale': scale})

    def gausshyper_nnlf(self, data, *, a, b, c, z, loc=0.0, scale=1.0):
        """Evaluate native gausshyper nnlf; empty observations contribute zero."""
        return self._continuous('gausshyper_nnlf', data,
            {'a': a, 'b': b, 'c': c, 'z': z, 'loc': loc, 'scale': scale})

    def landau_loglikelihood(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native landau loglikelihood; empty observations contribute zero."""
        return self._continuous('landau_loglikelihood', data,
            {'loc': loc, 'scale': scale})

    def landau_nnlf(self, data, *, loc=0.0, scale=1.0):
        """Evaluate native landau nnlf; empty observations contribute zero."""
        return self._continuous('landau_nnlf', data,
            {'loc': loc, 'scale': scale})
