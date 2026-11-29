# SPDX-License-Identifier: MIT
"""Ordinary likelihoods through the native discrete public generics."""
import numpy as np
from ._runtime import Distribution


class Likelihoods:
    """Log likelihood and NNLF for 21 discrete families, with native numerical semantics."""
    def __init__(self, api):
        self._bridge = api.likelihood_bridge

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
