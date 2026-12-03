# SPDX-License-Identifier: MIT
"""Bounded native fits with caller-owned results and explicit convergence status."""
from dataclasses import dataclass
import numpy as np
from ._runtime import Distribution, ArrayGroup
from ._fit_batches import FitBatchMethods, BatchFitResult


@dataclass(frozen=True)
class FitResult:
    """Native optimizer result; status 1/3/4 is returned without raising."""
    params: np.ndarray
    nllf: float
    iterations: int
    evaluations: int
    status: int
    success: bool


class BoundedFits(FitBatchMethods):
    """130 native families: 109 continuous (also censored) and 21 discrete."""
    def __init__(self, api):
        self._bridge = api.fit_bridge
        self._batch_bridge = getattr(api, "fit_batch", None)

    @staticmethod
    def _vector(values, name):
        result = Distribution._real_array(values, name)
        if result.ndim != 1:
            raise ValueError(f'{name} must be a vector')
        return result

    def _evaluate(self, family, count, data, lower, upper, guess, max_iter,
                  tolerance, *, censored=False, left=None, right=None, interval=None,
                  integer_data=False):
        lower = self._vector(lower, 'lower')
        upper = self._vector(upper, 'upper')
        start = np.zeros(count) if guess is None else self._vector(guess, 'guess')
        if any(a.size != count for a in (lower, upper, start)):
            raise ValueError(f'{family} requires {count} parameters in canonical order')
        if integer_data:
            exact = ArrayGroup._integer_array(data, 'data')
            if exact.ndim != 1:
                raise ValueError('data must be a vector')
        else:
            exact = self._vector([] if data is None else data, 'data')
        if censored:
            left = self._vector([] if left is None else left, 'left')
            right = self._vector([] if right is None else right, 'right')
            bounds = Distribution._real_array(
                np.empty((0, 2)) if interval is None else interval, 'interval')
            if bounds.shape == (0,):
                bounds = bounds.reshape(0, 2)
            if bounds.ndim != 2 or bounds.shape[1] != 2:
                raise ValueError('interval must have shape (n_interval,2)')
            arrays = [exact, left, right, bounds[:, 0], bounds[:, 1]]
        else:
            arrays = [exact]
        arrays.extend((lower, upper, start))
        # User input aliases are harmless mathematically; supply disjoint C buffers.
        for i, array in enumerate(arrays):
            if any(np.may_share_memory(array, previous) for previous in arrays[:i]):
                arrays[i] = array.copy()
        method = family + ('_censored' if censored else '')
        value = getattr(self._bridge, method)(
            *arrays, has_guess=int(guess is not None), max_iter=max_iter, tolerance=tolerance)
        if value.status:
            raise ValueError(f'Fit adapter failed: status {value.status}')
        result = value.outputs
        if result['fit_status'] == 2:
            raise ValueError('Native fit rejected bounds, guess, controls, or family constraints')
        return FitResult(result['params'], float(result['nllf']), int(result['iterations']),
                         int(result['evaluations']), int(result['fit_status']),
                         bool(result['success']))

    def normal(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit normal; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('normal', 2, data, lower, upper, guess, max_iter, tolerance)

    def normal_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit normal to exact, left/right and interval-censored observations."""
        return self._evaluate('normal', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def exponential(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit exponential; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('exponential', 2, data, lower, upper, guess, max_iter, tolerance)

    def exponential_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit exponential to exact, left/right and interval-censored observations."""
        return self._evaluate('exponential', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def logistic(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit logistic; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('logistic', 2, data, lower, upper, guess, max_iter, tolerance)

    def logistic_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit logistic to exact, left/right and interval-censored observations."""
        return self._evaluate('logistic', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def laplace(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit laplace; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('laplace', 2, data, lower, upper, guess, max_iter, tolerance)

    def laplace_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit laplace to exact, left/right and interval-censored observations."""
        return self._evaluate('laplace', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def cauchy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit cauchy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('cauchy', 2, data, lower, upper, guess, max_iter, tolerance)

    def cauchy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit cauchy to exact, left/right and interval-censored observations."""
        return self._evaluate('cauchy', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def rayleigh(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit rayleigh; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('rayleigh', 2, data, lower, upper, guess, max_iter, tolerance)

    def rayleigh_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit rayleigh to exact, left/right and interval-censored observations."""
        return self._evaluate('rayleigh', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def halfnorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit halfnorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('halfnorm', 2, data, lower, upper, guess, max_iter, tolerance)

    def halfnorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit halfnorm to exact, left/right and interval-censored observations."""
        return self._evaluate('halfnorm', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def halfcauchy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit halfcauchy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('halfcauchy', 2, data, lower, upper, guess, max_iter, tolerance)

    def halfcauchy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit halfcauchy to exact, left/right and interval-censored observations."""
        return self._evaluate('halfcauchy', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def halflogistic(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit halflogistic; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('halflogistic', 2, data, lower, upper, guess, max_iter, tolerance)

    def halflogistic_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit halflogistic to exact, left/right and interval-censored observations."""
        return self._evaluate('halflogistic', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def gumbel_r(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gumbel_r; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gumbel_r', 2, data, lower, upper, guess, max_iter, tolerance)

    def gumbel_r_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gumbel_r to exact, left/right and interval-censored observations."""
        return self._evaluate('gumbel_r', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def gumbel_l(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gumbel_l; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gumbel_l', 2, data, lower, upper, guess, max_iter, tolerance)

    def gumbel_l_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gumbel_l to exact, left/right and interval-censored observations."""
        return self._evaluate('gumbel_l', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def uniform(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit uniform; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('uniform', 2, data, lower, upper, guess, max_iter, tolerance)

    def uniform_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit uniform to exact, left/right and interval-censored observations."""
        return self._evaluate('uniform', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def weibull(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit weibull; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('weibull', 3, data, lower, upper, guess, max_iter, tolerance)

    def weibull_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit weibull to exact, left/right and interval-censored observations."""
        return self._evaluate('weibull', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def lognormal(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit lognormal; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('lognormal', 3, data, lower, upper, guess, max_iter, tolerance)

    def lognormal_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit lognormal to exact, left/right and interval-censored observations."""
        return self._evaluate('lognormal', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def gamma(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gamma; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gamma', 3, data, lower, upper, guess, max_iter, tolerance)

    def gamma_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gamma to exact, left/right and interval-censored observations."""
        return self._evaluate('gamma', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def beta(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit beta; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('beta', 4, data, lower, upper, guess, max_iter, tolerance)

    def beta_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit beta to exact, left/right and interval-censored observations."""
        return self._evaluate('beta', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def invgamma(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit invgamma; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('invgamma', 3, data, lower, upper, guess, max_iter, tolerance)

    def invgamma_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit invgamma to exact, left/right and interval-censored observations."""
        return self._evaluate('invgamma', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def betaprime(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit betaprime; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('betaprime', 4, data, lower, upper, guess, max_iter, tolerance)

    def betaprime_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit betaprime to exact, left/right and interval-censored observations."""
        return self._evaluate('betaprime', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def burr(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit burr; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('burr', 4, data, lower, upper, guess, max_iter, tolerance)

    def burr_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit burr to exact, left/right and interval-censored observations."""
        return self._evaluate('burr', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def burr12(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit burr12; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('burr12', 4, data, lower, upper, guess, max_iter, tolerance)

    def burr12_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit burr12 to exact, left/right and interval-censored observations."""
        return self._evaluate('burr12', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def chi2(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit chi2; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('chi2', 3, data, lower, upper, guess, max_iter, tolerance)

    def chi2_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit chi2 to exact, left/right and interval-censored observations."""
        return self._evaluate('chi2', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def t(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit t; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('t', 3, data, lower, upper, guess, max_iter, tolerance)

    def t_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit t to exact, left/right and interval-censored observations."""
        return self._evaluate('t', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def pareto(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit pareto; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('pareto', 3, data, lower, upper, guess, max_iter, tolerance)

    def pareto_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit pareto to exact, left/right and interval-censored observations."""
        return self._evaluate('pareto', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def f(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit f; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('f', 4, data, lower, upper, guess, max_iter, tolerance)

    def f_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit f to exact, left/right and interval-censored observations."""
        return self._evaluate('f', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def powerlaw(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit powerlaw; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('powerlaw', 3, data, lower, upper, guess, max_iter, tolerance)

    def powerlaw_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit powerlaw to exact, left/right and interval-censored observations."""
        return self._evaluate('powerlaw', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def triang(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit triang; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('triang', 3, data, lower, upper, guess, max_iter, tolerance)

    def triang_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit triang to exact, left/right and interval-censored observations."""
        return self._evaluate('triang', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genpareto(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genpareto; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genpareto', 3, data, lower, upper, guess, max_iter, tolerance)

    def genpareto_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genpareto to exact, left/right and interval-censored observations."""
        return self._evaluate('genpareto', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def arcsine(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit arcsine; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('arcsine', 2, data, lower, upper, guess, max_iter, tolerance)

    def arcsine_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit arcsine to exact, left/right and interval-censored observations."""
        return self._evaluate('arcsine', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def lomax(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit lomax; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('lomax', 3, data, lower, upper, guess, max_iter, tolerance)

    def lomax_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit lomax to exact, left/right and interval-censored observations."""
        return self._evaluate('lomax', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def chi(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit chi; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('chi', 3, data, lower, upper, guess, max_iter, tolerance)

    def chi_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit chi to exact, left/right and interval-censored observations."""
        return self._evaluate('chi', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def maxwell(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit maxwell; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('maxwell', 2, data, lower, upper, guess, max_iter, tolerance)

    def maxwell_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit maxwell to exact, left/right and interval-censored observations."""
        return self._evaluate('maxwell', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def cosine(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit cosine; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('cosine', 2, data, lower, upper, guess, max_iter, tolerance)

    def cosine_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit cosine to exact, left/right and interval-censored observations."""
        return self._evaluate('cosine', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def semicircular(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit semicircular; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('semicircular', 2, data, lower, upper, guess, max_iter, tolerance)

    def semicircular_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit semicircular to exact, left/right and interval-censored observations."""
        return self._evaluate('semicircular', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def anglit(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit anglit; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('anglit', 2, data, lower, upper, guess, max_iter, tolerance)

    def anglit_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit anglit to exact, left/right and interval-censored observations."""
        return self._evaluate('anglit', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def moyal(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit moyal; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('moyal', 2, data, lower, upper, guess, max_iter, tolerance)

    def moyal_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit moyal to exact, left/right and interval-censored observations."""
        return self._evaluate('moyal', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def hypsecant(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit hypsecant; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('hypsecant', 2, data, lower, upper, guess, max_iter, tolerance)

    def hypsecant_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit hypsecant to exact, left/right and interval-censored observations."""
        return self._evaluate('hypsecant', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def invgauss(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit invgauss; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('invgauss', 3, data, lower, upper, guess, max_iter, tolerance)

    def invgauss_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit invgauss to exact, left/right and interval-censored observations."""
        return self._evaluate('invgauss', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def levy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit levy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('levy', 2, data, lower, upper, guess, max_iter, tolerance)

    def levy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit levy to exact, left/right and interval-censored observations."""
        return self._evaluate('levy', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def loglaplace(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit loglaplace; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('loglaplace', 3, data, lower, upper, guess, max_iter, tolerance)

    def loglaplace_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit loglaplace to exact, left/right and interval-censored observations."""
        return self._evaluate('loglaplace', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def bradford(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit bradford; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('bradford', 3, data, lower, upper, guess, max_iter, tolerance)

    def bradford_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit bradford to exact, left/right and interval-censored observations."""
        return self._evaluate('bradford', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def truncexpon(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit truncexpon; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('truncexpon', 3, data, lower, upper, guess, max_iter, tolerance)

    def truncexpon_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit truncexpon to exact, left/right and interval-censored observations."""
        return self._evaluate('truncexpon', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def fisk(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit fisk; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('fisk', 3, data, lower, upper, guess, max_iter, tolerance)

    def fisk_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit fisk to exact, left/right and interval-censored observations."""
        return self._evaluate('fisk', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def dweibull(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit dweibull; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('dweibull', 3, data, lower, upper, guess, max_iter, tolerance)

    def dweibull_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit dweibull to exact, left/right and interval-censored observations."""
        return self._evaluate('dweibull', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def alpha(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit alpha; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('alpha', 3, data, lower, upper, guess, max_iter, tolerance)

    def alpha_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit alpha to exact, left/right and interval-censored observations."""
        return self._evaluate('alpha', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def fatiguelife(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit fatiguelife; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('fatiguelife', 3, data, lower, upper, guess, max_iter, tolerance)

    def fatiguelife_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit fatiguelife to exact, left/right and interval-censored observations."""
        return self._evaluate('fatiguelife', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genlogistic(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genlogistic; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genlogistic', 3, data, lower, upper, guess, max_iter, tolerance)

    def genlogistic_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genlogistic to exact, left/right and interval-censored observations."""
        return self._evaluate('genlogistic', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def gennorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gennorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gennorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def gennorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gennorm to exact, left/right and interval-censored observations."""
        return self._evaluate('gennorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def nakagami(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit nakagami; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('nakagami', 3, data, lower, upper, guess, max_iter, tolerance)

    def nakagami_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit nakagami to exact, left/right and interval-censored observations."""
        return self._evaluate('nakagami', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def powernorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit powernorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('powernorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def powernorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit powernorm to exact, left/right and interval-censored observations."""
        return self._evaluate('powernorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def loggamma(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit loggamma; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('loggamma', 3, data, lower, upper, guess, max_iter, tolerance)

    def loggamma_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit loggamma to exact, left/right and interval-censored observations."""
        return self._evaluate('loggamma', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def wald(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit wald; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('wald', 2, data, lower, upper, guess, max_iter, tolerance)

    def wald_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit wald to exact, left/right and interval-censored observations."""
        return self._evaluate('wald', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def gompertz(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gompertz; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gompertz', 3, data, lower, upper, guess, max_iter, tolerance)

    def gompertz_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gompertz to exact, left/right and interval-censored observations."""
        return self._evaluate('gompertz', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def invweibull(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit invweibull; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('invweibull', 3, data, lower, upper, guess, max_iter, tolerance)

    def invweibull_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit invweibull to exact, left/right and interval-censored observations."""
        return self._evaluate('invweibull', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genhalflogistic(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genhalflogistic; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genhalflogistic', 3, data, lower, upper, guess, max_iter, tolerance)

    def genhalflogistic_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genhalflogistic to exact, left/right and interval-censored observations."""
        return self._evaluate('genhalflogistic', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def exponpow(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit exponpow; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('exponpow', 3, data, lower, upper, guess, max_iter, tolerance)

    def exponpow_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit exponpow to exact, left/right and interval-censored observations."""
        return self._evaluate('exponpow', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def exponweib(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit exponweib; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('exponweib', 4, data, lower, upper, guess, max_iter, tolerance)

    def exponweib_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit exponweib to exact, left/right and interval-censored observations."""
        return self._evaluate('exponweib', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def powerlognorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit powerlognorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('powerlognorm', 4, data, lower, upper, guess, max_iter, tolerance)

    def powerlognorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit powerlognorm to exact, left/right and interval-censored observations."""
        return self._evaluate('powerlognorm', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def levy_l(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit levy_l; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('levy_l', 2, data, lower, upper, guess, max_iter, tolerance)

    def levy_l_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit levy_l to exact, left/right and interval-censored observations."""
        return self._evaluate('levy_l', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def weibull_max(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit weibull_max; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('weibull_max', 3, data, lower, upper, guess, max_iter, tolerance)

    def weibull_max_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit weibull_max to exact, left/right and interval-censored observations."""
        return self._evaluate('weibull_max', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def rdist(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit rdist; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('rdist', 3, data, lower, upper, guess, max_iter, tolerance)

    def rdist_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit rdist to exact, left/right and interval-censored observations."""
        return self._evaluate('rdist', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def skewcauchy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit skewcauchy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('skewcauchy', 3, data, lower, upper, guess, max_iter, tolerance)

    def skewcauchy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit skewcauchy to exact, left/right and interval-censored observations."""
        return self._evaluate('skewcauchy', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def dgamma(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit dgamma; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('dgamma', 3, data, lower, upper, guess, max_iter, tolerance)

    def dgamma_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit dgamma to exact, left/right and interval-censored observations."""
        return self._evaluate('dgamma', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def laplace_asymmetric(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit laplace_asymmetric; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('laplace_asymmetric', 3, data, lower, upper, guess, max_iter, tolerance)

    def laplace_asymmetric_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit laplace_asymmetric to exact, left/right and interval-censored observations."""
        return self._evaluate('laplace_asymmetric', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def truncnorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit truncnorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('truncnorm', 4, data, lower, upper, guess, max_iter, tolerance)

    def truncnorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit truncnorm to exact, left/right and interval-censored observations."""
        return self._evaluate('truncnorm', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def loguniform(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit loguniform; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('loguniform', 4, data, lower, upper, guess, max_iter, tolerance)

    def loguniform_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit loguniform to exact, left/right and interval-censored observations."""
        return self._evaluate('loguniform', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def foldnorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit foldnorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('foldnorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def foldnorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit foldnorm to exact, left/right and interval-censored observations."""
        return self._evaluate('foldnorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def foldcauchy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit foldcauchy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('foldcauchy', 3, data, lower, upper, guess, max_iter, tolerance)

    def foldcauchy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit foldcauchy to exact, left/right and interval-censored observations."""
        return self._evaluate('foldcauchy', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def recipinvgauss(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit recipinvgauss; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('recipinvgauss', 3, data, lower, upper, guess, max_iter, tolerance)

    def recipinvgauss_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit recipinvgauss to exact, left/right and interval-censored observations."""
        return self._evaluate('recipinvgauss', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def truncpareto(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit truncpareto; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('truncpareto', 4, data, lower, upper, guess, max_iter, tolerance)

    def truncpareto_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit truncpareto to exact, left/right and interval-censored observations."""
        return self._evaluate('truncpareto', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def exponnorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit exponnorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('exponnorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def exponnorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit exponnorm to exact, left/right and interval-censored observations."""
        return self._evaluate('exponnorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def johnsonsb(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit johnsonsb; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('johnsonsb', 4, data, lower, upper, guess, max_iter, tolerance)

    def johnsonsb_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit johnsonsb to exact, left/right and interval-censored observations."""
        return self._evaluate('johnsonsb', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def johnsonsu(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit johnsonsu; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('johnsonsu', 4, data, lower, upper, guess, max_iter, tolerance)

    def johnsonsu_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit johnsonsu to exact, left/right and interval-censored observations."""
        return self._evaluate('johnsonsu', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def trapezoid(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit trapezoid; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('trapezoid', 4, data, lower, upper, guess, max_iter, tolerance)

    def trapezoid_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit trapezoid to exact, left/right and interval-censored observations."""
        return self._evaluate('trapezoid', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def mielke(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit mielke; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('mielke', 4, data, lower, upper, guess, max_iter, tolerance)

    def mielke_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit mielke to exact, left/right and interval-censored observations."""
        return self._evaluate('mielke', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def gibrat(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gibrat; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gibrat', 2, data, lower, upper, guess, max_iter, tolerance)

    def gibrat_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gibrat to exact, left/right and interval-censored observations."""
        return self._evaluate('gibrat', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def wrapcauchy(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit wrapcauchy; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('wrapcauchy', 3, data, lower, upper, guess, max_iter, tolerance)

    def wrapcauchy_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit wrapcauchy to exact, left/right and interval-censored observations."""
        return self._evaluate('wrapcauchy', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genextreme(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genextreme; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genextreme', 3, data, lower, upper, guess, max_iter, tolerance)

    def genextreme_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genextreme to exact, left/right and interval-censored observations."""
        return self._evaluate('genextreme', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def kappa3(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit kappa3; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('kappa3', 3, data, lower, upper, guess, max_iter, tolerance)

    def kappa3_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit kappa3 to exact, left/right and interval-censored observations."""
        return self._evaluate('kappa3', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def kappa4(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit kappa4; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('kappa4', 4, data, lower, upper, guess, max_iter, tolerance)

    def kappa4_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit kappa4 to exact, left/right and interval-censored observations."""
        return self._evaluate('kappa4', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def truncweibull_min(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit truncweibull_min; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('truncweibull_min', 5, data, lower, upper, guess, max_iter, tolerance)

    def truncweibull_min_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit truncweibull_min to exact, left/right and interval-censored observations."""
        return self._evaluate('truncweibull_min', 5, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def gengamma(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gengamma; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gengamma', 4, data, lower, upper, guess, max_iter, tolerance)

    def gengamma_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gengamma to exact, left/right and interval-censored observations."""
        return self._evaluate('gengamma', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def halfgennorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit halfgennorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('halfgennorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def halfgennorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit halfgennorm to exact, left/right and interval-censored observations."""
        return self._evaluate('halfgennorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def argus(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit argus; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('argus', 3, data, lower, upper, guess, max_iter, tolerance)

    def argus_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit argus to exact, left/right and interval-censored observations."""
        return self._evaluate('argus', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def erlang(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit erlang; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('erlang', 3, data, lower, upper, guess, max_iter, tolerance)

    def erlang_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit erlang to exact, left/right and interval-censored observations."""
        return self._evaluate('erlang', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def crystalball(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit crystalball; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('crystalball', 4, data, lower, upper, guess, max_iter, tolerance)

    def crystalball_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit crystalball to exact, left/right and interval-censored observations."""
        return self._evaluate('crystalball', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def jf_skew_t(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit jf_skew_t; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('jf_skew_t', 4, data, lower, upper, guess, max_iter, tolerance)

    def jf_skew_t_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit jf_skew_t to exact, left/right and interval-censored observations."""
        return self._evaluate('jf_skew_t', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def pearson3(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit pearson3; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('pearson3', 3, data, lower, upper, guess, max_iter, tolerance)

    def pearson3_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit pearson3 to exact, left/right and interval-censored observations."""
        return self._evaluate('pearson3', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def rel_breitwigner(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit rel_breitwigner; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('rel_breitwigner', 3, data, lower, upper, guess, max_iter, tolerance)

    def rel_breitwigner_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit rel_breitwigner to exact, left/right and interval-censored observations."""
        return self._evaluate('rel_breitwigner', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genexpon(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genexpon; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genexpon', 5, data, lower, upper, guess, max_iter, tolerance)

    def genexpon_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genexpon to exact, left/right and interval-censored observations."""
        return self._evaluate('genexpon', 5, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def skewnorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit skewnorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('skewnorm', 3, data, lower, upper, guess, max_iter, tolerance)

    def skewnorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit skewnorm to exact, left/right and interval-censored observations."""
        return self._evaluate('skewnorm', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def tukeylambda(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit tukeylambda; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('tukeylambda', 3, data, lower, upper, guess, max_iter, tolerance)

    def tukeylambda_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit tukeylambda to exact, left/right and interval-censored observations."""
        return self._evaluate('tukeylambda', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def rice(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit rice; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('rice', 3, data, lower, upper, guess, max_iter, tolerance)

    def rice_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit rice to exact, left/right and interval-censored observations."""
        return self._evaluate('rice', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def dpareto_lognorm(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit dpareto_lognorm; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('dpareto_lognorm', 6, data, lower, upper, guess, max_iter, tolerance)

    def dpareto_lognorm_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit dpareto_lognorm to exact, left/right and interval-censored observations."""
        return self._evaluate('dpareto_lognorm', 6, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def vonmises(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit vonmises; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('vonmises', 3, data, lower, upper, guess, max_iter, tolerance)

    def vonmises_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit vonmises to exact, left/right and interval-censored observations."""
        return self._evaluate('vonmises', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def vonmises_line(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit vonmises_line; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('vonmises_line', 3, data, lower, upper, guess, max_iter, tolerance)

    def vonmises_line_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit vonmises_line to exact, left/right and interval-censored observations."""
        return self._evaluate('vonmises_line', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def kstwobign(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit kstwobign; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('kstwobign', 2, data, lower, upper, guess, max_iter, tolerance)

    def kstwobign_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit kstwobign to exact, left/right and interval-censored observations."""
        return self._evaluate('kstwobign', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def irwinhall(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit irwinhall; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('irwinhall', 3, data, lower, upper, guess, max_iter, tolerance)

    def irwinhall_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit irwinhall to exact, left/right and interval-censored observations."""
        return self._evaluate('irwinhall', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def ksone(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit ksone; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('ksone', 3, data, lower, upper, guess, max_iter, tolerance)

    def ksone_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit ksone to exact, left/right and interval-censored observations."""
        return self._evaluate('ksone', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def kstwo(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit kstwo; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('kstwo', 3, data, lower, upper, guess, max_iter, tolerance)

    def kstwo_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit kstwo to exact, left/right and interval-censored observations."""
        return self._evaluate('kstwo', 3, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def levy_stable(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit levy_stable; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('levy_stable', 4, data, lower, upper, guess, max_iter, tolerance)

    def levy_stable_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit levy_stable to exact, left/right and interval-censored observations."""
        return self._evaluate('levy_stable', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def studentized_range(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit studentized_range; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('studentized_range', 4, data, lower, upper, guess, max_iter, tolerance)

    def studentized_range_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit studentized_range to exact, left/right and interval-censored observations."""
        return self._evaluate('studentized_range', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def ncx2(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit ncx2; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('ncx2', 4, data, lower, upper, guess, max_iter, tolerance)

    def ncx2_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit ncx2 to exact, left/right and interval-censored observations."""
        return self._evaluate('ncx2', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def ncf(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit ncf; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('ncf', 5, data, lower, upper, guess, max_iter, tolerance)

    def ncf_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit ncf to exact, left/right and interval-censored observations."""
        return self._evaluate('ncf', 5, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def geninvgauss(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit geninvgauss; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('geninvgauss', 4, data, lower, upper, guess, max_iter, tolerance)

    def geninvgauss_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit geninvgauss to exact, left/right and interval-censored observations."""
        return self._evaluate('geninvgauss', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def norminvgauss(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit norminvgauss; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('norminvgauss', 4, data, lower, upper, guess, max_iter, tolerance)

    def norminvgauss_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit norminvgauss to exact, left/right and interval-censored observations."""
        return self._evaluate('norminvgauss', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def genhyperbolic(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit genhyperbolic; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('genhyperbolic', 5, data, lower, upper, guess, max_iter, tolerance)

    def genhyperbolic_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit genhyperbolic to exact, left/right and interval-censored observations."""
        return self._evaluate('genhyperbolic', 5, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def nct(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit nct; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('nct', 4, data, lower, upper, guess, max_iter, tolerance)

    def nct_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit nct to exact, left/right and interval-censored observations."""
        return self._evaluate('nct', 4, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def gausshyper(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit gausshyper; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('gausshyper', 6, data, lower, upper, guess, max_iter, tolerance)

    def gausshyper_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit gausshyper to exact, left/right and interval-censored observations."""
        return self._evaluate('gausshyper', 6, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)


    def landau(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit landau; bounds and guesses follow the order in fit_shapes.md."""
        return self._evaluate('landau', 2, data, lower, upper, guess, max_iter, tolerance)

    def landau_censored(self, uncensored=None, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8, left=None, right=None, interval=None):
        """Fit landau to exact, left/right and interval-censored observations."""
        return self._evaluate('landau', 2, uncensored, lower, upper, guess, max_iter,
                              tolerance, censored=True, left=left, right=right, interval=interval)

    def _discrete(self, family, count, data, lower, upper, guess, max_iter, tolerance):
        if isinstance(data, (list, tuple)) and all(
                isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
                for v in data):
            # Mixed signed/large integers can otherwise become floats during dtype inference.
            limits = np.iinfo(np.intc)
            if any(int(v) < limits.min or int(v) > limits.max for v in data):
                raise ValueError('data is outside the supported C integer range')
            data = np.asarray(data, dtype=np.intc)
        integer_data = np.asarray(data).dtype.kind in 'iu'
        if count is None:
            count = self._vector(lower, 'lower').size
            if count < 1:
                raise ValueError('poisson_binom requires probability bounds followed by loc')
        return self._evaluate(family + ('_int' if integer_data else ''), count,
                              data, lower, upper, guess, max_iter, tolerance,
                              integer_data=integer_data)

    def bernoulli(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit bernoulli; parameter order: p, loc. See fit_shapes.md."""
        return self._discrete('bernoulli', 2, data, lower, upper, guess, max_iter, tolerance)

    def poisson(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit poisson; parameter order: mu, loc. See fit_shapes.md."""
        return self._discrete('poisson', 2, data, lower, upper, guess, max_iter, tolerance)

    def geometric(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit geometric; parameter order: p, loc. See fit_shapes.md."""
        return self._discrete('geometric', 2, data, lower, upper, guess, max_iter, tolerance)

    def binomial(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit binomial; parameter order: n, p, loc. See fit_shapes.md."""
        return self._discrete('binomial', 3, data, lower, upper, guess, max_iter, tolerance)

    def negative_binomial(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit negative_binomial; parameter order: n, p, loc. See fit_shapes.md."""
        return self._discrete('negative_binomial', 3, data, lower, upper, guess, max_iter, tolerance)

    def randint(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit randint; parameter order: low, high, loc. See fit_shapes.md."""
        return self._discrete('randint', 3, data, lower, upper, guess, max_iter, tolerance)

    def planck(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit planck; parameter order: lambda, loc. See fit_shapes.md."""
        return self._discrete('planck', 2, data, lower, upper, guess, max_iter, tolerance)

    def dlaplace(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit dlaplace; parameter order: a, loc. See fit_shapes.md."""
        return self._discrete('dlaplace', 2, data, lower, upper, guess, max_iter, tolerance)

    def logser(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit logser; parameter order: p, loc. See fit_shapes.md."""
        return self._discrete('logser', 2, data, lower, upper, guess, max_iter, tolerance)

    def betabinom(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit betabinom; parameter order: n, a, b, loc. See fit_shapes.md."""
        return self._discrete('betabinom', 4, data, lower, upper, guess, max_iter, tolerance)

    def hypergeom(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit hypergeom; parameter order: M, n, N, loc. See fit_shapes.md."""
        return self._discrete('hypergeom', 4, data, lower, upper, guess, max_iter, tolerance)

    def nhypergeom(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit nhypergeom; parameter order: M, n, r, loc. See fit_shapes.md."""
        return self._discrete('nhypergeom', 4, data, lower, upper, guess, max_iter, tolerance)

    def boltzmann(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit boltzmann; parameter order: lambda, N, loc. See fit_shapes.md."""
        return self._discrete('boltzmann', 3, data, lower, upper, guess, max_iter, tolerance)

    def betanbinom(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit betanbinom; parameter order: n, a, b, loc. See fit_shapes.md."""
        return self._discrete('betanbinom', 4, data, lower, upper, guess, max_iter, tolerance)

    def yulesimon(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit yulesimon; parameter order: alpha, loc. See fit_shapes.md."""
        return self._discrete('yulesimon', 2, data, lower, upper, guess, max_iter, tolerance)

    def zipf(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit zipf; parameter order: a, loc. See fit_shapes.md."""
        return self._discrete('zipf', 2, data, lower, upper, guess, max_iter, tolerance)

    def zipfian(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit zipfian; parameter order: a, n, loc. See fit_shapes.md."""
        return self._discrete('zipfian', 3, data, lower, upper, guess, max_iter, tolerance)

    def skellam(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit skellam; parameter order: mu1, mu2, loc. See fit_shapes.md."""
        return self._discrete('skellam', 3, data, lower, upper, guess, max_iter, tolerance)

    def nchypergeom_fisher(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit nchypergeom_fisher; parameter order: M, n, N, odds, loc. See fit_shapes.md."""
        return self._discrete('nchypergeom_fisher', 5, data, lower, upper, guess, max_iter, tolerance)

    def nchypergeom_wallenius(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit nchypergeom_wallenius; parameter order: M, n, N, odds, loc. See fit_shapes.md."""
        return self._discrete('nchypergeom_wallenius', 5, data, lower, upper, guess, max_iter, tolerance)

    def poisson_binom(self, data, *, lower, upper, guess=None, max_iter=1000,
            tolerance=1.4901161193847656e-8):
        """Fit poisson_binom; parameter order: p(:), loc. See fit_shapes.md."""
        return self._discrete('poisson_binom', None, data, lower, upper, guess, max_iter, tolerance)
