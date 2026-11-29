# SPDX-License-Identifier: MIT
"""Bounded native fits with caller-owned results and explicit convergence status."""
from dataclasses import dataclass
import numpy as np
from ._runtime import Distribution


@dataclass(frozen=True)
class FitResult:
    """Native optimizer result; status 1/3/4 is returned without raising."""
    params: np.ndarray
    nllf: float
    iterations: int
    evaluations: int
    status: int
    success: bool


class BoundedFits:
    """Twenty native families, each with ordinary and censored bounded fitting."""
    def __init__(self, api):
        self._bridge = api.fit_bridge

    @staticmethod
    def _vector(values, name):
        result = Distribution._real_array(values, name)
        if result.ndim != 1:
            raise ValueError(f'{name} must be a vector')
        return result

    def _evaluate(self, family, count, data, lower, upper, guess, max_iter,
                  tolerance, *, censored=False, left=None, right=None, interval=None):
        lower = self._vector(lower, 'lower')
        upper = self._vector(upper, 'upper')
        start = np.zeros(count) if guess is None else self._vector(guess, 'guess')
        if any(a.size != count for a in (lower, upper, start)):
            raise ValueError(f'{family} requires {count} parameters in canonical order')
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
