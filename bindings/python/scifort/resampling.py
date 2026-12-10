# SPDX-License-Identifier: MIT
"""Built-in and custom callbacks for native explicit-state resampling."""
import math
import operator

import numpy as np

from ._runtime import StateBuffer
from .resampling_simulation import SimulationMethods
from .descriptive import _scalar
from .hypothesis_edf import (_choice, _family, _pack, _publish, _real,
                             _result_buffers, _target)


def _integer(value, name, minimum=1):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f'{name} must be an integer')
    value = operator.index(value)
    if not minimum <= value <= np.iinfo(np.intc).max//2:
        raise ValueError(f'{name} must be in {minimum} through INT_MAX/2')
    return value


def _parameters(args):
    if not isinstance(args, (tuple, list)) or len(args) > 2:
        raise ValueError('generator args must contain at most loc and scale')
    loc = _scalar(args[0], 'loc') if args else 0.
    scale = _scalar(args[1], 'scale') if len(args) > 1 else 1.
    if not math.isfinite(loc) or not math.isfinite(scale) or scale <= 0:
        raise ValueError('generator loc must be finite and scale finite and positive')
    return loc, scale


def _alternative(value):
    return _choice(value, {'two-sided': 0, 'less': 1, 'greater': 2}, 'alternative')


class Resampling(SimulationMethods):
    """Bootstrap, permutation/Monte Carlo tests and simulated t-test power.

    Statistics are mean, median, sample standard deviation (std) and sample
    variance (var). Two-sample statistics subtract the second from the first.
    Generators are norm, expon and uniform with explicit library-bound state.
    Bootstrap/permutation methods also accept scalar Python statistics through generated callbacks.
    Monte Carlo and power methods also accept explicit-state Python generators
    and scalar statistics/tests; built-in and custom callbacks may be mixed.
    """
    def __init__(self, slices, callbacks=None, simulation=None, helpers=None):
        self._slices = slices
        self._callbacks = callbacks
        self._simulation = simulation
        self._helpers = helpers

    def _state(self, state):
        if not isinstance(state, StateBuffer) or state._library is not self._slices._library:
            raise TypeError('state must be bound to this library')

    def bootstrap(self, data, statistic='mean', *, state, n_resamples=9999,
                  confidence_level=.95, alternative='two-sided', method='BCa',
                  paired=False, allow_singleton=False, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Bootstrap one or two samples supplied as a tuple; CI endpoints may be infinite/NaN."""
        if not isinstance(data, (tuple, list)) or len(data) not in (1, 2):
            raise ValueError('data must contain one or two sample arrays')
        if not isinstance(allow_singleton, (bool, np.bool_)):
            raise TypeError('allow_singleton must be boolean')
        if allow_singleton and (len(data) != 1 or not callable(statistic)):
            raise ValueError('allow_singleton requires a one-sample custom statistic')
        if not isinstance(paired, (bool, np.bool_)):
            raise TypeError('paired must be boolean')
        level = _scalar(confidence_level, 'confidence_level')
        if not math.isfinite(level) or not 0 < level < 1:
            raise ValueError('confidence_level must be strictly between zero and one')
        if not isinstance(method, str):
            raise TypeError('method must be a bootstrap method name')
        kwargs = dict(confidence_level=level,
                      method_code=_choice(method.lower(), {'bca': 0, 'percentile': 1, 'basic': 2}, 'method'))
        if len(data) == 2:
            kwargs['paired'] = int(paired)
        elif callable(statistic):
            kwargs['allow_singleton'] = int(allow_singleton)
        return self._samples('bootstrap_two' if len(data) == 2 else 'bootstrap_one', data,
                             statistic, state, n_resamples, alternative, axis, nan_policy,
                             keepdims, out, joint=paired,
                             _extra_inputs=(np.asarray(confidence_level),), **kwargs)

    def bootstrap_percentile(self, x, statistic, *, state, n_resamples=9999,
                             confidence_level=.95, axis=0, nan_policy='propagate',
                             keepdims=False, out=None):
        """Native percentile compatibility method, permitting singleton samples.

        Singleton support is a SciFort extension. statistic must be callable.
        """
        if not callable(statistic):
            raise TypeError('statistic must be callable')
        level = _scalar(confidence_level, 'confidence_level')
        if not math.isfinite(level) or not 0 < level < 1:
            raise ValueError('confidence_level must be strictly between zero and one')
        return self._samples('bootstrap_percentile', (x,), statistic, state, n_resamples,
                             'two-sided', axis, nan_policy, keepdims, out, joint=False,
                             confidence_level=level, _extra_inputs=(np.asarray(confidence_level),))

    def permutation_test(self, data, statistic='mean', *, state, n_resamples=9999,
                         alternative='two-sided', permutation_type='independent', axis=0,
                         nan_policy='propagate', keepdims=False, out=None):
        """Two-sample permutation test; actual count/exact flag describe native enumeration."""
        if not isinstance(data, (tuple, list)) or len(data) != 2:
            raise ValueError('data must contain two sample arrays')
        code = _choice(permutation_type, {'independent': 0, 'samples': 1, 'pairings': 2}, 'permutation_type')
        return self._samples('permutation_test', data, statistic, state, n_resamples,
                             alternative, axis, nan_policy, keepdims, out,
                             joint=code != 0, permutation_code=code)

    def monte_carlo_test(self, data, rvs='norm', statistic='mean', *, state, args=(),
                         n_resamples=9999, alternative='two-sided', axis=0,
                         nan_policy='propagate', keepdims=False, out=None):
        """Simulate null samples with built-in families or explicit-state callables.

        A callable rvs(state, size, *args) returns one vector of the requested size.
        For two samples, data/rvs/args each contain two entries. Named generators
        interpret args as loc/scale; custom generators receive args unchanged.
        statistic may be a built-in name or a scalar callable on one/two samples.
        """
        if (callable(statistic) or callable(rvs)
                or (isinstance(rvs, (tuple, list)) and any(map(callable,rvs)))):
            return self._monte_carlo_custom(data, rvs, statistic, state=state, args=args,
                n_resamples=n_resamples, alternative=alternative, axis=axis,
                nan_policy=nan_policy, keepdims=keepdims, out=out)
        two = isinstance(rvs, (tuple, list))
        if two:
            if len(rvs) != 2 or not isinstance(data, (tuple, list)) or len(data) != 2:
                raise ValueError('two generators require two sample arrays')
            if args == ():
                args = ((), ())
            if not isinstance(args, (tuple, list)) or len(args) != 2:
                raise ValueError('two generators require two parameter tuples')
            loc, scale = _parameters(args[0]); loc_y, scale_y = _parameters(args[1])
            kwargs = dict(generator_code=_family(rvs[0]), loc=loc, scale=scale,
                          generator_y_code=_family(rvs[1]), loc_y=loc_y, scale_y=scale_y)
            samples = data
        else:
            loc, scale = _parameters(args)
            kwargs = dict(generator_code=_family(rvs), loc=loc, scale=scale)
            samples = (data,)
        return self._samples('monte_carlo_two' if two else 'monte_carlo_one', samples,
                             statistic, state, n_resamples, alternative, axis, nan_policy,
                             keepdims, out, joint=False,
                             _extra_inputs=tuple(np.asarray(a) for values in
                                 (args if two else (args,)) for a in values), **kwargs)

    def _samples(self, operation, samples, statistic, state, n_resamples, alternative,
                 axis, nan_policy, keepdims, out, *, joint, **options):
        self._state(state)
        bootstrap = operation.startswith('bootstrap')
        draws = _integer(n_resamples, 'n_resamples', 2 if bootstrap else 1)
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples, axis)
        if joint and len(rows) == 2 and rows[0] != rows[1]:
            raise ValueError('paired samples require equal reduced lengths')
        if draws*columns > np.iinfo(np.intc).max:
            raise ValueError('replicate result element count must fit a C int')
        fields = dict(statistic=np.float64)
        if bootstrap:
            fields.update(standard_error=np.float64, confidence_low=np.float64, confidence_high=np.float64)
        else:
            fields['pvalue'] = np.float64
        fields.update(count=np.intc, native_status=np.intc)
        if operation == 'permutation_test':
            fields['exact'] = np.intc
        distribution = 'bootstrap_distribution' if bootstrap else 'null_distribution'
        fields[distribution] = np.float64
        widths = {distribution: draws}
        target = _target(shape, axes, rank, keepdims)
        extra_inputs = options.pop('_extra_inputs', ())
        buffers = _result_buffers(out, target, fields, widths, (*originals, *extra_inputs, state._state))
        if len(packed) == 2:
            options['y'] = packed[1]
        keywords = dict(x=packed[0], state=state, n_resamples=draws,
                        nan_policy=_choice(nan_policy, {'propagate': 0, 'omit': 1, 'raise': 2}, 'nan_policy'),
                        **options)
        if operation != 'bootstrap_percentile':
            keywords['alternative_code'] = _alternative(alternative)
        if callable(statistic):
            if operation not in ('bootstrap_one', 'bootstrap_two', 'bootstrap_percentile', 'permutation_test'):
                raise ValueError('custom statistics are currently supported by bootstrap and permutation tests')
            if self._callbacks is None:
                raise RuntimeError('custom resampling group is not configured')
            keywords['stat_func'] = statistic
            result = getattr(self._callbacks, operation)(**keywords)
        else:
            keywords['statistic_code'] = _choice(statistic, {'mean': 0, 'median': 1, 'std': 2, 'var': 3}, 'statistic')
            result = getattr(self._slices, operation)(**keywords)
        result.outputs[distribution] = result.outputs.pop('distribution')
        return _publish(result, shape, target, widths, buffers)

    def power(self, rvs='norm', *, n_observations, state, loc=0., scale=1., loc_y=0.,
              scale_y=1., test=None, popmean=0., significance=.01, n_resamples=10000,
              alternative='two-sided', out=None):
        """Simulated rejection probabilities on broadcast parameter/sample-size grids.

        A single family uses ttest_1samp. Two families use pooled ttest_ind,
        Welch ttest_ind (test='welch'), or paired ttest_rel. Parameters are
        broadcast; each coordinate consumes its own experiments in Fortran order.
        Custom rvs(state, size) returns base variates transformed by loc/scale.
        Custom test(sample[, sample_y]) returns one p-value; it owns its tail/null
        conventions. It may use singleton samples. Named tests require at least
        two observations. Exceptions preserve the whole grid's state and outputs.
        """
        two = isinstance(rvs, (tuple, list))
        counts = n_observations if two and isinstance(n_observations, (tuple, list)) else (n_observations,)
        if (callable(test) or callable(rvs) or (two and any(map(callable,rvs)))
                or any(np.ndim(n) for n in counts)):
            return self._power_custom(rvs, n_observations=n_observations, state=state,
                loc=loc, scale=scale, loc_y=loc_y, scale_y=scale_y, test=test, popmean=popmean,
                significance=significance, n_resamples=n_resamples, alternative=alternative, out=out)
        self._state(state)
        scalar_inputs = (np.asarray(popmean), np.asarray(significance))
        two = isinstance(rvs, (tuple, list))
        draws = _integer(n_resamples, 'n_resamples')
        alpha = _scalar(significance, 'significance')
        if not math.isfinite(alpha) or not 0 <= alpha <= 1:
            raise ValueError('significance must be in [0,1]')
        kwargs = dict(n_resamples=draws, alternative_code=_alternative(alternative), significance=alpha)
        if two:
            if len(rvs) != 2 or not isinstance(n_observations, (tuple, list)) or len(n_observations) != 2:
                raise ValueError('two families require two observation counts')
            kwargs.update(generator_code=_family(rvs[0]), generator_y_code=_family(rvs[1]),
                          n_observations=_integer(n_observations[0], 'n_observations', 2),
                          n_observations_y=_integer(n_observations[1], 'n_observations_y', 2),
                          test_code=_choice('ttest_ind' if test is None else test,
                              {'ttest_ind': 0, 'welch': 1, 'ttest_rel': 2}, 'test'))
            if kwargs['test_code'] == 2 and kwargs['n_observations'] != kwargs['n_observations_y']:
                raise ValueError('paired t tests require equal observation counts')
            if kwargs['n_observations']+kwargs['n_observations_y'] > np.iinfo(np.intc).max//2:
                raise ValueError('combined generated sample count exceeds the native index limit')
        else:
            if test is not None and test != 'ttest_1samp':
                raise ValueError('one generator supports only ttest_1samp')
            popmean = _scalar(popmean, 'popmean')
            if not math.isfinite(popmean):
                raise ValueError('popmean must be finite')
            kwargs.update(generator_code=_family(rvs), popmean=popmean,
                          n_observations=_integer(n_observations, 'n_observations', 2))
        names = ('loc', 'scale', 'loc_y', 'scale_y') if two else ('loc', 'scale')
        originals = [_real(a) for a in ((loc, scale, loc_y, scale_y) if two else (loc, scale))]
        arrays = np.broadcast_arrays(*originals)
        shape = arrays[0].shape
        if len(shape) > 15 or draws*math.prod(shape) > np.iinfo(np.intc).max:
            raise ValueError('parameter grid rank/replicate capacity exceeds native limits')
        for name, array in zip(names, arrays):
            if not np.all(np.isfinite(array)) or (name.startswith('scale') and np.any(array <= 0)):
                raise ValueError('generator locations must be finite and scales finite and positive')
            kwargs[name] = np.array(array.ravel(order='F'), dtype=np.float64, order='F')
        fields = dict(power=np.float64, count=np.intc, native_status=np.intc, pvalues=np.float64)
        widths = dict(pvalues=draws)
        buffers = _result_buffers(out, shape, fields, widths, (*originals, *scalar_inputs, state._state))
        result = getattr(self._slices, 'power_two' if two else 'power_one')(state=state, **kwargs)
        result.outputs['pvalues'] = result.outputs.pop('distribution')
        return _publish(result, shape, shape, widths, buffers)
