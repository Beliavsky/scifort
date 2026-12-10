# SPDX-License-Identifier: MIT
"""SciFort simulation conventions above generated callbacks and native helpers."""
import math
from types import SimpleNamespace

import numpy as np

from ._runtime import ArrayResult, StateBuffer
from .descriptive import _scalar
from .hypothesis_edf import (_choice, _family, _pack, _publish, _real,
                             _result_buffers, _target)
from .random import RandomState


def _checked(result):
    if result.status == 4:
        raise ValueError('invalid serialized RNG state')
    if result.status == 2:
        raise ValueError('observations contain NaN')
    if result.status:
        raise RuntimeError(f'simulation adapter failed with status {result.status}')
    return result


def _counts(value, name, minimum):
    array = np.asarray(value)
    if array.dtype.kind not in 'iu':
        raise TypeError(f'{name} must contain integers')
    if np.any(array < minimum) or np.any(array > np.iinfo(np.intc).max//2):
        raise ValueError(f'{name} must be in {minimum} through INT_MAX/2')
    return array


class SimulationMethods:
    """Project-owned callable conventions; all foreign transport is generated."""

    def _simulation_group(self):
        if self._simulation is None:
            raise RuntimeError('simulation callback group is not configured')
        return self._simulation

    def _helper_group(self):
        if self._helpers is None:
            raise RuntimeError('native resampling helper group is not configured')
        return self._helpers

    def _statistic_function(self, statistic, two):
        if callable(statistic):
            return statistic
        code = _choice(statistic, {'mean': 0, 'median': 1, 'std': 2, 'var': 3}, 'statistic')
        helpers = self._helper_group()
        def one(x):
            return _checked(helpers.statistic(x, statistic_code=code)).outputs['value']
        return (lambda x,y: one(x)-one(y)) if two else one

    def _generator_function(self, generator, args):
        from .resampling import _parameters
        if not isinstance(args, (tuple, list)):
            raise ValueError('generator args must be a tuple or list')
        if callable(generator):
            return lambda stream,size: generator(stream,size,*args)
        code = _family(generator)
        loc, scale = _parameters(args)
        helpers = self._helper_group()
        def draw(stream, size):
            result = helpers.generate(stream, generator_code=code, loc=loc, scale=scale,
                                      n_samples=size)
            return _checked(result).outputs['samples']
        return draw

    def _generator_transport(self, function, loc=0., scale=1.):
        library = self._slices._library
        def fill(serialized, values):
            stream = RandomState(SimpleNamespace(_library=library))
            stream.set_state(serialized)
            generated = _real(function(stream, values.size))
            if generated.shape != values.shape:
                raise ValueError(f'generator must return shape {values.shape}')
            # Transform a custom generator's base variates in the consuming layer.
            values[:] = generated if loc == 0. and scale == 1. else loc+scale*generated
            serialized[:] = stream.state
        return fill

    def _monte_carlo_custom(self, data, rvs, statistic, *, state, args, n_resamples,
                            alternative, axis, nan_policy, keepdims, out):
        from .resampling import _integer, _alternative
        self._state(state)
        group = self._simulation_group()
        two = isinstance(rvs, (tuple, list))
        if two:
            if len(rvs) != 2 or not isinstance(data, (tuple, list)) or len(data) != 2:
                raise ValueError('two generators require two sample arrays')
            if isinstance(args, tuple) and not args:
                args = ((), ())
            if not isinstance(args, (tuple, list)) or len(args) != 2:
                raise ValueError('two generators require two parameter tuples')
            generators, samples, arguments = rvs, data, args
        else:
            generators, samples, arguments = (rvs,), (data,), (args,)
        functions = [self._generator_function(g,a) for g,a in zip(generators,arguments)]
        function = self._statistic_function(statistic, two)
        draws = _integer(n_resamples, 'n_resamples')
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples,axis)
        if draws*columns > np.iinfo(np.intc).max:
            raise ValueError('replicate result element count must fit a C int')
        fields = dict(statistic=np.float64, pvalue=np.float64, count=np.intc,
                      native_status=np.intc, null_distribution=np.float64)
        widths = dict(null_distribution=draws)
        target = _target(shape,axes,rank,keepdims)
        argument_arrays = [a for values in arguments for a in values if isinstance(a,np.ndarray)]
        buffers = _result_buffers(out,target,fields,widths,(*originals,*argument_arrays,state._state))
        kwargs = dict(x=packed[0], state=state, stat_func=function,
                      rvs=self._generator_transport(functions[0]), n_resamples=draws,
                      alternative_code=_alternative(alternative),
                      nan_policy=_choice(nan_policy,{'propagate':0,'omit':1,'raise':2},'nan_policy'))
        if two:
            kwargs.update(y=packed[1],rvs_y=self._generator_transport(functions[1]))
        result = _checked(getattr(group,'monte_carlo_two' if two else 'monte_carlo_one')(**kwargs))
        result.outputs['null_distribution'] = result.outputs.pop('distribution')
        return _publish(result,shape,target,widths,buffers)

    def _power_custom(self, rvs, *, n_observations, state, loc, scale, loc_y, scale_y,
                      test, popmean, significance, n_resamples, alternative, out):
        from .resampling import _integer, _alternative
        self._state(state)
        group = self._simulation_group()
        two = isinstance(rvs,(tuple,list))
        if two and (len(rvs) != 2 or not isinstance(n_observations,(tuple,list))
                    or len(n_observations) != 2):
            raise ValueError('two generators require two observation counts or grids')
        generators = rvs if two else (rvs,)
        for generator in generators:
            if not callable(generator):
                _family(generator)
        custom_test = callable(test)
        minimum = 1 if custom_test else 2
        counts = [_counts(n,'n_observations',minimum) for n in
                  (n_observations if two else (n_observations,))]
        parameters = [_real(a) for a in ((loc,scale,loc_y,scale_y) if two else (loc,scale))]
        arrays = np.broadcast_arrays(*counts,*parameters)
        shape = arrays[0].shape
        draws = _integer(n_resamples,'n_resamples')
        if len(shape) > 15 or draws*math.prod(shape) > np.iinfo(np.intc).max:
            raise ValueError('parameter grid rank/replicate capacity exceeds native limits')
        count_arrays = arrays[:len(counts)]
        parameter_arrays = arrays[len(counts):]
        for i,array in enumerate(parameter_arrays):
            if not np.all(np.isfinite(array)) or (i%2 and np.any(array <= 0)):
                raise ValueError('generator locations must be finite and scales finite and positive')
        if two and np.any(count_arrays[1] > np.iinfo(np.intc).max//2-count_arrays[0]):
            raise ValueError('combined generated sample count exceeds the native index limit')
        alpha = _scalar(significance,'significance')
        if not math.isfinite(alpha) or not 0 <= alpha <= 1:
            raise ValueError('significance must be in [0,1]')
        alternative_code = _alternative(alternative)
        if custom_test:
            function = test
        else:
            helpers = self._helper_group()
            if two:
                code = _choice('ttest_ind' if test is None else test,
                               {'ttest_ind':0,'welch':1,'ttest_rel':2},'test')
                if code == 2 and np.any(count_arrays[0] != count_arrays[1]):
                    raise ValueError('paired t tests require equal observation counts')
                def function(x,y):
                    return _checked(helpers.pvalue_two(x,y,test_code=code,
                        alternative_code=alternative_code)).outputs['value']
            else:
                if test is not None and test != 'ttest_1samp':
                    raise ValueError('one generator supports only ttest_1samp')
                mean = _scalar(popmean,'popmean')
                if not math.isfinite(mean):
                    raise ValueError('popmean must be finite')
                def function(x):
                    return _checked(helpers.pvalue_one(x,popmean=mean,
                        alternative_code=alternative_code)).outputs['value']
        fields = dict(power=np.float64,count=np.intc,native_status=np.intc,pvalues=np.float64)
        widths = dict(pvalues=draws)
        buffers = _result_buffers(out,shape,fields,widths,
                                  (*counts,*parameters,np.asarray(popmean),np.asarray(significance),state._state))
        columns = math.prod(shape)
        values = {key:np.empty((draws,columns) if key=='pvalues' else (columns,),dtype=dtype,order='F')
                  for key,dtype in fields.items()}
        flat_counts = [np.array(a.ravel(order='F'),dtype=np.intc) for a in count_arrays]
        flat_parameters = [a.ravel(order='F') for a in parameter_arrays]
        operation = getattr(group,'power_two' if two else 'power_one')
        with state._using():
            staged = StateBuffer(state._library,state._state)
            # An empty call still validates the serialized native state.
            for column in range(max(1,columns)):
                kwargs = dict(state=staged,n_resamples=draws,significance=alpha,test_func=function)
                for i,generator in enumerate(generators):
                    location = float(flat_parameters[2*i][column]) if columns else 0.
                    scaling = float(flat_parameters[2*i+1][column]) if columns else 1.
                    draw = self._generator_function(generator,() if callable(generator) else (location,scaling))
                    kwargs['rvs_y' if i else 'rvs'] = self._generator_transport(
                        draw, location if callable(generator) else 0., scaling if callable(generator) else 1.)
                    kwargs['n_observations_y' if i else 'n_observations'] = flat_counts[i][column:column+1]
                result = _checked(operation(**kwargs))
                if columns:
                    for key in fields:
                        value = result.outputs['distribution' if key=='pvalues' else key]
                        values[key][...,column] = value[...,0]
            state._state[:] = staged.state
        return _publish(ArrayResult(0,values),shape,shape,widths,buffers)
