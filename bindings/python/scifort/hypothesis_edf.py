# SPDX-License-Identifier: MIT
"""SciFort integration policies for EDF, OBrien and Monte Carlo hypothesis tests."""
from collections.abc import Mapping
import math
import operator

import numpy as np

from ._runtime import ArrayResult, StateBuffer
from .descriptive import _scalar
from .reductions import _axes, _buffers


def _real(value):
    array = np.asarray(value)
    if array.dtype.kind not in 'buif':
        raise TypeError('sample observations must be real numeric arrays')
    return array


def _choice(value, choices, name):
    if not isinstance(value, str) or value not in choices:
        raise ValueError(f'unsupported {name}; choose from {tuple(choices)}')
    return choices[value]


def _family(value):
    if not isinstance(value, str):
        raise TypeError('reference family must be a distribution name')
    return _choice(value.strip().lower(), {'norm': 0, 'normal': 0, 'expon': 1,
                                          'exponential': 1, 'uniform': 2}, 'reference family')


def _pack(samples, axis):
    originals = [_real(a) for a in samples]
    if not originals or any(not 1 <= a.ndim <= 15 for a in originals):
        raise ValueError('at least one sample of rank one through fifteen required')
    rank = max(a.ndim for a in originals)
    arrays = [a.reshape((1,)*(rank-a.ndim)+a.shape) for a in originals]
    axes = tuple(sorted(_axes(axis, rank)))
    retained = tuple(i for i in range(rank) if i not in axes)
    shape = np.broadcast_shapes(*(tuple(a.shape[i] for i in retained) for a in arrays))
    rows = [math.prod(a.shape[i] for i in axes) for a in arrays]
    columns = math.prod(shape)
    maximum = np.iinfo(np.intc).max
    if max(columns, *rows, *(columns*n for n in rows)) > maximum:
        raise ValueError('packed dimensions and element counts must fit a C int')
    if sum(rows) > maximum//2:
        raise ValueError('combined observation count exceeds the native index limit')
    packed, expanded_shapes = [], []
    for a, n in zip(arrays, rows):
        expanded = list(a.shape)
        for i, extent in zip(retained, shape): expanded[i] = extent
        expanded_shapes.append(tuple(expanded))
        packed.append(np.array(np.transpose(np.broadcast_to(a, expanded), axes+retained).reshape(
            (n, columns), order='F'), dtype=np.float64, order='F', copy=True))
    return originals, packed, rows, columns, shape, axes, retained, rank, expanded_shapes


def _target(shape, axes, rank, keepdims):
    if not isinstance(keepdims, (bool, np.bool_)):
        raise TypeError('keepdims must be boolean')
    if not keepdims: return shape
    sizes = iter(shape)
    return tuple(1 if i in axes else next(sizes) for i in range(rank))


def _result_buffers(out, target, fields, widths, inputs):
    if out is None: return {}
    if not isinstance(out, dict) or set(out) != set(fields):
        raise ValueError('out must contain exactly the requested result fields')
    buffers = {}
    for key, dtype in fields.items():
        field_shape = target+((widths[key],) if key in widths else ())
        buffers.update(_buffers({key: out[key]}, field_shape, {key: dtype},
                                 (*inputs, *buffers.values())))
    return buffers


def _publish(result, shape, target, widths, buffers):
    if result.status == 2: raise ValueError('observations contain NaN')
    if result.status == 4: raise ValueError('invalid serialized RNG state')
    values = {}
    for key, value in result.outputs.items():
        if key in widths:
            value = np.moveaxis(value.reshape((widths[key],)+shape, order='F'), 0, -1)
            value = value.reshape(target+(widths[key],), order='F')
        else: value = value.reshape(target, order='F')
        values[key] = value
    if buffers:
        if result.status == 0:
            for key in buffers: buffers[key][...] = values[key]
        values = buffers
    return ArrayResult(result.status, values)


class HypothesisEDF:
    """Project-owned extension of the hypothesis facade; transport stays generated."""
    def ks_1samp(self, x, cdf='norm', args=(), alternative='two-sided', method='auto',
                 axis=0, nan_policy='propagate', keepdims=False, out=None):
        """One-sample KS against a named family or scalar cdf(x, *args) callable."""
        return self._edf('ks_1samp', (x,), axis, nan_policy, keepdims, out,
                         cdf=cdf, args=args, alternative=alternative, method=method)

    def ks_2samp(self, data1, data2, alternative='two-sided', method='auto', axis=0,
                 nan_policy='propagate', keepdims=False, out=None):
        """Independent KS tests with statistic location/sign and native method limits."""
        return self._edf('ks_2samp', (data1, data2), axis, nan_policy, keepdims, out,
                             alternative=alternative, method=method)

    def kstest(self, rvs, cdf='norm', args=(), alternative='two-sided', method='auto',
               axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Native KS generic: one sample against a CDF, or two observed samples.

        rvs must contain observations; this method does not generate random data.
        A callable CDF receives one float at a time, followed by args.
        """
        if callable(cdf):
            return self._edf('kstest',(rvs,),axis,nan_policy,keepdims,out,
                             cdf=cdf,args=args,alternative=alternative,method=method)
        if isinstance(cdf,str):
            return self.ks_1samp(rvs,cdf,args,alternative,method,axis,nan_policy,keepdims,out)
        if not isinstance(args,(tuple,list)) or args:
            raise ValueError('two-sample KS does not accept CDF arguments')
        return self.ks_2samp(rvs,cdf,alternative,method,axis,nan_policy,keepdims,out)

    def cramervonmises(self, rvs, cdf='norm', args=(), axis=0, nan_policy='propagate',
                       keepdims=False, out=None):
        """One-sample squared-CDF deviations against a family or scalar CDF callable."""
        return self._edf('cramervonmises', (rvs,), axis, nan_policy, keepdims, out,
                         cdf=cdf, args=args)

    def cramervonmises_2samp(self, x, y, method='auto', axis=0, nan_policy='propagate',
                             keepdims=False, out=None):
        """Independent two-sample tests with native exact-enumeration limits."""
        return self._edf('cramervonmises_2samp', (x,y), axis, nan_policy, keepdims, out, method=method)

    def _edf(self, operation, samples, axis, nan_policy, keepdims, out, **options):
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples, axis)
        maximum = np.iinfo(np.intc).max
        if operation=='cramervonmises_2samp':
            nx, ny = rows; total = nx+ny; product = nx*ny
            if 4*product*total > maximum or 3*(nx*nx+ny*ny)+2*product > maximum:
                raise ValueError('native Cramer-von Mises integer products exceed the C-int range')
        kwargs = dict(nan_policy=_choice(nan_policy, {'propagate':0,'omit':1,'raise':2}, 'nan_policy'))
        custom_cdf = callable(options.get('cdf'))
        if 'cdf' in options:
            args = options['args']
            if custom_cdf:
                if not isinstance(args,(tuple,list)):
                    raise ValueError('custom CDF args must be a tuple or list')
                function = options['cdf']
                kwargs['cdf_func'] = lambda value: function(value,*args)
                originals.extend(a for a in args if isinstance(a,np.ndarray))
            else:
                kwargs['dist_code'] = _family(options['cdf'])
                if not isinstance(args, (tuple,list)) or len(args)>2:
                    raise ValueError('args must contain at most the reference loc and scale')
                kwargs['loc'] = _scalar(args[0], 'loc') if args else 0.
                kwargs['scale'] = _scalar(args[1], 'scale') if len(args)>1 else 1.
                if not math.isfinite(kwargs['loc']) or not math.isfinite(kwargs['scale']) or kwargs['scale']<=0:
                    raise ValueError('reference loc must be finite and scale finite and positive')
                originals.extend(np.asarray(a) for a in args)
        ks = operation.startswith('ks_') or operation=='kstest'
        if ks:
            kwargs['alternative_code'] = _choice(options['alternative'],
                {'two-sided':0,'less':1,'greater':2}, 'alternative')
        if 'method' in options:
            choices = {'auto':0,'exact':1,'asymp':3,'asymptotic':3}
            if operation in ('ks_1samp','kstest'): choices['approx'] = 2
            kwargs['method_code'] = _choice(options['method'], choices, 'method')
        if len(samples)==2: kwargs['y'] = packed[1]
        fields = dict(statistic=np.float64,pvalue=np.float64)
        if ks: fields.update(statistic_location=np.float64,statistic_sign=np.intc)
        target = _target(shape,axes,rank,keepdims)
        buffers = _result_buffers(out,target,fields,{},originals)
        group = self._slices
        if custom_cdf:
            group = getattr(self,'_cdf_callbacks',None)
            if group is None:
                raise RuntimeError('scalar CDF callback group is not configured')
        result = getattr(group,operation)(packed[0],**kwargs)
        return _publish(result,shape,target,{},buffers)

    def obrientransform(self, *samples, axis=0, nan_policy='propagate', out=None):
        """Transform ragged independent groups; return a tuple under outputs['transformed'].

        Omission retains NaNs at their original coordinates. Output arrays have
        the corresponding sample shape with broadcast retained coordinates.
        """
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack(samples,axis)
        if max(rows)>46340 or sum(rows)*columns>np.iinfo(np.intc).max:
            raise ValueError('native OBrien count products or packed extents exceed the C-int range')
        buffers = []
        if out is not None:
            if not isinstance(out,(tuple,list)) or len(out)!=len(samples):
                raise ValueError('out must contain one array per sample')
            for value, size in zip(out,expanded):
                buffers.append(_buffers({'value':value},size,{'value':np.float64},
                                         (*originals,*buffers))['value'])
        policy = _choice(nan_policy,{'propagate':0,'omit':1,'raise':2},'nan_policy')
        result = self._slices.obrientransform(np.asfortranarray(np.concatenate(packed,axis=0)),
                                             np.asarray(rows,dtype=np.intc),policy)
        if result.status==2: raise ValueError('observations contain NaN')
        values = []
        offset = 0
        for original, n, size in zip(originals,rows,expanded):
            core = tuple(size[i] for i in axes)
            a = result.outputs['transformed'][offset:offset+n,:].reshape(core+shape,order='F')
            values.append(np.array(np.transpose(a,np.argsort(axes+retained)),order='F',copy=True))
            offset += n
        if buffers:
            if result.status==0:
                for buffer,value in zip(buffers,values):buffer[...] = value
            values = buffers
        return ArrayResult(result.status,{'transformed':tuple(values)})

    def goodness_of_fit(self, dist, data, *, state, known_params=None, fit_params=None,
                        guessed_params=None, statistic='ad', n_mc_samples=9999, axis=0,
                        nan_policy='propagate', keepdims=False, out=None):
        """Refit Monte Carlo null samples using the explicit library-bound RNG stream.

        Families: norm/expon/uniform. Parameter dictionaries accept loc/scale.
        Native statuses, fitted draw parameters and the null sample are returned.
        """
        if not isinstance(state,StateBuffer) or state._library is not self._slices._library:
            raise TypeError('state must be bound to this library')
        if isinstance(n_mc_samples,(bool,np.bool_)): raise TypeError('n_mc_samples must be an integer')
        n_mc_samples = operator.index(n_mc_samples)
        if not 1<=n_mc_samples<np.iinfo(np.intc).max:
            raise ValueError('n_mc_samples must be in 1 through INT_MAX-1')
        originals, packed, rows, columns, shape, axes, retained, rank, expanded = _pack((data,),axis)
        if n_mc_samples*columns>np.iinfo(np.intc).max:
            raise ValueError('null-distribution element count must fit a C int')
        flags = np.zeros(6,dtype=np.intc);parameters = np.zeros(6,dtype=float)
        for group, mapping in enumerate((known_params,fit_params,guessed_params)):
            if mapping is None: continue
            if not isinstance(mapping,Mapping) or set(mapping)-{'loc','scale'}:
                raise ValueError('parameter dictionaries may contain only loc and scale')
            for name,value in mapping.items():
                originals.append(np.asarray(value))
                value = _scalar(value,name)
                if not math.isfinite(value) or (name=='scale' and value<=0):
                    raise ValueError('parameter locations must be finite and scales finite and positive')
                pos = 2*group+(name=='scale');flags[pos] = 1;parameters[pos] = value
        target = _target(shape,axes,rank,keepdims)
        fields = dict(statistic=np.float64,pvalue=np.float64,native_status=np.intc,
                      fit_params=np.float64,null_distribution=np.float64)
        widths = dict(fit_params=2,null_distribution=n_mc_samples)
        buffers = _result_buffers(out,target,fields,widths,(*originals,state._state))
        result = self._slices.goodness_of_fit(x=packed[0],state=state,dist_code=_family(dist),
            statistic_code=_choice(statistic,{'ad':0,'ks':1,'cvm':2,'filliben':3},'statistic'),
            n_mc_samples=n_mc_samples,parameter_flags=flags,parameters=parameters,
            nan_policy=_choice(nan_policy,{'propagate':0,'omit':1,'raise':2},'nan_policy'))
        return _publish(result,shape,target,widths,buffers)
