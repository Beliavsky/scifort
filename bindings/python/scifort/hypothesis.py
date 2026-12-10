# SPDX-License-Identifier: MIT
"""Batch native hypothesis tests using explicit column-slice C interfaces."""
import math
import operator

import numpy as np

from ._runtime import ArrayResult
from .descriptive import _flag, _scalar
from .reductions import _axes, _buffers
from .hypothesis_edf import HypothesisEDF


def _real(value):
    array = np.asarray(value)
    if array.dtype.kind not in 'buif':
        raise TypeError('observations and real parameters must be real numeric arrays')
    return array


def _alternative(value):
    names = {'two-sided': 0, 'less': 1, 'greater': 2}
    if not isinstance(value, str) or value not in names:
        raise ValueError('alternative must be two-sided, less or greater')
    return names[value]


def _signed_int(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f'{name} must be an integer')
    value = operator.index(value)
    limits = np.iinfo(np.intc)
    if not limits.min <= value <= limits.max:
        raise ValueError(f'{name} must fit a C int')
    return value


def _lambda(value):
    names = {'pearson': 1., 'log-likelihood': 0., 'freeman-tukey': -.5,
             'mod-log-likelihood': -1., 'neyman': -2., 'cressie-read': 2./3.}
    if value is None: return 1.
    if isinstance(value, str):
        if value not in names: raise ValueError('unknown power-divergence lambda alias')
        return names[value]
    value = _scalar(value, 'lambda_')
    if not math.isfinite(value): raise ValueError('lambda_ must be finite')
    return value


class Hypothesis(HypothesisEDF):
    """Native hypothesis tests with batched outputs and NumPy-style axes.

    Results carry status and named statistic/pvalue arrays, plus df for t-tests.
    See docs/hypothesis_c_api.md for native numerical compatibility limits.
    """
    def __init__(self, slices, cdf_callbacks=None):
        self._slices = slices
        self._cdf_callbacks = cdf_callbacks

    def skewtest(self, a, axis=0, nan_policy='propagate', alternative='two-sided',
                  keepdims=False, out=None):
        """Normal-population skewness tests; at least eight observations."""
        return self._normality('skewtest', a, axis, nan_policy, keepdims, out,
                               alternative_code=_alternative(alternative))

    def kurtosistest(self, a, axis=0, nan_policy='propagate', alternative='two-sided',
                      keepdims=False, out=None):
        """Normal-population kurtosis tests; at least five observations."""
        return self._normality('kurtosistest', a, axis, nan_policy, keepdims, out,
                               alternative_code=_alternative(alternative))

    def normaltest(self, a, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Omnibus skewness/kurtosis normality tests."""
        return self._normality('normaltest', a, axis, nan_policy, keepdims, out)

    def jarque_bera(self, x, axis=None, nan_policy='propagate', keepdims=False, out=None):
        """Jarque-Bera tests with native finite-sample behavior."""
        return self._normality('jarque_bera', x, axis, nan_policy, keepdims, out)

    def shapiro(self, x, axis=None, nan_policy='propagate', keepdims=False, out=None):
        """Shapiro-Wilk tests; native_status retains invalid/range/warning codes."""
        return self._normality('shapiro', x, axis, nan_policy, keepdims, out)

    def anderson(self, x, dist='norm', *, interpolate_pvalue=False, axis=0,
                  nan_policy='propagate', keepdims=False, out=None):
        """Anderson-Darling tests with fitted parameters and critical-value tables.

        Native table interpolation is a SciFort extension; it clamps at the
        tabulated endpoints. Extra table/parameter axes trail the result shape.
        """
        families = {'norm': 0, 'expon': 1, 'logistic': 2, 'gumbel_l': 3, 'gumbel_r': 4,
                    'gumbel': 3, 'extreme1': 3}
        if not isinstance(dist, str) or dist.strip().lower() not in families:
            raise ValueError('dist must be norm, expon, logistic, gumbel_l or gumbel_r')
        return self._normality('anderson', x, axis, nan_policy, keepdims, out,
                               dist_code=families[dist.strip().lower()],
                               interpolate_pvalue=_flag(interpolate_pvalue, 'interpolate_pvalue'))

    def _normality(self, method, x, axis, nan_policy, keepdims, out, **options):
        original = _real(x)
        if not 1 <= original.ndim <= 15:
            raise ValueError('samples must have rank one through fifteen')
        rank = original.ndim
        axes = tuple(sorted(_axes(axis, rank)))
        retained = tuple(i for i in range(rank) if i not in axes)
        shape = tuple(original.shape[i] for i in retained)
        rows = math.prod(original.shape[i] for i in axes)
        columns = math.prod(shape)
        maximum = np.iinfo(np.intc).max
        limit = {'skewtest': 46300, 'kurtosistest': 1290, 'normaltest': 1290,
                 'shapiro': maximum//2}.get(method, maximum)
        if method == 'anderson':
            limit = 46340 if options['dist_code'] == 0 else maximum//2
        if rows > limit or max(rows, columns, original.size) > maximum:
            raise ValueError('sample count exceeds the native integer-product or C-int limit')
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        target = tuple(1 if i in axes else original.shape[i] for i in range(rank)) if keepdims else shape
        fields = dict(statistic=np.float64, pvalue=np.float64)
        widths = {}
        if method in ('shapiro', 'anderson'): fields['native_status'] = np.intc
        if method == 'anderson':
            levels = 6 if options['dist_code'] == 2 else 5
            widths = dict(critical_values=levels, significance_level=levels, fit_params=2)
            fields.update(dict.fromkeys(widths, np.float64))
            options.update(n_levels=levels, n_fit=2)
        if out is not None and (not isinstance(out, dict) or set(out) != set(fields)):
            raise ValueError('out must contain exactly the requested result keys')
        buffers = {}
        if out is not None:
            for key, dtype in fields.items():
                field_shape = target+((widths[key],) if key in widths else ())
                buffers.update(_buffers({key: out[key]}, field_shape, {key: dtype},
                                         (original, *buffers.values())))
        packed = np.array(np.transpose(original, axes+retained).reshape((rows, columns), order='F'),
                          dtype=np.float64, order='F', copy=True)
        result = getattr(self._slices, method)(packed, nan_policy=policies[nan_policy], **options)
        if result.status == 2:
            raise ValueError('observations contain NaN')
        values = {}
        for key, value in result.outputs.items():
            if key in widths:
                value = np.moveaxis(value.reshape((widths[key],)+shape, order='F'), 0, -1)
                value = value.reshape(target+(widths[key],), order='F')
            else: value = value.reshape(target, order='F')
            values[key] = value
        if buffers:
            if result.status == 0:
                for key in fields: buffers[key][...] = values[key]
            values = buffers
        return ArrayResult(result.status, values)

    def f_oneway(self, *samples, axis=0, equal_var=True, nan_policy='propagate',
                 keepdims=False, out=None):
        """Classical or Welch ANOVA over independently sized sample axes."""
        return self._groups('f_oneway', samples, axis, nan_policy, keepdims, out,
                            equal_var=_flag(equal_var, 'equal_var'))

    def bartlett(self, *samples, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Bartlett variance-homogeneity tests."""
        return self._groups('bartlett', samples, axis, nan_policy, keepdims, out)

    def levene(self, *samples, center='median', proportiontocut=.05, axis=0,
               nan_policy='propagate', keepdims=False, out=None):
        """Levene tests; trimming affects the center only (see the contract)."""
        return self._centered_groups('levene', samples, center, proportiontocut,
                                     axis, nan_policy, keepdims, out)

    def fligner(self, *samples, center='median', proportiontocut=.05, axis=0,
                nan_policy='propagate', keepdims=False, out=None):
        """Fligner tests; trimming affects the center only (see the contract)."""
        return self._centered_groups('fligner', samples, center, proportiontocut,
                                     axis, nan_policy, keepdims, out)

    def kruskal(self, *samples, axis=0, nan_policy='propagate', keepdims=False, out=None):
        """Tie-corrected Kruskal-Wallis tests (packed length at most 1290)."""
        return self._groups('kruskal', samples, axis, nan_policy, keepdims, out)

    def friedmanchisquare(self, *samples, axis=0, nan_policy='propagate',
                          keepdims=False, out=None):
        """Paired conditions; omission removes a subject from every condition."""
        return self._groups('friedmanchisquare', samples, axis, nan_policy, keepdims, out)

    def _centered_groups(self, method, samples, center, proportiontocut, axis,
                         nan_policy, keepdims, out):
        centers = {'median': 0, 'mean': 1, 'trimmed': 2}
        if not isinstance(center, str) or center not in centers:
            raise ValueError('center must be median, mean or trimmed')
        proportiontocut = _scalar(proportiontocut, 'proportiontocut')
        if not math.isfinite(proportiontocut) or not 0 <= proportiontocut < .5:
            raise ValueError('proportiontocut must be finite and in [0,0.5)')
        return self._groups(method, samples, axis, nan_policy, keepdims, out,
                            center_code=centers[center], proportiontocut=proportiontocut)

    def _groups(self, method, samples, axis, nan_policy, keepdims, out, **options):
        paired = method == 'friedmanchisquare'
        if len(samples) < (3 if paired else 2):
            raise ValueError('at least three paired conditions or two independent groups required')
        originals = [_real(a) for a in samples]
        if any(not 1 <= a.ndim <= 15 for a in originals):
            raise ValueError('samples must have rank one through fifteen')
        rank = max(a.ndim for a in originals)
        arrays = [a.reshape((1,)*(rank-a.ndim)+a.shape) for a in originals]
        axes = tuple(sorted(_axes(axis, rank)))
        retained = tuple(i for i in range(rank) if i not in axes)
        shape = np.broadcast_shapes(*(tuple(a.shape[i] for i in retained) for a in arrays))
        rows = [math.prod(a.shape[i] for i in axes) for a in arrays]
        if paired and any(any(a.shape[i] != arrays[0].shape[i] for i in axes) for a in arrays):
            raise ValueError('paired conditions require identical reduced extents')
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        columns = math.prod(shape)
        total, k = sum(rows), len(arrays)
        maximum = np.iinfo(np.intc).max
        if max(k, columns, total, total*columns) > maximum or total > maximum//2:
            raise ValueError('packed counts and native rank indices exceed the C-int range')
        if method == 'kruskal' and total > 1290:
            raise ValueError('native Kruskal tie products require packed length at most 1290')
        if method == 'f_oneway' and not options['equal_var'] and k*k > maximum:
            raise ValueError('native Welch group-count product exceeds the C-int range')
        if paired and (k > 1290 or k*(k*k-1)*rows[0] > maximum):
            raise ValueError('native Friedman integer products exceed the C-int range')
        target = shape
        if keepdims:
            sizes = iter(shape)
            target = tuple(1 if i in axes else next(sizes) for i in range(rank))
        buffers = _buffers(out, target, dict.fromkeys(('statistic', 'pvalue'), np.float64), originals)
        packed = []
        for a, n in zip(arrays, rows):
            expanded = list(a.shape)
            for i, extent in zip(retained, shape): expanded[i] = extent
            packed.append(np.array(np.transpose(np.broadcast_to(a, expanded), axes+retained).reshape(
                (n, columns), order='F'), dtype=np.float64, order='F', copy=True))
        if paired:
            values = np.asfortranarray(np.stack(packed, axis=0))
        else:
            values = np.asfortranarray(np.concatenate(packed, axis=0))
            options['lengths'] = np.asarray(rows, dtype=np.intc)
        raw_out = {key: value.reshape(columns, order='F') for key, value in buffers.items()} if buffers else None
        result = getattr(self._slices, method)(values, nan_policy=policies[nan_policy],
                                              out=raw_out, **options)
        if result.status == 2:
            raise ValueError('observations contain NaN')
        outputs = buffers if buffers else {key: value.reshape(target, order='F')
                                          for key, value in result.outputs.items()}
        return ArrayResult(result.status, outputs)

    def ranksums(self, x, y, alternative='two-sided', axis=0, nan_policy='propagate',
                  keepdims=False, out=None):
        """Normal rank-sum approximation without tie correction."""
        return self._samples('ranksums', x, y, axis, nan_policy, alternative, keepdims, out)

    def wilcoxon(self, x, y=None, zero_method='wilcox', correction=False,
                  alternative='two-sided', method='auto', axis=0, nan_policy='propagate',
                  keepdims=False, out=None):
        """Native signed-rank test; permutation means exhaustive sign enumeration."""
        zero = {'wilcox': 0, 'pratt': 1, 'zsplit': 2}
        methods = {'auto': 0, 'exact': 1, 'asymptotic': 2, 'permutation': 3}
        if not isinstance(zero_method, str) or zero_method not in zero:
            raise ValueError('zero_method must be wilcox, pratt or zsplit')
        if not isinstance(method, str) or method not in methods:
            raise ValueError('method must be auto, exact, asymptotic or permutation')
        return self._samples('wilcoxon', x, y, axis, nan_policy, alternative, keepdims, out,
                             has_y=int(y is not None), zero_code=zero[zero_method],
                             correction=_flag(correction, 'correction'), method_code=methods[method])

    def chisquare(self, f_obs, f_exp=None, ddof=0, axis=0, nan_policy='propagate',
                   keepdims=False, out=None):
        """Category-frequency tests with optional expected frequencies."""
        return self._frequency('chisquare', f_obs, f_exp, ddof, axis, nan_policy, keepdims, out)

    def power_divergence(self, f_obs, f_exp=None, ddof=0, axis=0, lambda_=None,
                         nan_policy='propagate', keepdims=False, out=None):
        """Cressie-Read tests; accepts the six native/SciPy lambda aliases."""
        return self._frequency('power_divergence', f_obs, f_exp, ddof, axis, nan_policy,
                               keepdims, out, lambda_=_lambda(lambda_))

    def _frequency(self, method, f_obs, f_exp, ddof, axis, nan_policy, keepdims, out, **options):
        a = _real(f_obs)
        b = np.zeros_like(a) if f_exp is None else _real(f_exp)
        a, b = np.broadcast_arrays(a, b)
        return self._samples(method, a, b, axis, nan_policy, 'two-sided', keepdims, out,
                             has_exp=int(f_exp is not None), ddof=_signed_int(ddof, 'ddof'), **options)

    def fisher_exact(self, table, alternative='two-sided', out=None):
        """Exact tests for integer tables with trailing shape (2,2)."""
        return self._tables('fisher_exact', table, out, alternative_code=_alternative(alternative))

    def chi2_contingency(self, observed, correction=True, lambda_=None, out=None):
        """Tests of trailing two-dimensional tables, with integer dof and expected frequencies."""
        return self._tables('chi2_contingency', observed, out,
                             correction=_flag(correction, 'correction'), lambda_=_lambda(lambda_))

    def _tables(self, method, observed, out, **options):
        original = np.asarray(observed)
        fisher = method == 'fisher_exact'
        maximum = np.iinfo(np.intc).max
        if not 2 <= original.ndim <= 15:
            raise ValueError('tables require rank two through fifteen, with trailing row/column axes')
        if fisher:
            if original.dtype.kind not in 'iu':
                raise TypeError('Fisher tables require integer counts')
            if original.shape[-2:] != (2, 2):
                raise ValueError('Fisher tables must have trailing shape (2,2)')
            if np.any(original < np.iinfo(np.intc).min) or np.any(original > maximum):
                raise ValueError('table counts must fit a C int')
            positive = np.all(original >= 0, axis=(-2, -1))
            totals = np.sum(original.astype(np.int64), axis=(-2, -1))
            if np.any(positive & (totals > maximum//2)):
                raise ValueError('twice each nonnegative table total must fit a C int')
        else:
            _real(original)
        shape = original.shape[:-2]
        nr, nc = original.shape[-2:]
        nt = math.prod(shape)
        if not nr or not nc or max(nr, nc, nt, nr*nc, original.size) > maximum:
            raise ValueError('table extents must be positive and packed counts must fit a C int')
        fields = {'statistic': np.float64, 'pvalue': np.float64}
        shapes = {k: shape for k in fields}
        if not fisher:
            fields.update(dof=np.intc, expected_freq=np.float64)
            shapes.update(dof=shape, expected_freq=original.shape)
        # _buffers accepts one logical shape; validate each shape while retaining
        # cross-output alias checks for the mixed scalar/table results.
        if out is not None and (not isinstance(out, dict) or set(out) != set(fields)):
            raise ValueError('out must contain every requested result field')
        buffers = {}
        if out is not None:
            for key, dtype in fields.items():
                checked = _buffers({key: out[key]}, shapes[key], {key: dtype},
                                   (original, *buffers.values()))
                buffers.update(checked)
        packed = np.array(np.moveaxis(original, (-2, -1), (0, 1)).reshape((nr, nc, nt), order='C'),
                          dtype=np.intc if fisher else np.float64, order='F', copy=True)
        # Batch coordinates are packed in C order. Stage every result before
        # copying to potentially Fortran-contiguous caller buffers.
        result = getattr(self._slices, method)(packed, **options)
        values = {}
        for key, value in result.outputs.items():
            if key == 'expected_freq':
                value = np.moveaxis(value.reshape((nr, nc)+shape, order='C'), (0, 1), (-2, -1))
            else:
                value = value.reshape(shape, order='C')
            values[key] = value
        if buffers:
            if result.status == 0:
                for key in fields: buffers[key][...] = values[key]
            values = buffers
        return ArrayResult(result.status, values)

    def ttest_1samp(self, x, popmean, axis=0, nan_policy='propagate',
                    alternative='two-sided', keepdims=False, out=None):
        """One-sample t-test; popmean broadcasts over retained coordinates."""
        return self._samples('ttest_1samp', x, None, axis, nan_policy, alternative,
                             keepdims, out, popmean=popmean)

    def ttest_ind(self, x, y, axis=0, equal_var=True, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Independent pooled-variance or Welch tests; sample lengths may differ."""
        return self._samples('ttest_ind', x, y, axis, nan_policy, alternative,
                             keepdims, out, equal_var=_flag(equal_var, 'equal_var'))

    def ttest_rel(self, x, y, axis=0, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Paired t-test with matched reduced extents and paired NaN omission."""
        return self._samples('ttest_rel', x, y, axis, nan_policy, alternative, keepdims, out)

    def pearsonr(self, x, y, axis=0, alternative='two-sided',
                 nan_policy='propagate', keepdims=False, out=None):
        """Paired Pearson correlation tests, independently for each retained slice."""
        return self._samples('pearsonr', x, y, axis, nan_policy, alternative, keepdims, out)

    def spearmanr(self, x, y, axis=0, nan_policy='propagate',
                  alternative='two-sided', keepdims=False, out=None):
        """Paired Spearman tests; returns slice-wise coefficients, not a matrix."""
        return self._samples('spearmanr', x, y, axis, nan_policy, alternative, keepdims, out)

    def mannwhitneyu(self, x, y, use_continuity=True, alternative='two-sided',
                     axis=0, method='asymptotic', nan_policy='propagate',
                     keepdims=False, out=None):
        """Tie-corrected asymptotic U tests; exact/automatic methods are unavailable."""
        if not isinstance(method, str) or method != 'asymptotic':
            raise ValueError('only method=asymptotic is supported by the native implementation')
        return self._samples('mannwhitneyu', x, y, axis, nan_policy, alternative,
                             keepdims, out, use_continuity=_flag(use_continuity, 'use_continuity'))

    def _samples(self, method, x, y, axis, nan_policy, alternative, keepdims, out, **options):
        originals = [_real(x)] + ([] if y is None else [_real(y)])
        if any(not 1 <= a.ndim <= 15 for a in originals):
            raise ValueError('samples must have rank one through fifteen')
        rank = max(a.ndim for a in originals)
        arrays = [a.reshape((1,)*(rank-a.ndim)+a.shape) for a in originals]
        axes = tuple(sorted(_axes(axis, rank)))
        retained = tuple(i for i in range(rank) if i not in axes)
        shape = np.broadcast_shapes(*(tuple(a.shape[i] for i in retained) for a in arrays))
        if len(arrays) == 2 and method in ('ttest_rel', 'pearsonr', 'spearmanr', 'wilcoxon',
                                          'chisquare', 'power_divergence'):
            if any(arrays[0].shape[i] != arrays[1].shape[i] for i in axes):
                raise ValueError('paired samples require identical extents along reduced axes')
        if not isinstance(keepdims, (bool, np.bool_)):
            raise TypeError('keepdims must be boolean')
        policies = {'propagate': 0, 'omit': 1, 'raise': 2}
        if not isinstance(nan_policy, str) or nan_policy not in policies:
            raise ValueError('nan_policy must be propagate, omit or raise')
        alternative_code = _alternative(alternative)
        columns = math.prod(shape)
        rows = [math.prod(a.shape[i] for i in axes) for a in arrays]
        maximum = np.iinfo(np.intc).max
        if max(columns, *rows, *(columns*n for n in rows)) > maximum:
            raise ValueError('packed dimensions and element counts must fit a C int')
        if method in ('ttest_ind', 'mannwhitneyu') and sum(rows) >= maximum:
            raise ValueError('combined sample length must be smaller than the maximum C int')
        if ((method == 'spearmanr' and rows[0] > maximum//2) or
                (method == 'mannwhitneyu' and sum(rows) > maximum//2)):
            raise ValueError('twice the ranked observation count must fit a C int')
        if method == 'ranksums' and (sum(rows) > maximum//2 or rows[0]*rows[1]*(sum(rows)+1) > maximum):
            raise ValueError('native rank-sum integer variance product exceeds the C-int range')
        if method == 'wilcoxon' and rows[0] > 1023:
            raise ValueError('native Wilcoxon integer products require at most 1023 observations')
        if method == 'ttest_1samp':
            popmean = _real(options.pop('popmean'))
            originals.append(popmean)
            if popmean.ndim == rank and all(popmean.shape[i] == 1 for i in axes):
                popmean = np.squeeze(popmean, axis=axes)
            options['popmean'] = np.array(np.broadcast_to(popmean, shape).reshape(columns, order='F'),
                                           dtype=np.float64, order='F', copy=True)
        target = shape
        if keepdims:
            sizes = iter(shape)
            target = tuple(1 if i in axes else next(sizes) for i in range(rank))
        fields = ('statistic', 'pvalue', 'df') if method.startswith('ttest') else ('statistic', 'pvalue')
        if method == 'wilcoxon': fields = ('statistic', 'pvalue', 'zstatistic')
        buffers = _buffers(out, target, dict.fromkeys(fields, np.float64), originals)
        packed = []
        for a, n in zip(arrays, rows):
            expanded = list(a.shape)
            for i, extent in zip(retained, shape):
                expanded[i] = extent
            packed.append(np.array(np.transpose(np.broadcast_to(a, expanded), axes+retained).reshape(
                (n, columns), order='F'), dtype=np.float64, order='F', copy=True))
        if y is not None:
            options['f_exp' if method in ('chisquare', 'power_divergence') else 'y'] = packed[1]
        elif method == 'wilcoxon':
            options['y'] = np.zeros_like(packed[0], order='F')
        raw_out = {k: v.reshape(columns, order='F') for k, v in buffers.items()} if buffers else None
        if method not in ('chisquare', 'power_divergence'):
            options['alternative_code'] = alternative_code
        result = getattr(self._slices, method)(packed[0], nan_policy=policies[nan_policy],
                                              out=raw_out, **options)
        if result.status == 2:
            raise ValueError('observations contain NaN')
        if result.status == 1 and method in ('chisquare', 'power_divergence'):
            raise ValueError('invalid native frequency-test degrees-of-freedom adjustment')
        values = buffers if buffers else {k: v.reshape(target, order='F') for k, v in result.outputs.items()}
        return ArrayResult(result.status, values)

    def ttest_ind_from_stats(self, mean1, std1, nobs1, mean2, std2, nobs2,
                             equal_var=True, alternative='two-sided', out=None):
        """Broadcast summary inputs; observation counts require integer values."""
        values = [mean1, std1, nobs1, mean2, std2, nobs2]
        originals = []
        limits = np.iinfo(np.intc)
        for i, value in enumerate(values):
            a = np.asarray(value)
            if i in (2, 5):
                if a.dtype.kind not in 'iu':
                    raise TypeError('observation counts must be integer arrays or scalars')
                if np.any(a < limits.min) or np.any(a > limits.max):
                    raise ValueError('observation counts must fit a C int')
            else:
                a = _real(value)
            if a.ndim > 15:
                raise ValueError('summary inputs must have rank at most fifteen')
            originals.append(a)
        arrays = np.broadcast_arrays(*originals)
        shape = arrays[0].shape
        n = arrays[0].size
        if n > limits.max:
            raise ValueError('summary element count must fit a C int')
        positive = (arrays[2] > 0) & (arrays[5] > 0)
        if np.any(arrays[2][positive].astype(np.int64)+arrays[5][positive].astype(np.int64) > limits.max):
            raise ValueError('combined observation counts must fit a C int')
        buffers = _buffers(out, shape, dict.fromkeys(('statistic', 'pvalue', 'df'), np.float64), originals)
        names = ('mean1', 'std1', 'nobs1', 'mean2', 'std2', 'nobs2')
        packed = {name: np.array(a.reshape(n, order='F'), dtype=np.intc if i in (2, 5) else np.float64,
                                 order='F', copy=True) for i, (name, a) in enumerate(zip(names, arrays))}
        raw_out = {k: v.reshape(n, order='F') for k, v in buffers.items()} if buffers else None
        result = self._slices.ttest_ind_from_stats(**packed, equal_var=_flag(equal_var, 'equal_var'),
                    alternative_code=_alternative(alternative), out=raw_out)
        outputs = buffers if buffers else {k: v.reshape(shape, order='F') for k, v in result.outputs.items()}
        return ArrayResult(result.status, outputs)
