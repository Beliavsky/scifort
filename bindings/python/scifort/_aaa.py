# SPDX-License-Identifier: MIT
"""Owned real/complex adaptive rational approximations through generated adapters."""
import warnings
import numpy as np
from ._piecewise import _PolynomialOwner, _owner
from ._fitpack import _integer
from ._bivariate import _disjoint
from .interpolate import _checked, _capacity

AAA_GROUPS = ('interpolate_aaa', 'interpolate_aaa_real', 'interpolate_aaa_complex')


def _data(value):
    result = np.asarray(value, dtype=np.complex128 if np.iscomplexobj(value) else np.float64)
    if result.ndim != 1:
        raise ValueError('AAA samples must be vectors')
    return result


def _outcome(values, code, return_status, operation, *, warn=False):
    if return_status:
        return values, int(code)
    if code:
        message = 'AAA '+operation+' returned native status '+str(code)
        if warn:
            warnings.warn(message+'; returned values are retained', RuntimeWarning, stacklevel=3)
        else:
            raise ValueError(message)
    return values


class AAA(_PolynomialOwner):
    """Adaptive scalar rational model; complex input in either vector selects a complex owner.

    Validity, convergence, construction status and last cleanup status are
    separate diagnostics. Samples with nonfinite values are discarded by the
    native fitter. The model copies inputs and owns its retained representation.
    """

    def __init__(self, groups, x, y, *, rtol=None, max_terms=None,
                 clean_up=None, clean_up_tol=None):
        x, y = _disjoint(_data(x), _data(y))
        variant = ('c' if np.iscomplexobj(x) else 'r')+('c' if np.iscomplexobj(y) else 'r')
        label = 'aaa_real' if variant == 'rr' else 'aaa_complex'
        self._adopt(groups, label, _owner(groups, label), ())
        try:
            if max_terms is not None:
                max_terms = _integer(max_terms, 'support budget')
            result = getattr(groups['interpolate_aaa'], variant)(
                x, y, rtol=rtol, max_terms=max_terms, clean_up=clean_up,
                clean_up_tol=clean_up_tol, destination=self._handle)
            if result.status == 1:
                raise ValueError('AAA returned an unusable model; native status '+
                                 str(result.outputs['native_code']))
            outputs = _checked(result)
            self.construction_status = int(outputs['native_code'])
            if self.construction_status:
                warnings.warn('AAA construction returned native status '+str(self.construction_status)+
                              '; a valid representation was retained', RuntimeWarning, stacklevel=2)
        except BaseException:
            self.close()
            raise

    def _scalar(self, name):
        return _checked(getattr(self._raw, name)(self._handle))['values']

    @property
    def converged(self):
        return bool(self._scalar('converged'))

    @property
    def fit_status(self):
        return int(self._scalar('fit_status'))

    @property
    def cleanup_status(self):
        return int(self._scalar('cleanup_status'))

    @property
    def max_error(self):
        return self._scalar('max_error')

    def _array(self, name):
        with self._handle._lock:
            return _capacity(self._raw, name, self._handle)['values']

    @property
    def support_points(self):
        return self._array('support_points')

    @property
    def support_values(self):
        return self._array('support_values')

    @property
    def weights(self):
        return self._array('weights')

    @property
    def errors(self):
        return self._array('errors')

    def __call__(self, q, *, return_status=False):
        """Evaluate arbitrary query shapes; retain partial arrays and warn on query errors.

        return_status=True returns (values,native_code) without emitting a warning.
        The native code describes the first failed query; failed slots contain NaN.
        """
        complex_query = np.iscomplexobj(q)
        query = np.asarray(q, dtype=np.complex128 if complex_query else np.float64)
        name = 'values_complex' if complex_query else 'values_real'
        result = _checked(getattr(self._raw, name)(
            self._handle, query.ravel(order='F'), n_values1=query.size))
        values = result['values'].reshape(query.shape, order='F')
        if not query.shape:
            values = values.item()
        return _outcome(values, result['native_code'], return_status, 'evaluation', warn=True)

    def _spectral(self, name, return_status):
        with self._handle._lock:
            # A finite spectrum contains at most m-1 entries. Requesting this
            # bound avoids performing the eigenvalue calculation twice.
            capacity = max(0, len(self.support_points)-1)
            result = _checked(getattr(self._raw, name)(self._handle, n_values1=capacity))
            values = result['values'][:int(result['used_values1'])].copy()
            return _outcome(values, result['native_code'], return_status, name)

    def poles(self, *, return_status=False):
        return self._spectral('poles', return_status)

    def roots(self, *, return_status=False):
        return self._spectral('roots', return_status)

    def residues(self, *, return_status=False):
        return self._spectral('residues', return_status)

    def clean_up(self, cleanup_tol=None, *, return_status=False):
        """Return removed support count; preserve native diagnostics after failed attempts."""
        with self._handle._lock:
            result = _checked(self._raw.clean_up(self._handle, cleanup_tol=cleanup_tol))
            count, code = int(result['values']), int(result['native_code'])
            if code == 0 and count > 0 and not self.converged:
                warnings.warn('AAA cleanup loosened the fit beyond its sample tolerance',
                              RuntimeWarning, stacklevel=2)
            return _outcome(count, code, return_status, 'cleanup')
