# SPDX-License-Identifier: MIT
"""Typed structural inspection and native structured reduction/solve layouts."""
import numpy as np
from ._matrix_products import _native_category


STRUCTURE_SOLVE_GROUPS=tuple(
    ['matrix_inspect_'+t+s for t in ('i32','i64','r','c') for s in ('','_batch')]+
    ['indefinite_'+t+'_'+r for t in ('real','complex') for r in ('matrix','vector')]+
    ['band_reduce_'+t for t in ('real','complex')])


class StructureSolves:
    """Project geometry, type selection and indexing above generated native calls."""

    def _inspect_matrix(self,method,a,**options):
        a=self._structure_array(a,'a',(2,3))
        if a.dtype.kind=='b':a=a.astype(np.int32)
        group='matrix_inspect_'+_native_category(a.dtype)+('_batch' if a.ndim==3 else '')
        return self._structure_call(group,method,a=a,**options)

    def bandwidth(self,a):
        """Return native lower/upper bandwidths; one leading batch axis is supported."""
        result=self._inspect_matrix('bandwidth',a)
        return result['lower'],result['upper']

    def issymmetric(self,a,atol=None,rtol=None):
        """Check native transpose symmetry, preserving optional tolerance absence."""
        return self._inspect_matrix('issymmetric',a,atol=atol,rtol=rtol)['result_value']

    def ishermitian(self,a,atol=None,rtol=None):
        """Check native conjugate symmetry; integer comparisons remain exact."""
        return self._inspect_matrix('ishermitian',a,atol=atol,rtol=rtol)['result_value']

    def band_to_tridiagonal(self,ab,lower=False,compute_q=False):
        """SciFort extension: return (d,e[,Q]) from a packed symmetric/Hermitian band."""
        ab=self._structure_array(ab,'ab',(2,))
        lower=self._map_bool(lower,'lower');compute_q=self._map_bool(compute_q,'compute_q')
        category,arrays=self._factor_inputs(ab=ab)
        result=self._structure_call('band_reduce_'+category,'band_to_tridiagonal',**arrays,
                                    ne=max(0,ab.shape[1]-1),lower=lower,want_q=int(compute_q))
        answer=(result['d'],result['e'])
        return answer+(result['q'],) if compute_q else answer

    def solve_indefinite(self,a,b,lower=True,hermitian=True):
        """SciFort extension: factor and solve a symmetric/Hermitian indefinite system."""
        a=self._structure_array(a,'a',(2,));b=self._structure_array(b,'b',(1,2))
        lower=self._map_bool(lower,'lower');hermitian=self._map_bool(hermitian,'hermitian')
        category,arrays=self._factor_inputs(a=a,b=b)
        options=dict(lower=lower)
        if category=='complex':options['hermitian']=hermitian
        group='indefinite_'+category+('_vector' if b.ndim==1 else '_matrix')
        return self._structure_call(group,'solve_indefinite',**arrays,**options)['x']

    def ldl_solve(self,lu,d,perm,b,lower=True,hermitian=True):
        """SciFort extension: reuse native LDL factors with a zero-based permutation."""
        lu=self._structure_array(lu,'lu',(2,));d=self._structure_array(d,'d',(2,))
        b=self._structure_array(b,'b',(1,2));perm=np.asarray(perm)
        lower=self._map_bool(lower,'lower');hermitian=self._map_bool(hermitian,'hermitian')
        if perm.ndim!=1 or perm.dtype.kind not in 'iu':
            raise TypeError('perm must be an integer vector')
        n=lu.shape[0]
        if perm.size!=n or np.any(perm<0) or np.any(perm>=n):
            raise ValueError('perm must contain zero-based indices within the factor order')
        category,arrays=self._factor_inputs(lu=lu,d=d,b=b)
        arrays['perm']=perm.astype(np.int64)+1
        options=dict(lower=lower)
        if category=='complex':options['hermitian']=hermitian
        group='indefinite_'+category+('_vector' if b.ndim==1 else '_matrix')
        return self._structure_call(group,'ldl_solve',**arrays,**options)['x']
