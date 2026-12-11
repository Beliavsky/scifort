# SPDX-License-Identifier: MIT
"""Native factor application, cosine-sine and eigenbasis conversion layouts."""
import numpy as np
from ._matrix_products import _native_category


FACTOR_MAP_GROUPS=tuple(
    ['qr_map_'+pair+'_'+rank for pair in ('rr','cc','rc','cr') for rank in ('matrix','vector')]+
    ['cs_decomp_'+t for t in ('real','complex')]+
    ['eig_real_basis_'+t+s for t in ('complex','real','real_values') for s in ('','_batch')]+
    ['svd_diagonal_'+t+s for t in ('i32','i64','r','c') for s in ('','_batch')])


class FactorMaps:
    """Array geometry and native method selection above generated numeric calls."""

    @staticmethod
    def _map_bool(value,name):
        if not isinstance(value,(bool,np.bool_)):raise TypeError(f'{name} must be a boolean')
        return bool(value)

    @staticmethod
    def _map_mode(mode):
        if not isinstance(mode,str) or mode not in ('left','right'):
            raise ValueError("mode must be 'left' or 'right'")

    @staticmethod
    def _map_numeric(a):
        return np.asarray(a,dtype=np.complex128 if np.iscomplexobj(a) else np.float64)

    @staticmethod
    def _map_product_shape(a,c,mode):
        m,n=a.shape;k=min(m,n)
        if c.ndim==1:return dict(cout=m if mode=='left' else k)
        return dict(prows=m if mode=='left' else c.shape[0],
                    pcols=c.shape[1] if mode=='left' else k)

    def qr_apply(self,af,tau,c,mode='right',conjugate=False):
        """SciFort extension: apply economic Q from compact factors without forming it.

        conjugate selects elementwise conjugation of Q, not an adjoint operation.
        """
        self._map_mode(mode);conjugate=self._map_bool(conjugate,'conjugate')
        af=self._structure_array(af,'af',(2,));tau=self._structure_array(tau,'tau',(1,))
        c=self._structure_array(c,'c',(1,2))
        category,arrays=self._factor_inputs(af=af,tau=tau,c=c)
        group='qr_map_'+('cc' if category=='complex' else 'rr')+('_vector' if c.ndim==1 else '_matrix')
        return self._structure_call(group,'qr_apply',**arrays,mode=mode,conjugate=conjugate,
                                    **self._map_product_shape(af,c,mode))['product']

    def qr_multiply(self,a,c,mode='right',pivoting=False,conjugate=False):
        """Factor A and apply economic Q, returning (product,R[,zero-based pivots])."""
        self._map_mode(mode);pivoting=self._map_bool(pivoting,'pivoting')
        conjugate=self._map_bool(conjugate,'conjugate')
        a=self._map_numeric(self._structure_array(a,'a',(2,)))
        c=self._map_numeric(self._structure_array(c,'c',(1,2)))
        pair=('c' if np.iscomplexobj(a) else 'r')+('c' if np.iscomplexobj(c) else 'r')
        group='qr_map_'+pair+('_vector' if c.ndim==1 else '_matrix')
        arrays=self._structure_separate(a=a,c=c)
        result=self._structure_call(group,'qr_multiply',**arrays,mode=mode,conjugate=conjugate,
                                    want_pivots=int(pivoting),k=min(a.shape),
                                    **self._map_product_shape(a,c,mode))
        answer=(result['product'],result['r'])
        return answer+(result['pivots'].astype(np.intp)-1,) if pivoting else answer

    def cossin(self,x,p=None,q=None,separate=False,swap_sign=False,compute_u=True,compute_vh=True):
        """Return native cosine-sine factors; separate=True returns block factors and angles."""
        x=self._map_numeric(self._structure_array(x,'x',(2,)))
        m=x.shape[0]
        if x.shape[1]!=m or m<2:raise ValueError('x must be square with order at least two')
        p=m//2 if p is None else self._factor_index(p,'p')
        q=m//2 if q is None else self._factor_index(q,'q')
        if not 1<=p<m or not 1<=q<m:raise ValueError('p and q must be strictly inside the matrix order')
        separate=self._map_bool(separate,'separate');swap_sign=self._map_bool(swap_sign,'swap_sign')
        compute_u=self._map_bool(compute_u,'compute_u');compute_vh=self._map_bool(compute_vh,'compute_vh')
        category='complex' if np.iscomplexobj(x) else 'real';suffix='h' if category=='complex' else 't'
        group='cs_decomp_'+category
        if separate:
            result=self._structure_call(group,'cossin_separate',x=x,p=p,q=q,mp=m-p,mq=m-q,
                                        angles=min(p,m-p,q,m-q),swap_sign=swap_sign)
            left=(result['u1'],result['u2']) if compute_u else (np.empty((0,0),dtype=x.dtype),)*2
            right=(result['v1'+suffix],result['v2'+suffix]) if compute_vh else (np.empty((0,0),dtype=x.dtype),)*2
            return left,result['theta'],right
        result=self._structure_call(group,'cossin',x=x,p=p,q=q,swap_sign=swap_sign,
                                    compute_u=compute_u,compute_vh=compute_vh,
                                    urows=m if compute_u else 0,ucols=m if compute_u else 0,
                                    vrows=m if compute_vh else 0,vcols=m if compute_vh else 0)
        return result['u'],result['cs'],result['v'+suffix]

    def cdf2rdf(self,w,v):
        """Return native real block eigenvalues and basis columns, including one leading batch."""
        w=self._structure_array(w,'w',(1,2));v=self._structure_array(v,'v',(2,3))
        if v.ndim!=w.ndim+1:raise ValueError('w/v must have matching scalar or leading-batch layouts')
        if np.iscomplexobj(w):
            category='complex';w=np.asarray(w,dtype=np.complex128);v=np.asarray(v,dtype=np.complex128)
        elif np.iscomplexobj(v):category='real_values';w=self._map_numeric(w);v=self._map_numeric(v)
        else:category='real';w=self._map_numeric(w);v=self._map_numeric(v)
        arrays=self._structure_separate(w=w,v=v)
        result=self._structure_call('eig_real_basis_'+category+('_batch' if w.ndim==2 else ''),
                                    'cdf2rdf',**arrays)
        return result['wr'],result['vr']

    def _typed_diagsvd(self,singular_values,m,n):
        """Copy diagonal entries into a typed rectangular sigma matrix, with optional leading batches."""
        values=self._structure_array(singular_values,'singular_values',(1,2))
        m=self._factor_index(m,'m');n=self._factor_index(n,'n')
        if values.dtype.kind=='b':values=values.astype(np.int32)
        category=_native_category(values.dtype)
        group='svd_diagonal_'+category+('_batch' if values.ndim==2 else '')
        return self._structure_call(group,'diagsvd',singular_values=values,m=m,n=n)['result_matrix']
