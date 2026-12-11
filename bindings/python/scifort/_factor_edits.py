# SPDX-License-Identifier: MIT
"""Native LDL/RQ and QR edit layouts above generated explicit-shape adapters."""
import numpy as np


FACTOR_EDIT_GROUPS=tuple(['ldl_'+t for t in ('real','complex')]+
                       ['rq_'+t+s for t in ('real','complex') for s in ('','_batch')]+
                       ['qr_edit_'+t+'_'+r for t in ('real','complex') for r in ('vector','matrix')])


class FactorEdits:
    """Type selection, index conversion and result geometry for native factor methods."""

    def _factor_inputs(self,**values):
        arrays={name:self._matrix_numeric(value,name,np.asarray(value).ndim) for name,value in values.items()}
        complex_values=any(np.iscomplexobj(a) for a in arrays.values())
        dtype=np.complex128 if complex_values else np.float64
        arrays={name:np.asarray(a,dtype=dtype) for name,a in arrays.items()}
        return ('complex' if complex_values else 'real'),self._structure_separate(**arrays)

    @staticmethod
    def _factor_index(value,name):
        if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,np.integer)):
            raise TypeError(f'{name} must be an integer')
        return int(value)

    def ldl(self,a,lower=True,hermitian=True):
        """Return native LDL factors and a zero-based row permutation for triangularizing LU."""
        a=self._structure_array(a,'a',(2,))
        for name,value in (('lower',lower),('hermitian',hermitian)):
            if not isinstance(value,(bool,np.bool_)):raise TypeError(f'{name} must be a boolean')
        category,arrays=self._factor_inputs(a=a)
        options=dict(lower=lower)
        if category=='complex':options['hermitian']=hermitian
        result=self._structure_call('ldl_'+category,'ldl',**arrays,**options)
        return result['lu'],result['d'],result['perm'].astype(np.intp)-1

    def rq(self,a,mode='full',*,check_finite=True):
        """Return native RQ factors, or full-shape R only for mode='r'; one leading batch is supported."""
        a=self._structure_array(a,'a',(2,3))
        if not isinstance(mode,str) or mode not in ('full','economic','r'):
            raise ValueError("mode must be 'full', 'economic' or 'r'")
        category,arrays=self._factor_inputs(a=a)
        group='rq_'+category+('_batch' if a.ndim==3 else '')
        if mode=='r':return self._structure_call(group,'rq_r',**arrays,check_finite=check_finite)['r']
        result=self._structure_call(group,'rq',**arrays,mode=mode,check_finite=check_finite,
                                    nq=a.shape[-1] if mode=='full' else min(a.shape[-2:]))
        return result['r'],result['q']

    def qr_update(self,q,r,u,v):
        """Return QR factors for Q R + u v^H, with vector or matching rank-k update arrays."""
        q=self._structure_array(q,'q',(2,));r=self._structure_array(r,'r',(2,))
        u=self._structure_array(u,'u',(1,2));v=self._structure_array(v,'v',(1,2))
        if u.ndim!=v.ndim:raise ValueError('u and v must both be vectors or both be matrices')
        category,arrays=self._factor_inputs(q=q,r=r,u=u,v=v)
        result=self._structure_call('qr_edit_'+category+('_vector' if u.ndim==1 else '_matrix'),
                                    'qr_update',**arrays)
        return result['qnew'],result['rnew']

    def qr_insert(self,q,r,u,k,which='row'):
        """Insert a row/column or block at zero-based k, preserving the native full/thin convention."""
        q=self._structure_array(q,'q',(2,));r=self._structure_array(r,'r',(2,))
        u=self._structure_array(u,'u',(1,2));k=self._factor_index(k,'k')
        if not isinstance(which,str) or which not in ('row','col'):raise ValueError("which must be 'row' or 'col'")
        m,h=q.shape;n=r.shape[1];axis=m if which=='row' else n
        if not 0<=k<=axis:raise ValueError('k is outside the insertion axis')
        count=1 if u.ndim==1 else u.shape[0 if which=='row' else 1]
        mnew=m+count if which=='row' else m;nnew=n+count if which=='col' else n
        hnew=mnew if h==m else min(mnew,nnew)
        category,arrays=self._factor_inputs(q=q,r=r,u=u)
        result=self._structure_call('qr_edit_'+category+('_vector' if u.ndim==1 else '_matrix'),
                                    'qr_insert',**arrays,k=k+1,which=which,
                                    mnew=mnew,hnew=hnew,nnew=nnew)
        return result['qnew'],result['rnew']

    def qr_delete(self,q,r,k,p=1,which='row'):
        """Delete p consecutive rows/columns at zero-based k; None uses native default count one."""
        q=self._structure_array(q,'q',(2,));r=self._structure_array(r,'r',(2,))
        k=self._factor_index(k,'k');count=1 if p is None else self._factor_index(p,'p')
        if not isinstance(which,str) or which not in ('row','col'):raise ValueError("which must be 'row' or 'col'")
        m,h=q.shape;n=r.shape[1];axis=m if which=='row' else n
        if k<0 or k>=axis or count<1 or count>axis-k:raise ValueError('deletion range is outside the selected axis')
        mnew=m-count if which=='row' else m;nnew=n-count if which=='col' else n
        hnew=mnew if h==m else min(mnew,nnew)
        category,arrays=self._factor_inputs(q=q,r=r)
        result=self._structure_call('qr_edit_'+category+'_vector','qr_delete',**arrays,k=k+1,p=p,
                                    which=which,mnew=mnew,hnew=hnew,nnew=nnew)
        return result['qnew'],result['rnew']
