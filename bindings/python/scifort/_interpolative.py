# SPDX-License-Identifier: MIT
"""Dense native interpolative decomposition, reconstruction and thin SVD layouts."""
import numpy as np


INTERPOLATIVE_GROUPS=tuple(prefix+t for prefix in
    ('id_fixed_','id_random_','id_svd_','id_svd_random_','id_adaptive_')
    for t in ('real','complex'))


class Interpolative:
    """Choose native algorithms and sizes above generated C/Python calls."""

    def _id_options(self,rand,seed,oversampling):
        rand=self._map_bool(rand,'rand')
        if not rand and (seed is not None or oversampling is not None):
            raise ValueError('seed and oversampling require rand=True')
        options={}
        if rand:
            options['seed']=None if seed is None else self._factor_index(seed,'seed')
            options['oversampling']=None if oversampling is None else self._factor_index(oversampling,'oversampling')
        return rand,options

    def _id_target(self,value,shape):
        if isinstance(value,(bool,np.bool_)):raise TypeError('eps_or_k must be an integer rank or real tolerance')
        if isinstance(value,(int,np.integer)):
            k=int(value)
            if not 0<=k<=min(shape):raise ValueError('rank must be in 0..min(a.shape)')
            return True,k
        if isinstance(value,(float,np.floating)):return False,float(value)
        raise TypeError('eps_or_k must be an integer rank or real tolerance')

    @staticmethod
    def _id_indices(indices,n):
        indices=np.asarray(indices)
        if indices.ndim!=1 or indices.dtype.kind not in 'iu':raise TypeError('idx must be an integer vector')
        if indices.size!=n or np.any(indices<0) or np.any(indices>=n):
            raise ValueError('idx must contain zero-based column indices within the matrix order')
        return indices.astype(np.int64)+1

    def interp_decomp(self,a,eps_or_k,rand=True,*,seed=None,oversampling=None):
        """Return (idx,proj) for integer rank or (k,idx,proj) for Frobenius tolerance.

        Indices are zero-based. seed/oversampling are SciFort extension options;
        randomized native streams and Frobenius stopping differ from SciPy.
        """
        a=self._structure_array(a,'a',(2,));m,n=a.shape
        fixed,target=self._id_target(eps_or_k,a.shape)
        rand,options=self._id_options(rand,seed,oversampling)
        category,arrays=self._factor_inputs(a=a)
        if fixed:
            group=('id_random_' if rand else 'id_fixed_')+category
            method='randomized_interp_decomp' if rand else 'interp_decomp'
            result=self._structure_call(group,method,**arrays,k=target,tail=n-target,**options)
            return result['idx'].astype(np.intp)-1,result['proj']
        method=('randomized_' if rand else '')+'interp_decomp_tol'
        result=self._structure_call('id_adaptive_'+category,method,**arrays,eps=target,cap=min(m,n),**options)
        k=result['k']
        return k,result['idx'].astype(np.intp)-1,result['proj'][:k,:n-k].copy(order='F')

    def interpolative_svd(self,a,eps_or_k,rand=True,*,seed=None,oversampling=None):
        """Return native (U,s,V), with right vectors V rather than Vh.

        Floating targets select relative Frobenius tolerance. seed/oversampling
        are SciFort extension options; integer targets request a fixed rank.
        """
        a=self._structure_array(a,'a',(2,));fixed,target=self._id_target(eps_or_k,a.shape)
        rand,options=self._id_options(rand,seed,oversampling)
        category,arrays=self._factor_inputs(a=a)
        if fixed:
            group='id_svd_'+('random_' if rand else '')+category
            method=('randomized_' if rand else '')+'interpolative_svd'
            result=self._structure_call(group,method,**arrays,k=target,**options)
            return result['u'],result['s'],result['v']
        method=('randomized_' if rand else '')+'interpolative_svd_tol'
        result=self._structure_call('id_adaptive_'+category,method,**arrays,eps=target,cap=min(a.shape),**options)
        k=result['k']
        return result['u'][:,:k].copy(order='F'),result['s'][:k].copy(),result['v'][:,:k].copy(order='F')

    def reconstruct_skel_matrix(self,a,k,idx):
        """Select original columns using the first k zero-based permutation entries."""
        a=self._structure_array(a,'a',(2,));k=self._factor_index(k,'k')
        idx=self._id_indices(idx,a.shape[1]);category,arrays=self._factor_inputs(a=a)
        return self._structure_call('id_fixed_'+category,'reconstruct_skel_matrix',**arrays,k=k,idx=idx)['b']

    def reconstruct_interp_matrix(self,idx,proj):
        """Build the k-by-n interpolation matrix in original column order."""
        proj=self._structure_array(proj,'proj',(2,));indices=np.asarray(idx)
        idx=self._id_indices(indices,indices.size);category,arrays=self._factor_inputs(proj=proj)
        return self._structure_call('id_fixed_'+category,'reconstruct_interp_matrix',idx=idx,**arrays)['p']

    def reconstruct_matrix_from_id(self,b,idx,proj):
        """Reconstruct the native approximation from skeleton columns and weights."""
        b=self._structure_array(b,'b',(2,));proj=self._structure_array(proj,'proj',(2,))
        indices=np.asarray(idx);idx=self._id_indices(indices,indices.size)
        category,arrays=self._factor_inputs(b=b,proj=proj)
        return self._structure_call('id_fixed_'+category,'reconstruct_matrix_from_id',idx=idx,**arrays)['a']

    def id_to_svd(self,b,idx,proj):
        """Return native (U,s,V) without first reconstructing the complete matrix."""
        b=self._structure_array(b,'b',(2,));proj=self._structure_array(proj,'proj',(2,))
        indices=np.asarray(idx);idx=self._id_indices(indices,indices.size)
        category,arrays=self._factor_inputs(b=b,proj=proj)
        result=self._structure_call('id_fixed_'+category,'id_to_svd',idx=idx,**arrays)
        return result['u'],result['s'],result['v']
