# SPDX-License-Identifier: MIT
"""Native typed columnwise products and tagged block assembly conveniences."""
import numpy as np


PRODUCT_GROUPS=('block_diagonal',)+tuple(
    f'khatri_rao_{a}_{b}_{rank}' for a in ('i32','i64','r','c')
    for b in ('i32','i64','r','c') for rank in ('22','33','23','32'))


def _native_category(dtype):
    if dtype.kind=='c':return 'c'
    if dtype.kind=='f':return 'r'
    if dtype.kind=='b' or dtype.kind=='i' and dtype.itemsize<=4:return 'i32'
    return 'i64'


def _native_dtype(dtype):
    return np.dtype({'i32':np.int32,'i64':np.int64,'r':np.float64,
                     'c':np.complex128}[_native_category(dtype)])


class MatrixProducts:
    """Layouts and lifetime management around generated native product adapters."""

    def khatri_rao(self,a,b):
        """Return the native columnwise Kronecker product, with one leading batch axis."""
        a=self._structure_array(a,'a',(2,3));b=self._structure_array(b,'b',(2,3))
        if a.dtype.kind=='b':a=a.astype(np.int32)
        if b.dtype.kind=='b':b=b.astype(np.int32)
        group='khatri_rao_'+_native_category(a.dtype)+'_'+_native_category(b.dtype)+f'_{a.ndim}{b.ndim}'
        options=dict(p=a.shape[-2]*b.shape[-2])
        if max(a.ndim,b.ndim)==3:
            options['batch']=max(a.shape[0] if a.ndim==3 else 1,b.shape[0] if b.ndim==3 else 1)
        arrays=self._structure_separate(a=a,b=b)
        return self._structure_call(group,'khatri_rao',**arrays,**options)['c']

    def as_block(self,a):
        """Copy an array of rank zero through three into an owning native block handle.

        Close the result explicitly after using it with the raw block_diagonal group.
        """
        a=self._structure_array(a,'a',(0,1,2,3))
        if a.dtype.kind=='b':a=a.astype(np.int32)
        name={'r':'real','c':'complex'}.get(_native_category(a.dtype),_native_category(a.dtype))
        batches=a.shape[0] if a.ndim==3 else 1
        rows=a.shape[-2] if a.ndim>=2 else 1
        cols=a.shape[-1] if a.ndim else 1
        return self._structure_call('block_diagonal','block_'+name,values=a.ravel(order='F'),
                                     input_rank=a.ndim,batches=batches,rows=rows,cols=cols)['handle']

    def block_diag(self,*arrays,dtype=None):
        """Assemble native tagged scalar/vector/matrix blocks, including leading batches.

        dtype selects int32, int64, float64 or complex128. Native validation rejects
        incompatible batches and lossy real/complex-to-integer conversions.
        """
        arrays=[self._structure_array(a,'block',(0,1,2,3)) for a in arrays]
        if dtype is None:
            dtype=_native_dtype(np.result_type(*(a.dtype for a in arrays))) if arrays else np.dtype(np.float64)
        else:dtype=np.dtype(dtype)
        kinds={np.dtype(np.int32):(1,'i32'),np.dtype(np.int64):(2,'i64'),
               np.dtype(np.float64):(3,'real'),np.dtype(np.complex128):(4,'complex')}
        if dtype not in kinds:raise TypeError('dtype must be int32, int64, float64 or complex128')
        code,name=kinds[dtype];rank=3 if any(a.ndim==3 for a in arrays) else 2
        handles=[]
        try:
            for a in arrays:handles.append(self.as_block(a))
            shape=self._structure_call('block_diagonal','blocks_shape',handles=handles,
                                        output_kind=code,output_rank=rank)
            options=dict(rows=shape['rows'],cols=shape['cols'])
            if rank==3:options['batch']=shape['batches']
            return self._structure_call('block_diagonal',f'block_diag_{name}_{rank}',
                                         handles=handles,**options)['a']
        finally:
            for handle in handles:handle.close()
