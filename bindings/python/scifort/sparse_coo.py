# SPDX-License-Identifier: MIT
"""Positive-rank owned COO arrays; packing and index conversion stay in Python."""
import operator
from contextlib import ExitStack
import numpy as np
from .sparse import Sparse,SparseMatrix,_checked,_indices,_owner

COO_GROUPS=('sparse_coo','sparse_coo_nd','sparse_coo_nd_complex','sparse_coo_nd_ops',
 'sparse_coo_nd_complex_ops','sparse_coo_nd_index','sparse_coo_nd_edit','sparse_coo_nd_filter','sparse_coo_fields')


def _coordinates(points):
    a=np.asarray(points)
    if a.ndim!=2:raise ValueError('coordinates must have shape (ndim,npoints)')
    return _indices(a.ravel()).reshape(a.shape)


def _mask(values):
    a=np.asarray(values)
    if a.dtype.kind!='b':raise TypeError('masks must contain boolean values')
    return a.ravel(order='C').astype(np.intc)


class SparseND(SparseMatrix):
    @property
    def shape(self):return tuple(int(v) for v in self._field('shape'))
    @property
    def ndim(self):return len(self.shape)
    def _raw(self):return self._groups['sparse_'+self._label]
    @property
    def valid(self):
        if self.closed:return False
        group='sparse_coo_record' if self._label=='coo_nd_complex' else 'sparse_coo_nd'
        return bool(_checked(getattr(self._groups[group],'valid_'+self._label)(self._handle))['values_out'])
    def _call(self,suffix,*args,group=None,**kwargs):
        return getattr(self._groups[group or 'sparse_'+self._label],self._label+'_'+suffix)(self._handle,*args,**kwargs)
    def _new(self,suffix,*args,label=None,group=None,**kwargs):
        return Sparse(self._groups)._owned(self._label+'_'+suffix,label or self._label,
            self._handle,*args,group=group or 'sparse_'+self._label,**kwargs)
    def _ops(self):return 'sparse_'+self._label+'_ops'
    def _real(self):
        if self._label!='coo_nd':raise TypeError('this native operation requires real COO-ND storage')
    @property
    def is_canonical(self):return bool(_checked(self._call('is_canonical'))['values_out'])
    def sum_duplicates(self):_checked(self._call('sum_duplicates'));return self
    def eliminate_zeros(self):_checked(self._call('eliminate_zeros'));return self
    def get(self,coordinates):return _checked(self._call('get',_indices(coordinates)))['values_out']
    def toarray(self,*,order='C',max_elements=None):
        total=1
        for n in self.shape:total*=n
        if max_elements is None:limit=10000000
        else:
            if isinstance(max_elements,(bool,np.bool_)):raise TypeError('allocation limit must be an integer')
            limit=operator.index(max_elements)
            if not 0<=limit<=np.iinfo(np.int64).max:raise ValueError('allocation limit must be a nonnegative int64')
        if total>limit:raise ValueError('dense allocation limit exceeded')
        flat=_checked(self._call('to_dense_flat',order=order,max_elements=max_elements,
            n_values_out1=total))['values_out']
        return flat.reshape(self.shape,order=order)
    def reshape(self,shape,*,order=None):return self._new('reshape',shape,order=order)
    def transpose(self,axes=None):return self._new('transpose',axes=None if axes is None else _indices(axes))
    def conjugate(self):return self.copy() if self._label=='coo_nd' else self._new('conjugate')
    def hermitian(self):
        if self._label=='coo_nd':
            if self.ndim!=2:raise ValueError('Hermitian transpose requires rank two')
            return self.transpose()
        return self._new('hermitian')
    def as_complex(self):
        if self._label=='coo_nd_complex':return self.copy()
        return Sparse(self._groups)._owned('coo_nd_complex_from_real','coo_nd_complex',self._handle,group='sparse_coo_nd_complex')
    def as_real(self):
        return self.copy() if self._label=='coo_nd' else self._new('to_real',label='coo_nd')
    def tocsr(self):
        if self._label=='coo_nd_complex':
            return Sparse(self._groups)._owned('csr_complex_from_coo_nd','csr_complex',self._handle)
        with self._new('to_coo',label='coo') as coo:return coo.tocsr()
    def tocsc(self):
        with self.tocsr() as csr:return csr.tocsc()
    def tocoo_nd(self):return self.copy()
    def sum(self,axis=None,*,keepdims=None):
        if axis is None and not keepdims:
            return _checked(self._call('sum_all',group=self._ops()))['values_out']
        axes=list(range(self.ndim)) if axis is None else [axis] if np.isscalar(axis) else axis
        axes=_indices(axes)
        if not keepdims and np.array_equal(np.sort(axes),np.arange(1,self.ndim+1)):
            return _checked(self._call('sum_all',group=self._ops()))['values_out']
        return self._new('sum_axes',axes,keepdims=keepdims,group=self._ops())
    def broadcast_to(self,shape,*,max_nnz=None):return self._new('broadcast_to',shape,max_nnz=max_nnz,group=self._ops())
    def _pair(self,suffix,other,**kwargs):
        if other is self:
            with other.copy() as q:return self._new(suffix,q._handle,group=self._ops(),**kwargs)
        return self._new(suffix,other._handle,group=self._ops(),**kwargs)
    def add(self,other,*,max_nnz=None):return self._pair('add',other,max_nnz=max_nnz)
    def multiply(self,other,*,max_nnz=None):return self._pair('multiply',other,max_nnz=max_nnz)
    def tensordot(self,other,axes_a,axes_b,*,max_nnz=None):
        return self._pair('tensordot',other,axes_a=_indices(axes_a),axes_b=_indices(axes_b),max_nnz=max_nnz)
    def vdot(self,other):
        if self._label!='coo_nd_complex':raise TypeError('native vdot requires complex COO-ND storage')
        if self is other:
            with other.copy() as q:return self.vdot(q)
        return _checked(self._call('vdot',other._handle,group=self._ops()))['values_out']
    def select(self,selectors,*,keepdims=None,max_nnz=None):
        self._real();selectors=list(selectors)
        if len(selectors)!=self.ndim:raise ValueError('one selector is required per source axis')
        raw=self._groups['sparse_coo_nd_index']
        with ExitStack() as stack:
            handles=[]
            for selection,extent in zip(selectors,self.shape):
                h=_owner(self._groups,'coo_selector');stack.callback(h.close);handles.append(h)
                if selection is None:r=raw.coo_nd_all(destination=h)
                elif isinstance(selection,slice):
                    first,stop,step=selection.indices(extent);n=len(range(first,stop,step))
                    r=(raw.coo_nd_slice(first+1,first+(n-1)*step+1,step,destination=h)
                       if n else raw.coo_nd_indices(np.empty(0,dtype=np.intc),destination=h))
                elif np.isscalar(selection):r=raw.coo_nd_at(operator.index(selection)+1,destination=h)
                else:r=raw.coo_nd_indices(_indices(selection),destination=h)
                _checked(r)
            return self._new('select',handles,group='sparse_coo_nd_index',keepdims=keepdims,max_nnz=max_nnz)
    def gather(self,points,*,max_nnz=None):
        self._real();return self._new('gather',_coordinates(points),group='sparse_coo_nd_index',max_nnz=max_nnz)
    def mask_select(self,mask,*,max_nnz=None):
        self._real();return self._new('mask_select',_mask(mask),group='sparse_coo_nd_edit',max_nnz=max_nnz)
    def mask_axis(self,axis,mask,*,max_nnz=None):
        self._real();return self._new('mask_axis',operator.index(axis)+1,_mask(mask),group='sparse_coo_nd_edit',max_nnz=max_nnz)
    def _edit(self,suffix,*args,**kwargs):
        self._real();_checked(self._call(suffix,*args,group='sparse_coo_nd_edit',**kwargs));return self
    def scatter(self,points,values,**controls):return self._edit('scatter',_coordinates(points),values,**controls)
    def mask_assign(self,mask,value,**controls):return self._edit('mask_assign',_mask(mask),value,**controls)
    def compare(self,op,threshold,*,max_nnz=None):
        self._real();return self._new('compare_scalar',op,threshold,group='sparse_coo_nd_filter',max_nnz=max_nnz)
    def count_nonzero(self):
        self._real();return int(_checked(self._call('count_nonzero',group='sparse_coo_nd_filter'))['values_out'])
    def filter_sparse(self,mask,*,complement=None,max_nnz=None):
        self._real();return self._new('filter_sparse',mask._handle,group='sparse_coo_nd_filter',complement=complement,max_nnz=max_nnz)
    def filter_points(self,points,*,complement=None,max_nnz=None):
        self._real();return self._new('filter_points',_coordinates(points),group='sparse_coo_nd_filter',complement=complement,max_nnz=max_nnz)
    def filter_value(self,op,threshold,*,max_nnz=None):
        self._real();return self._new('filter_value',op,threshold,group='sparse_coo_nd_filter',max_nnz=max_nnz)
    def to_scipy(self):
        from scipy import sparse
        return sparse.coo_array((self.data,tuple(self.coords)),shape=self.shape)


class SparseArrays:
    def __init__(self,matrices):self._matrices=matrices
    def from_matrix(self,matrix):
        if matrix._label in ('coo_nd','coo_nd_complex'):return matrix.copy()
        if 'complex' in matrix._label:
            with matrix.tocsr() as csr:return csr.tocoo_nd()
        if matrix._label=='coo':
            return self._matrices._owned('coo_nd_from_coo','coo_nd',matrix._handle,group='sparse_coo_nd')
        if matrix._label=='csc':
            with self._matrices._owned('coo_from_csc','coo',matrix._handle) as coo:return self.from_matrix(coo)
        with matrix.tocsr() as csr:
            with self._matrices._owned('coo_from_csr','coo',csr._handle) as coo:return self.from_matrix(coo)
    def from_triplets(self,shape,coordinates,values):
        complex_=np.iscomplexobj(values);label='coo_nd_complex' if complex_ else 'coo_nd'
        values=np.asarray(values,dtype=np.complex128 if complex_ else np.float64)
        return self._matrices._owned(label+'_from_triplets',label,shape,_coordinates(coordinates),values,group='sparse_'+label)
    def from_dense(self,values):
        a=np.asarray(values,dtype=np.complex128 if np.iscomplexobj(values) else np.float64)
        if a.ndim==0:raise ValueError('native sparse arrays require positive rank')
        label='coo_nd_complex' if np.iscomplexobj(a) else 'coo_nd'
        return self._matrices._owned(label+'_from_dense_flat',label,a.shape,a.ravel(order='F'),order='F',group='sparse_'+label)
