# SPDX-License-Identifier: MIT
"""Boolean backgrounds, editable matrices and grid operators over generated adapters."""
import operator
from contextlib import ExitStack
import numpy as np
from .sparse import Sparse,SparseMatrix,_checked,_capacity,_owner,_indices
from .sparse_coo import _coordinates

STORAGE_GROUPS=('sparse_coo_nd_bool','sparse_coo_nd_bool_reduce','sparse_dok_lil',
 'sparse_constructors','sparse_laplacian_nd','sparse_storage_fields')


def _dense_limit(shape,limit):
    total=1
    for n in shape:total*=n
    if limit is None:limit=10000000
    if isinstance(limit,(bool,np.bool_)):raise TypeError('allocation limit must be an integer')
    limit=operator.index(limit)
    if not 0<=limit<=np.iinfo(np.int64).max or total>limit:raise ValueError('dense allocation limit exceeded')
    return total


class _StorageOwner:
    def __init__(self,groups,label,handle):self._groups,self._label,self._handle=groups,label,handle
    @property
    def closed(self):return self._handle.closed
    def close(self):self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('native owner is closed')
        return self
    def __exit__(self,*args):self.close()
    def __copy__(self):raise TypeError('use the explicit copy method')
    def __deepcopy__(self,memo):return self.__copy__()
    def __reduce_ex__(self,protocol):raise TypeError('native owners cannot be pickled')
    def _field(self,name):
        return _capacity(self._groups['sparse_storage_fields'],self._label+'_'+name,self._handle)['values']
    def _copy_fields(self,fields):
        return Sparse(self._groups)._from_native_fields(self._label,{n:self._field(n) for n in fields})


class SparseMask(_StorageOwner):
    @property
    def shape(self):return tuple(int(v) for v in self._field('shape'))
    @property
    def coords(self):return self._field('coords')-1
    def copy(self):return self._copy_fields(('shape','coords','default_value'))
    @property
    def default_value(self):return bool(self._field('default_value'))
    @property
    def valid(self):
        return False if self.closed else bool(_checked(self._groups['sparse_coo_nd_bool'].valid_coo_nd_bool_mask(self._handle))['values_out'])
    @property
    def nexceptions(self):return self.coords.shape[1]
    def toarray(self,*,max_elements=None):
        shape=self.shape;_dense_limit(shape,max_elements)
        a=np.full(shape,self.default_value,dtype=bool);a[tuple(self.coords)]=not self.default_value
        return a
    def _call(self,suffix,*args,reduce=False,**kwargs):
        group='sparse_coo_nd_bool_reduce' if reduce else 'sparse_coo_nd_bool'
        return getattr(self._groups[group],'coo_nd_bool_'+suffix)(self._handle,*args,**kwargs)
    def _new(self,suffix,*args,reduce=False,label='bool_mask',**kwargs):
        group='sparse_coo_nd_bool_reduce' if reduce else 'sparse_coo_nd_bool'
        return Sparse(self._groups)._owned('coo_nd_bool_'+suffix,label,self._handle,*args,group=group,**kwargs)
    def get(self,point):return bool(_checked(self._call('get',_indices(point)))['values_out'])
    def count_true(self):return int(_checked(self._call('count_true'))['values_out'])
    def invert(self):return self._new('not')
    def _binary(self,operation,other,*,broadcast=True,max_exceptions=None):
        if self is other:
            with other.copy() as q:return self._binary(operation,q,broadcast=broadcast,max_exceptions=max_exceptions)
        return self._new(operation+('_broadcast' if broadcast else ''),other._handle,reduce=broadcast,max_exceptions=max_exceptions)
    def logical_and(self,other,**kwargs):return self._binary('and',other,**kwargs)
    def logical_or(self,other,**kwargs):return self._binary('or',other,**kwargs)
    def logical_xor(self,other,**kwargs):return self._binary('xor',other,**kwargs)
    def difference(self,other,**kwargs):return self._binary('difference',other,**kwargs)
    def broadcast_to(self,shape,*,max_exceptions=None):return self._new('broadcast_to',shape,reduce=True,max_exceptions=max_exceptions)
    def count_axis(self,axis,*,keepdims=None,max_exceptions=None):
        return self._new('count_axis',operator.index(axis)+1,reduce=True,label='bool_count',keepdims=keepdims,max_exceptions=max_exceptions)
    def any(self,axis=None,*,keepdims=None,max_exceptions=None):
        if axis is None:return bool(_checked(self._call('any',reduce=True))['values_out'])
        return self._new('any_axis',operator.index(axis)+1,reduce=True,keepdims=keepdims,max_exceptions=max_exceptions)
    def all(self,axis=None,*,keepdims=None,max_exceptions=None):
        if axis is None:return bool(_checked(self._call('all',reduce=True))['values_out'])
        return self._new('all_axis',operator.index(axis)+1,reduce=True,keepdims=keepdims,max_exceptions=max_exceptions)
    def tocoo_nd(self,*,max_nnz=None):return self._new('to_coo',label='coo_nd',max_nnz=max_nnz)
    def filter(self,array,*,max_nnz=None):
        return Sparse(self._groups)._owned('coo_nd_bool_filter','coo_nd',array._handle,self._handle,
            group='sparse_coo_nd_bool',max_nnz=max_nnz)


class SparseCounts(_StorageOwner):
    @property
    def shape(self):return tuple(int(v) for v in self._field('shape'))
    @property
    def coords(self):return self._field('coords')-1
    def copy(self):return self._copy_fields(('shape','coords','values','default_count'))
    @property
    def values(self):return self._field('values')
    @property
    def default_count(self):return int(self._field('default_count'))
    @property
    def valid(self):
        return False if self.closed else bool(_checked(self._groups['sparse_coo_nd_bool_reduce'].valid_coo_nd_bool_count_array(self._handle))['values_out'])
    def get(self,point):return int(_checked(self._groups['sparse_coo_nd_bool_reduce'].coo_nd_bool_count_get(self._handle,_indices(point)))['values_out'])
    def toarray(self,*,max_elements=None):
        shape=self.shape;_dense_limit(shape,max_elements)
        a=np.full(shape,self.default_count,dtype=np.int64);a[tuple(self.coords)]=self.values
        return a


class BooleanMasks:
    def __init__(self,matrices):self._matrices=matrices
    def from_points(self,shape,points,*,default_value=None,max_exceptions=None):
        return self._matrices._owned('coo_nd_bool_from_points','bool_mask',shape,_coordinates(points),
            group='sparse_coo_nd_bool',default_value=default_value,max_exceptions=max_exceptions)
    def from_sparse(self,array,*,complement=None,max_exceptions=None):
        return self._matrices._owned('coo_nd_bool_from_coo','bool_mask',array._handle,
            group='sparse_coo_nd_bool',complement=complement,max_exceptions=max_exceptions)
    def compare(self,array,op,threshold,*,max_exceptions=None):
        return self._matrices._owned('coo_nd_bool_compare_scalar','bool_mask',array._handle,op,threshold,
            group='sparse_coo_nd_bool',max_exceptions=max_exceptions)


class EditableSparseMatrix(SparseMatrix):
    def _raw(self):return self._groups['sparse_dok_lil']
    @property
    def valid(self):return False if self.closed else bool(_checked(getattr(self._raw(),'valid_'+self._label)(self._handle))['values_out'])
    @property
    def nnz(self):return int(_checked(getattr(self._raw(),self._label+'_nnz')(self._handle))['values_out'])
    def _new(self,suffix,label=None,*args,**kwargs):
        return Sparse(self._groups)._owned(self._label+'_'+suffix,label or self._label,self._handle,
            *args,group='sparse_dok_lil',**kwargs)
    def _edit(self,suffix,*args):_checked(getattr(self._raw(),self._label+'_'+suffix)(self._handle,*args));return self
    def get(self,row,column):return _checked(getattr(self._raw(),self._label+'_get')(self._handle,row+1,column+1))['values_out']
    def set(self,row,column,value):return self._edit('set',row+1,column+1,value)
    def add_at(self,row,column,value):return self._edit('add',row+1,column+1,value)
    def delete(self,row,column):return self._edit('delete',row+1,column+1)
    def clear(self):return self._edit('clear')
    def eliminate_zeros(self):return self._edit('eliminate_zeros')
    def tocsr(self):return self._new('to_csr','csr')
    def tocsc(self):return self._new('to_csc','csc')
    def tocoo(self):return self._new('to_coo','coo')
    def to_scipy(self):
        with self.tocsr() as matrix:return matrix.to_scipy().asformat(self._label)
    def copy(self):
        with self.tocoo() as coo:return Sparse(self._groups)._owned(self._label+'_from_coo',self._label,coo._handle,group='sparse_dok_lil')
    def transpose(self):return self._new('transpose')
    def todok(self):
        return self.copy() if self._label=='dok' else Sparse(self._groups)._owned('dok_from_lil','dok',self._handle,group='sparse_dok_lil')
    def tolil(self):
        return self.copy() if self._label=='lil' else Sparse(self._groups)._owned('lil_from_dok','lil',self._handle,group='sparse_dok_lil')


class GridLaplacian(_StorageOwner):
    def _raw(self):return self._groups['sparse_laplacian_nd']
    def _info(self):return _capacity(self._raw(),'laplacian_nd_shape',self._handle)
    @property
    def grid_shape(self):return tuple(int(v) for v in self._info()['grid_shape'])
    @property
    def shape(self):
        n=int(self._info()['size_total']);return n,n
    @property
    def valid(self):return False if self.closed else bool(_checked(self._raw().valid_laplacian_nd(self._handle))['values_out'])
    def dot(self,x):
        if np.iscomplexobj(x):raise TypeError('native grid Laplacian accepts real vectors or matrices')
        x=np.asarray(x,dtype=float)
        if x.ndim not in (1,2):raise ValueError('expected a vector or matrix')
        name='laplacian_nd_matvec' if x.ndim==1 else 'laplacian_nd_matmat'
        dims=dict(n_y1=self.shape[0])
        if x.ndim==2:dims['n_y2']=x.shape[1]
        return _checked(getattr(self._raw(),name)(self._handle,x,**dims))['y']
    def tocsr(self):return Sparse(self._groups)._owned('laplacian_nd_tocsr','csr',self._handle,group='sparse_laplacian_nd')
    def eigenvalues(self,m=None):return _capacity(self._raw(),'laplacian_nd_eigenvalues',self._handle,m=m)['eigenvalues']
    def eigenvectors(self,m=None):return _capacity(self._raw(),'laplacian_nd_eigenvectors',self._handle,m=m)['eigenvectors']


def diags_array(matrices,diagonals,offsets,shape=None):
    with ExitStack() as stack:
        handles=[]
        for values in diagonals:
            h=_owner(matrices._groups,'diagonal');stack.callback(h.close);handles.append(h)
            _checked(matrices._groups['sparse_storage_fields'].diagonal_from_fields(values,destination=h))
        opts=dict(n_rows=shape[0],n_cols=shape[1]) if shape is not None else {}
        return matrices._owned('csr_diags_array','csr',handles,offsets,group='sparse_constructors',**opts)
