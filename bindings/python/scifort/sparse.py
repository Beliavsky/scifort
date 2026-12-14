# SPDX-License-Identifier: MIT
"""Owned sparse formats over generated native adapters; Python indices are zero-based."""
import numpy as np
import operator
from contextlib import ExitStack

SPARSE_GROUPS=('sparse_ownership','sparse_core','sparse_complex','sparse_coo_record','sparse_fields')


def _checked(result):
    if result.status:raise ValueError('native sparse call failed: status '+str(result.status))
    return result.outputs


def _capacity(raw,name,*args,**kwargs):
    result=getattr(raw,name)(*args,**kwargs)
    if result.status==9:
        sizes={n.replace('used_','n_',1):int(v) for n,v in result.outputs.items() if n.startswith('used_')}
        if sizes:result=getattr(raw,name)(*args,**kwargs,**sizes)
    return _checked(result)


def _owner(groups,label):
    return _checked(getattr(groups['sparse_ownership'],label+'_create')())['handle']


class SparseMatrix:
    """Independent copied native sparse value; integer indices use Python's zero base.

    C and native Fortran retain one-based offsets/indices. All exposed arrays are
    copies. Numeric storage is binary64 or complex128. Use close/context management.
    """
    def __init__(self,groups,label,handle):
        self._groups,self._label,self._handle=groups,label,handle

    @property
    def closed(self):return self._handle.closed
    def close(self):self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('sparse matrix is closed')
        return self
    def __exit__(self,*args):self.close()
    def __copy__(self):raise TypeError('use the explicit sparse copy method')
    def __deepcopy__(self,memo):return self.__copy__()
    def __reduce_ex__(self,protocol):raise TypeError('native sparse owners cannot be pickled')

    def _field(self,name):
        with self._handle._lock:
            group=('sparse_storage_fields' if self._label in ('bool_mask','bool_count','diagonal','dok','lil')
                   else 'sparse_coo_fields' if self._label in ('coo','coo_nd') else 'sparse_fields')
            return _capacity(self._groups[group],self._label+'_'+name,self._handle)['values']

    @property
    def format(self):return self._label.split('_complex')[0]
    @property
    def dtype(self):return np.dtype(np.complex128 if 'complex' in self._label else np.float64)
    @property
    def shape(self):
        with self._handle._lock:
            if self._label=='coo_nd_complex':return tuple(int(v) for v in self._field('shape'))
            return int(self._field('n_rows')),int(self._field('n_cols'))
    @property
    def valid(self):
        if self.closed:return False
        module='sparse_coo' if self._label=='coo' else 'sparse_coo_record' if self._label=='coo_nd_complex' else 'sparse_complex' if 'complex' in self._label else 'sparse_core'
        return bool(_checked(getattr(self._groups[module],'valid_'+self._label)(self._handle))['values_out'])
    @property
    def data(self):
        value=self._field('data')
        return np.moveaxis(value,2,0).copy() if self._label=='bsr' else value
    @property
    def indices(self):return self._field('indices')-1
    @property
    def indptr(self):return self._field('indptr')-1
    @property
    def offsets(self):return self._field('offsets')
    @property
    def coords(self):return self._field('coords')-1
    @property
    def row(self):return self._field('row')-1
    @property
    def col(self):return self._field('col')-1
    @property
    def blocksize(self):return int(self._field('block_rows')),int(self._field('block_cols'))
    @property
    def nnz(self):
        if self._label=='dia':
            m,n=self.shape
            return sum(max(0,min(m,n-int(k))-max(1,1-int(k))+1) for k in self.offsets)
        return int(self.data.size)

    def _raw(self):return self._groups['sparse_coo' if self._label=='coo' else 'sparse_complex' if 'complex' in self._label else 'sparse_core']

    def _owned(self,name,label=None,*args,**kwargs):
        if name.startswith('csr_') and not name.startswith('csr_complex') and self._label!='csr':
            raise ValueError('this native operation requires real CSR storage')
        return Sparse(self._groups)._owned(name,label or self._label,self._handle,*args,**kwargs)

    def copy(self):
        fields={name:self._field(name) for name in _FIELDS[self._label]}
        return Sparse(self._groups)._from_native_fields(self._label,fields)

    def toarray(self,*,max_elements=None):
        if self._label=='coo_nd_complex':
            with self.tocsr() as csr:return csr.toarray(max_elements=max_elements)
        rows,columns=self.shape;kwargs=dict(n_values_out1=rows,n_values_out2=columns)
        if max_elements is not None:
            if isinstance(max_elements,(bool,np.bool_)):raise TypeError('allocation limit must be an integer')
            max_elements=operator.index(max_elements)
            if not 0<=max_elements<=np.iinfo(np.int64).max:
                raise ValueError('allocation limit must be a nonnegative signed int64')
            if rows*columns>max_elements:raise ValueError('dense allocation limit exceeded')
        if 'complex' in self._label:kwargs['max_elements']=max_elements
        return _checked(getattr(self._raw(),self._label+'_to_dense')(self._handle,**kwargs))['values_out']

    def tocsr(self):
        if self._label in ('csr','csr_complex'):return self.copy()
        if self._label=='coo_nd_complex':return self._owned('csr_complex_from_coo_nd','csr_complex')
        if self._label=='coo':return self._owned('coo_to_csr','csr')
        return self._owned({'csc':'csc_to_csr','dia':'dia_to_csr','bsr':'bsr_to_csr',
                            'csc_complex':'csc_complex_to_csr'}[self._label],
                           'csr_complex' if 'complex' in self._label else 'csr')

    def tocsc(self):
        if self._label in ('csc','csc_complex'):return self.copy()
        if self._label=='coo':return self._owned('coo_to_csc','csc')
        with self.tocsr() as csr:
            return csr._owned('csr_complex_to_csc' if 'complex' in csr._label else 'csr_to_csc',
                              'csc_complex' if 'complex' in csr._label else 'csc')

    def todia(self):
        if self._label=='dia':return self.copy()
        with self.tocsr() as csr:return csr._owned('csr_to_dia','dia')

    def tobsr(self,blocksize=(1,1)):
        with self.tocsr() as csr:
            return csr._owned('csr_to_bsr','bsr',block_rows=blocksize[0],block_cols=blocksize[1])

    def tocoo_nd(self):
        if self._label=='coo_nd_complex':return self.copy()
        if self._label!='csr_complex':
            if 'sparse_coo_nd' in self._groups:return Sparse(self._groups).nd.from_matrix(self)
            raise ValueError('native COO-ND conversion requires complex CSR')
        return self._owned('csr_complex_to_coo_nd','coo_nd_complex')

    def transpose(self):
        if self._label in ('dia','bsr','coo_nd_complex'):
            with self.tocsr() as csr,csr.transpose() as transposed:
                if self._label=='dia':return transposed.todia()
                if self._label=='bsr':return transposed.tobsr(self.blocksize[::-1])
                return transposed.tocoo_nd()
        return self._owned(self._label+'_transpose')
    @property
    def T(self):return self.transpose()
    def conjugate(self):
        if 'complex' not in self._label:return self.copy()
        if self._label=='csr_complex':return self._owned('csr_complex_conjugate')
        with self.tocsr() as csr,csr.conjugate() as result:
            return result.tocsc() if self._label=='csc_complex' else result.tocoo_nd()
    def hermitian(self):
        if 'complex' not in self._label:return self.transpose()
        if self._label=='coo_nd_complex':
            with self.tocsr() as csr,csr.hermitian() as result:return result.tocoo_nd()
        return self._owned(self._label+'_hermitian')

    def as_complex(self):
        if 'complex' in self._label:return self.copy()
        with self.tocsr() as csr:return csr._owned('csr_complex_from_real','csr_complex')

    def dot(self,x):
        if np.iscomplexobj(x) and 'complex' not in self._label:
            raise TypeError('use as_complex() before multiplying by complex values')
        x=np.asarray(x,dtype=self.dtype)
        if x.ndim not in (1,2) or x.ndim==2 and self._label!='csr_complex':
            raise ValueError('native dense-matrix multiplication requires complex CSR; other formats accept vectors')
        name=self._label+('_matmat' if x.ndim==2 else '_matvec')
        dims=dict(n_values_out1=self.shape[0])
        if x.ndim==2:dims['n_values_out2']=x.shape[1]
        return _checked(getattr(self._raw(),name)(self._handle,x,**dims))['values_out']

    def _binary(self,name,other,**kwargs):
        if self is other:
            with other.copy() as copy:return self._owned(name,None,copy._handle,**kwargs)
        return self._owned(name,None,other._handle,**kwargs)
    def add(self,other,*,alpha=None,beta=None):return self._binary('csr_add',other,alpha=alpha,beta=beta)
    def multiply(self,other):return self._binary('csr_elementwise_multiply',other)
    def matmul(self,other):return self._binary('csr_matmul',other)
    def scale(self,factor):return self._owned('csr_scale',None,factor)
    def reshape(self,shape):return self._owned('csr_reshape',None,*shape)
    def select(self,rows,columns):return self._owned('csr_select',None,_indices(rows),_indices(columns))
    def slice(self,rows=slice(None),columns=slice(None)):
        endpoints=[];steps=[]
        for selection,length in zip((rows,columns),self.shape):
            first,stop,step=selection.indices(length);n=len(range(first,stop,step))
            endpoints.extend((first+1,first+(n-1)*step+1) if n else (1,0))
            steps.append(step if n else 1)
        return self._owned('csr_slice',None,*endpoints,row_step=steps[0],col_step=steps[1])
    def get(self,row,column):
        group='sparse_coo' if self._label=='coo' else 'sparse_core'
        name='coo_get' if self._label=='coo' else 'csr_get'
        return _checked(getattr(self._groups[group],name)(self._handle,row+1,column+1))['values_out']
    def diagonal(self,offset=None):return _capacity(self._groups['sparse_core'],'csr_diagonal',self._handle,offset=offset)['values_out']
    def triu(self,offset=None):return self._owned('csr_triu',None,offset=offset)
    def tril(self,offset=None):return self._owned('csr_tril',None,offset=offset)
    def _mutate(self,name,*args,**kwargs):
        if self._label=='coo' and name in ('coo_sum_duplicates','coo_eliminate_zeros'):
            _checked(getattr(self._groups['sparse_coo'],name)(self._handle,*args,**kwargs));return self
        if self._label!='csr':raise ValueError('this native mutation requires real CSR storage')
        _checked(getattr(self._groups['sparse_core'],name)(self._handle,*args,**kwargs));return self
    def eliminate_zeros(self):return self._mutate('coo_eliminate_zeros' if self._label=='coo' else 'csr_eliminate_zeros')
    def sum_duplicates(self):
        if self._label!='coo':raise ValueError('this native operation requires real COO storage')
        return self._mutate('coo_sum_duplicates')
    def set(self,row,column,value):return self._mutate('csr_set',row+1,column+1,value)
    def setdiag(self,values,offset=None):return self._mutate('csr_setdiag',values,offset=offset)
    def assign_coo(self,rows,columns,values):return self._mutate('csr_assign_coo',_indices(rows),_indices(columns),values)
    def delete_entries(self,rows,columns):return self._mutate('csr_delete_entries',_indices(rows),_indices(columns))
    def delete_rows(self,rows):return self._mutate('csr_delete_rows',_indices(rows))
    def delete_columns(self,columns):return self._mutate('csr_delete_columns',_indices(columns))
    def assign(self,rows,columns,values):
        indices=(_indices(rows),_indices(columns))
        if isinstance(values,SparseMatrix):
            if values is self:
                with self.copy() as other:return self._mutate('csr_assign_sparse',*indices,other._handle)
            return self._mutate('csr_assign_sparse',*indices,values._handle)
        a=np.asarray(values)
        return self._mutate('csr_assign_scalar' if a.ndim==0 else 'csr_assign_dense',*indices,values)

    def to_scipy(self):
        from scipy import sparse
        if self._label=='coo':return sparse.coo_array((self.data,(self.row,self.col)),shape=self.shape)
        if self._label=='coo_nd_complex':return sparse.coo_array((self.data,tuple(self.coords)),shape=self.shape)
        if self.format in ('csr','csc','bsr'):
            return getattr(sparse,self.format+'_array')((self.data,self.indices,self.indptr),shape=self.shape)
        return sparse.dia_array((self.data,self.offsets),shape=self.shape)


_FIELDS={kind:('n_rows','n_cols','indptr','indices','data') for kind in ('csr','csc','csr_complex','csc_complex')}
_FIELDS.update(dia=('n_rows','n_cols','offsets','data'),
               bsr=('n_rows','n_cols','block_rows','block_cols','indptr','indices','data'),
               coo_nd_complex=('shape','coords','data'))
_FIELDS.update(coo=('n_rows','n_cols','row','col','data'),coo_nd=('shape','coords','data'))


def _indices(values):
    values=np.asarray(values)
    if values.ndim!=1 or values.dtype.kind not in 'iu':
        if values.size==0 and values.ndim==1:return np.empty(0,dtype=np.intc)
        raise TypeError('indices must be an integer vector')
    if values.size and (np.any(values<0) or np.any(values>=np.iinfo(np.intc).max)):
        raise ValueError('indices are outside the supported zero-based range')
    return values.astype(np.intc)+1


class Sparse:
    def __init__(self,groups):
        self._groups=groups
        if 'sparse_coo_nd' in groups:
            from .sparse_coo import SparseArrays
            self.nd=SparseArrays(self)
        if 'sparse_storage_fields' in groups:
            from .sparse_storage import BooleanMasks
            self.boolean=BooleanMasks(self)
        if 'graph_core' in groups:
            from .sparse_graph import Graphs
            self.graph=Graphs(groups)
        if 'sparse_iterative' in groups:
            from .sparse_solvers import SparseSolvers
            self.linalg=SparseSolvers(groups)
    def _value(self,label,handle):
        if label in ('bool_mask','bool_count','dok','lil','laplacian'):
            from .sparse_storage import SparseMask,SparseCounts,EditableSparseMatrix,GridLaplacian
            cls={'bool_mask':SparseMask,'bool_count':SparseCounts,'dok':EditableSparseMatrix,
                 'lil':EditableSparseMatrix,'laplacian':GridLaplacian}[label]
            return cls(self._groups,label,handle)
        if label.startswith('coo_nd') and 'sparse_coo_nd' in self._groups:
            from .sparse_coo import SparseND
            return SparseND(self._groups,label,handle)
        return SparseMatrix(self._groups,label,handle)
    def _owned(self,name,label,*args,group=None,**kwargs):
        handle=_owner(self._groups,label)
        module=group or ('sparse_coo' if name.startswith('coo_') else 'sparse_complex' if name.startswith(('csr_complex','csc_complex')) else 'sparse_core')
        try:_checked(getattr(self._groups[module],name)(*args,destination=handle,**kwargs))
        except BaseException:handle.close();raise
        return self._value(label,handle)

    def _from_native_fields(self,label,fields):
        h=_owner(self._groups,label)
        group=('sparse_storage_fields' if label in ('bool_mask','bool_count','diagonal')
               else 'sparse_coo_fields' if label in ('coo','coo_nd') else 'sparse_fields')
        try:_checked(getattr(self._groups[group],label+'_from_fields')(**fields,destination=h))
        except BaseException:h.close();raise
        return self._value(label,h)

    def from_dense(self,data,*,format='csr',blocksize=(1,1)):
        a=np.asarray(data,dtype=np.complex128 if np.iscomplexobj(data) else np.float64)
        if a.ndim!=2:raise ValueError('sparse matrices require rank-two dense input')
        label=format+('_complex' if np.iscomplexobj(a) else '')
        if label not in _FIELDS and label not in ('dok','lil') or label=='coo_nd_complex':raise ValueError('unsupported native sparse format')
        options=dict(block_rows=blocksize[0],block_cols=blocksize[1]) if label=='bsr' else {}
        return self._owned(label+'_from_dense',label,a,
            group='sparse_dok_lil' if label in ('dok','lil') else None,**options)

    def from_coo(self,rows,columns,values,shape,*,format='csr'):
        values=np.asarray(values,dtype=np.complex128 if np.iscomplexobj(values) else np.float64)
        label=format+('_complex' if np.iscomplexobj(values) else '')
        if label not in ('coo','csr','csc','csr_complex','csc_complex'):raise ValueError('unsupported triplet format')
        if label=='coo':return self._owned('coo_from_triplets',label,*shape,_indices(rows),_indices(columns),values)
        return self._owned(label+'_from_coo',label,*shape,_indices(rows),_indices(columns),values)

    def from_scipy(self,a):
        label=a.format+('_complex' if np.iscomplexobj(a.data) else '')
        if label not in _FIELDS and a.format!='coo':raise ValueError('unsupported native sparse format')
        fields=dict(n_rows=a.shape[0],n_cols=a.shape[1],data=np.asarray(a.data,dtype=np.complex128 if 'complex' in label else np.float64))
        if a.format in ('csr','csc','bsr'):
            fields.update(indices=_indices(a.indices),indptr=_indices(a.indptr))
            if a.format=='bsr':fields.update(block_rows=a.blocksize[0],block_cols=a.blocksize[1],data=np.moveaxis(fields['data'],0,2).copy())
        elif a.format=='dia':return self._owned('dia_from_data','dia',*a.shape,a.offsets,fields['data'])
        elif a.format=='coo':
            return self.from_coo(a.row,a.col,a.data,a.shape)
        else:raise ValueError('unsupported SciPy sparse format')
        return self._from_native_fields(label,fields)

    def eye(self,rows,columns=None,offset=None):return self._owned('csr_eye','csr',rows,columns,offset=offset)
    def diags(self,shape,offsets,diag_ptr,values):return self._owned('csr_diags','csr',*shape,offsets,_indices(diag_ptr),values)
    def _blocks(self,name,blocks):return self._owned('csr_'+name,'csr',[b._handle for b in blocks])
    def hstack(self,blocks):return self._blocks('hstack',blocks)
    def vstack(self,blocks):return self._blocks('vstack',blocks)
    def block_diag(self,blocks):return self._blocks('block_diag',blocks)
    def bmat(self,blocks,*,row_sizes=None,col_sizes=None):
        grid=np.asarray(blocks,dtype=object)
        if grid.ndim==1 and grid.size==0:grid=grid.reshape(0,0)
        if grid.ndim!=2:raise ValueError('blocks must be a rectangular grid')
        with ExitStack() as stack:
            handles=[]
            for block in grid.ravel(order='F'):
                if block is None:
                    h=_owner(self._groups,'csr');stack.callback(h.close);handles.append(h)
                else:handles.append(block._handle)
            return self._owned('csr_bmat','csr',handles,blocks_shape=np.asarray(grid.shape,dtype=np.intc),
                               row_sizes=row_sizes,col_sizes=col_sizes)
    def kron(self,a,b):return a._binary('csr_kron',b)
    def kronsum(self,a,b):return a._binary('csr_kronsum',b)
    def dok(self,shape):return self._owned('dok_empty','dok',*shape,group='sparse_dok_lil')
    def lil(self,shape):return self._owned('lil_empty','lil',*shape,group='sparse_dok_lil')
    def laplacian(self,grid_shape,*,boundary_conditions=None):
        return self._owned('laplacian_nd','laplacian',grid_shape,
            boundary_conditions=boundary_conditions,group='sparse_laplacian_nd')
    def diags_array(self,diagonals,offsets,shape=None):
        from .sparse_storage import diags_array
        return diags_array(self,diagonals,offsets,shape)
    def random(self,rows,columns,density,state,*,distribution=None,data_values=None):
        return self._owned('csr_random','csr',group='sparse_constructors',state=state,
            n_rows=rows,n_cols=columns,density=density,distribution=distribution,data_values=data_values)
