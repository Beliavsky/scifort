# SPDX-License-Identifier: MIT
"""Owned native graphs, zero-based vertices and generated C transport."""
import operator
import numpy as np
from .sparse import _checked, _capacity, _indices
from .sparse_storage import _dense_limit

GRAPH_GROUPS=('graph_ownership','graph_core','graph_paths','graph_bipartite','graph_fields')


def _vertex(value):
    if isinstance(value,(bool,np.bool_)):raise TypeError('a vertex must be an integer')
    n=operator.index(value)
    if not 0<=n<np.iinfo(np.intc).max:raise ValueError('vertex is outside the supported zero-based range')
    return n+1


def _parents(values):
    a=np.asarray(values)
    if a.ndim!=1 or a.dtype.kind not in 'iu':
        if a.ndim==1 and not a.size:return np.empty(0,dtype=np.intc)
        raise TypeError('predecessors must be an integer vector')
    if a.size and (np.any(a < -1) or np.any(a>=np.iinfo(np.intc).max)):
        raise ValueError('predecessors must be -1 or supported zero-based vertices')
    return a.astype(np.intc)+1


def _real(values):
    if np.iscomplexobj(values) or np.ma.isMaskedArray(values):
        raise TypeError('native graphs require real, unmasked weights')
    return np.asarray(values,dtype=np.float64)


class _GraphOwner:
    def __init__(self,groups,label,handle):self._groups,self._label,self._handle=groups,label,handle
    @property
    def closed(self):return self._handle.closed
    def close(self):self._handle.close()
    def __enter__(self):
        if self.closed:raise ValueError('graph is closed')
        return self
    def __exit__(self,*args):self.close()
    def __copy__(self):raise TypeError('use the explicit copy method')
    def __deepcopy__(self,memo):return self.__copy__()
    def __reduce_ex__(self,protocol):raise TypeError('native graphs cannot be pickled')
    def _field(self,name):
        return _capacity(self._groups['graph_fields'],self._label+'_'+name,self._handle)['values']
    @property
    def shape(self):
        with self._handle._lock:
            if self._label=='csr':n=int(self._field('n'));return n,n
            return int(self._field('n_rows')),int(self._field('n_cols'))
    @property
    def indptr(self):return self._field('indptr')-1
    @property
    def indices(self):return self._field('indices')-1
    @property
    def data(self):
        return np.ones(self.indices.size,dtype=bool) if self._label=='bipartite' else self._field('data')
    @property
    def valid(self):
        if self.closed:return False
        name={'csr':'valid_csgraph','bipartite':'valid_bipartite_graph','weighted':'valid_weighted_bipartite_graph'}[self._label]
        group='graph_core' if self._label=='csr' else 'graph_bipartite'
        return bool(_checked(getattr(self._groups[group],name)(self._handle))['values_out'])
    def _fields(self):
        names=('n',) if self._label=='csr' else ('n_rows','n_cols')
        names+=('indptr','indices')+(() if self._label=='bipartite' else ('data',))
        with self._handle._lock:return {n:self._field(n) for n in names}
    def copy(self):return Graphs(self._groups)._from_fields(self._label,self._fields())
    def to_scipy(self):
        from scipy.sparse import csr_array
        fields=self._fields()
        shape=(int(fields['n']),)*2 if self._label=='csr' else (int(fields['n_rows']),int(fields['n_cols']))
        data=fields['data'] if 'data' in fields else np.ones(fields['indices'].size,dtype=bool)
        return csr_array((data,fields['indices']-1,fields['indptr']-1),shape=shape)
    def _produce(self,group,name,label,*args,output='destination',**kwargs):
        return Graphs(self._groups)._produce(group,name,label,self._handle,*args,output=output,**kwargs)


class Graph(_GraphOwner):
    """Square weighted adjacency, retaining stored zeros and parallel arcs."""
    def toarray(self,*,max_elements=None):
        with self._handle._lock:
            shape=self.shape;_dense_limit(shape,max_elements)
            return _checked(self._groups['graph_core'].csgraph_to_dense(self._handle,
                n_values_out1=shape[0],n_values_out2=shape[1]))['values_out']
    def connected_components(self,*,directed=None,connection=None):
        with self._handle._lock:
            r=_checked(self._groups['graph_core'].connected_components(self._handle,
                directed=directed,connection=connection,n_labels1=self.shape[0]))
        return int(r['n_components']),r['labels']-1
    def _order(self,name,start,**options):
        with self._handle._lock:
            n=self.shape[0]
            r=_checked(getattr(self._groups['graph_core'],name)(self._handle,_vertex(start),
                n_order1=n,n_predecessors1=n,**options))
        return r['order'][:int(r['used_order1'])]-1,r['predecessors']-1
    def breadth_first_order(self,start,*,directed=None):return self._order('breadth_first_order',start,directed=directed)
    def depth_first_order(self,start,*,directed=None):return self._order('depth_first_order',start,directed=directed)
    def breadth_first_tree(self,start,*,directed=None):
        return self._produce('graph_core','breadth_first_tree','csr',_vertex(start),directed=directed)[0]
    def depth_first_tree(self,start,*,directed=None):
        return self._produce('graph_core','depth_first_tree','csr',_vertex(start),directed=directed)[0]
    def minimum_spanning_tree(self):return self._produce('graph_core','minimum_spanning_tree','csr')[0]
    def reconstruct_path(self,predecessors,*,directed=None):
        return self._produce('graph_paths','reconstruct_path','csr',_parents(predecessors),directed=directed)[0]
    def _source_paths(self,name,source,**options):
        with self._handle._lock:
            n=self.shape[0]
            r=_checked(getattr(self._groups['graph_paths'],name)(self._handle,_vertex(source),
                n_distances1=n,n_predecessors1=n,**options))
        return r['distances'],r['predecessors']-1
    def dijkstra(self,source,*,directed=None,limit=None):
        return self._source_paths('dijkstra',source,directed=directed,limit=limit)
    def bellman_ford(self,source,*,directed=None):
        return self._source_paths('bellman_ford',source,directed=directed)
    def _matrix_paths(self,name,indices=None,**options):
        scalar=indices is not None and np.asarray(indices).ndim==0
        selection=None if indices is None else _indices(np.atleast_1d(indices))
        with self._handle._lock:
            n=self.shape[0];p=n if selection is None else selection.size
            kwargs={} if name=='floyd_warshall' else dict(indices=selection)
            r=_checked(getattr(self._groups['graph_paths'],name)(self._handle,
                n_distances1=p,n_distances2=n,n_predecessors1=p,n_predecessors2=n,**kwargs,**options))
        distance,parent=r['distances'],r['predecessors']-1
        return (distance[0],parent[0]) if scalar else (distance,parent)
    def shortest_path(self,*,indices=None,method=None,directed=None,unweighted=None):
        return self._matrix_paths('shortest_path',indices,method=method,directed=directed,unweighted=unweighted)
    def johnson(self,*,indices=None,directed=None,unweighted=None):
        return self._matrix_paths('johnson',indices,directed=directed,unweighted=unweighted)
    def floyd_warshall(self,*,directed=None,unweighted=None):
        return self._matrix_paths('floyd_warshall',directed=directed,unweighted=unweighted)
    def yen(self,source,sink,k,*,directed=None,unweighted=None):
        k=operator.index(k)
        if k<0:raise ValueError('path count must be nonnegative')
        with self._handle._lock:
            r=_capacity(self._groups['graph_paths'],'yen',self._handle,_vertex(source),_vertex(sink),k,
                directed=directed,unweighted=unweighted)
        count=int(r['used_distances1'])
        return r['distances'][:count],r['predecessors'][:count]-1
    def reverse_cuthill_mckee(self,*,symmetric_mode=None):
        with self._handle._lock:
            return _checked(self._groups['graph_core'].reverse_cuthill_mckee(self._handle,
                symmetric_mode=symmetric_mode,n_permutation1=self.shape[0]))['permutation']-1
    def laplacian(self,*,normed=None,use_out_degree=None,symmetrized=None,sparse=False):
        options=dict(normed=normed,use_out_degree=use_out_degree,symmetrized=symmetrized)
        with self._handle._lock:
            n=self.shape[0]
            if sparse:
                value,r=self._produce('graph_core','laplacian_sparse','csr',output='lap',n_diagonal1=n,**options)
                return value,r['diagonal']
            r=_checked(self._groups['graph_core'].laplacian(self._handle,n_lap1=n,n_lap2=n,n_diagonal1=n,**options))
        return r['lap'],r['diagonal']
    def maximum_flow(self,source,sink):
        value,r=self._produce('graph_core','maximum_flow','csr',_vertex(source),_vertex(sink),output='flow')
        return int(r['flow_value']),value
    def bipartite(self):return self._produce('graph_bipartite','bipartite_from_csgraph','bipartite')[0]
    def weighted_bipartite(self):return self._produce('graph_bipartite','weighted_bipartite_from_csgraph','weighted')[0]


class BipartiteGraph(_GraphOwner):
    """Rectangular structural or weighted CSR with independent owning storage."""
    def _require(self,label):
        if self._label!=label:raise TypeError('operation requires '+label+' graph storage')
    def maximum_bipartite_matching(self,*,perm_type=None):
        self._require('bipartite')
        with self._handle._lock:
            r,c=self.shape;q=c if perm_type in (None,'row') else r
            return _checked(self._groups['graph_bipartite'].maximum_bipartite_matching(
                self._handle,perm_type=perm_type,n_matching1=q))['matching']-1
    def structural_rank(self):
        self._require('bipartite')
        return int(_checked(self._groups['graph_bipartite'].structural_rank(self._handle))['rank'])
    def _full_matching(self,name,maximize):
        self._require('weighted')
        with self._handle._lock:
            k=min(self.shape)
            r=_checked(getattr(self._groups['graph_bipartite'],name)(self._handle,
                maximize=maximize,n_row_ind1=k,n_col_ind1=k))
        return r['row_ind']-1,r['col_ind']-1,float(r['total_weight'])
    def minimum_weight_full_bipartite_matching(self,*,maximize=None):
        return self._full_matching('minimum_weight_full_bipartite_matching',maximize)
    def min_weight_full_bipartite_matching(self,*,maximize=None):
        return self._full_matching('min_weight_full_bipartite_matching',maximize)


class Graphs:
    def __init__(self,groups):self._groups=groups
    def _wrap(self,label,h):return (Graph if label=='csr' else BipartiteGraph)(self._groups,label,h)
    def _produce(self,group,name,label,*args,output='destination',**kwargs):
        h=_checked(getattr(self._groups['graph_ownership'],label+'_create')())['handle']
        try:r=_checked(getattr(self._groups[group],name)(*args,**{output:h},**kwargs))
        except BaseException:h.close();raise
        return self._wrap(label,h),r
    def _from_fields(self,label,fields):
        return self._produce('graph_fields',label+'_from_fields',label,**fields)[0]
    def from_dense(self,data):return self._produce('graph_core','csgraph_from_dense','csr',_real(data))[0]
    def from_edges(self,n,source,target,weight=None):
        source=_indices(source);target=_indices(target)
        weight=np.ones(source.size) if weight is None else _real(weight)
        return self._produce('graph_core','csgraph_from_edges','csr',n,source,target,weight)[0]
    def bipartite_from_dense(self,data):
        return self._produce('graph_bipartite','bipartite_from_dense','bipartite',_real(data))[0]
    def weighted_from_dense(self,data):
        return self._produce('graph_bipartite','weighted_bipartite_from_dense','weighted',_real(data))[0]
    def bipartite_from_edges(self,shape,rows,columns):
        return self._produce('graph_bipartite','bipartite_from_edges','bipartite',*shape,_indices(rows),_indices(columns))[0]
    def weighted_from_edges(self,shape,rows,columns,weights):
        return self._produce('graph_bipartite','weighted_bipartite_from_edges','weighted',
            *shape,_indices(rows),_indices(columns),_real(weights))[0]
    def from_scipy(self,a,*,kind='csr'):
        if kind not in ('csr','bipartite','weighted'):raise ValueError('unknown native graph kind')
        if np.iscomplexobj(a.data):raise TypeError('native graph weights must be real')
        a=a.tocsr();shape=a.shape
        if kind=='csr' and shape[0]!=shape[1]:raise ValueError('square adjacency is required')
        fields=dict(n=shape[0]) if kind=='csr' else dict(n_rows=shape[0],n_cols=shape[1])
        fields.update(indptr=_indices(a.indptr),indices=_indices(a.indices))
        if kind!='bipartite':fields['data']=_real(a.data)
        return self._from_fields(kind,fields)
    def path_from_predecessors(self,source,target,predecessors):
        return _capacity(self._groups['graph_paths'],'path_from_predecessors',
            _vertex(source),_vertex(target),_parents(predecessors))['path']-1
