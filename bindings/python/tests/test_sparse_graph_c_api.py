# SPDX-License-Identifier: MIT
"""Generated native graph transport, ownership and independent numerical references."""
import copy,os,pickle,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from scifort import _generated
from scifort.sparse import Sparse
from scifort.sparse_graph import GRAPH_GROUPS,Graphs
import test_quadrature_c_api as fixture

A=np.zeros((6,6))
A[0,1]=2;A[1,2]=1;A[0,2]=10;A[2,1]=4;A[3,4]=3;A[4,3]=2


class SparseGraphTests(unittest.TestCase):
 roots=('src/c_api/generated/quadrature_generated.f90',)+tuple('src/c_api/generated/'+g+'_generated.f90' for g in GRAPH_GROUPS)
 build_label=os.environ.get('GRAPH_BUILD_LABEL','sparse-graph-c-api')
 @classmethod
 def setUpClass(cls):
  fixture.QuadratureTests.setUpClass.__func__(cls)
  cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GRAPH_GROUPS}
  cls.api=Graphs(cls.groups)
 def near(self,a,b):np.testing.assert_allclose(a,b,rtol=3e-12,atol=3e-12)

 def test_construction_fields_copies_and_invalid_extents(self):
  source=A.copy()
  with self.api.from_dense(source) as g:
   source[:]=99;self.near(g.toarray(),A);self.assertTrue(g.valid)
   self.assertEqual(g.shape,A.shape)
   with g.copy() as h:self.near(h.toarray(),A)
   scipy_copy=g.to_scipy();scipy_copy.data[:]=77;self.near(g.toarray(),A)
   with self.api.from_scipy(sparse.csr_array(A)) as h:self.near(h.toarray(),A)
   with self.assertRaises(TypeError):copy.copy(g)
   with self.assertRaises(TypeError):pickle.dumps(g)
   empty=np.empty(0,dtype=np.intc)
   r=self.groups['graph_fields'].csr_from_fields(np.iinfo(np.intc).max,[1],empty,[],destination=g._handle)
   self.assertEqual(r.status,1);self.near(g.toarray(),A)
   r=self.groups['graph_core'].csgraph_from_edges(np.iinfo(np.intc).max,[1],[1],[0.],destination=g._handle)
   self.assertEqual(r.status,1);self.near(g.toarray(),A)
   self.assertIsNotNone(Sparse(self.groups).graph)
  self.assertFalse(g.valid)
  with self.assertRaises(ValueError):g.toarray()
  with self.api.from_edges(0,[],[],[]) as empty:
   self.assertTrue(empty.valid);self.assertEqual(empty.toarray().shape,(0,0))
   count,labels=empty.connected_components();self.assertEqual(count,0);self.assertEqual(labels.size,0)
  with self.assertRaises(TypeError):self.api.from_dense(A.astype(complex))
  with self.assertRaises(ValueError):self.api.from_edges(3,[0],[3],[1.])

 def test_components_traversals_trees_and_reordering(self):
  with self.api.from_dense(A) as g:
   for connection in ('weak','strong'):
    count,labels=g.connected_components(connection=connection)
    expected,reference=csgraph.connected_components(A,connection=connection)
    self.assertEqual(count,expected)
    np.testing.assert_array_equal(labels[:,None]==labels,reference[:,None]==reference)
   for method,reference in ((g.breadth_first_order,csgraph.breadth_first_order),(g.depth_first_order,csgraph.depth_first_order)):
    order,parent=method(0);ref_order,ref_parent=reference(A,0)
    np.testing.assert_array_equal(order,ref_order)
    np.testing.assert_array_equal(parent,np.where(ref_parent<0,-1,ref_parent))
   for method,reference in ((g.breadth_first_tree,csgraph.breadth_first_tree),(g.depth_first_tree,csgraph.depth_first_tree)):
    with method(0) as tree:self.near(tree.toarray(),reference(A,0).toarray())
   with g.minimum_spanning_tree() as tree:self.near(tree.data.sum(),csgraph.minimum_spanning_tree(A).sum())
   _,parent=g.dijkstra(0)
   with g.reconstruct_path(parent) as tree:
    expected=np.zeros_like(A);expected[0,1]=2;expected[1,2]=1;self.near(tree.toarray(),expected)
   np.testing.assert_array_equal(self.api.path_from_predecessors(0,2,parent),[0,1,2])
   self.assertEqual(self.api.path_from_predecessors(0,5,parent).size,0)
   permutation=g.reverse_cuthill_mckee();np.testing.assert_array_equal(np.sort(permutation),np.arange(6))

 def test_shortest_path_algorithms_and_selected_sources(self):
  with self.api.from_dense(A) as g:
   for method in (g.dijkstra,g.bellman_ford):
    distance,parent=method(0);self.near(distance,csgraph.shortest_path(A)[0]);self.assertEqual(parent[0],-1)
   self.near(g.floyd_warshall()[0],csgraph.floyd_warshall(A))
   for method in ('auto','FW','D','BF','J'):
    for indices in (None,0,[0,3],[3,0,3],[]):
     expected=csgraph.shortest_path(A)
     if indices is not None:expected=expected[np.asarray(indices,dtype=int)]
     self.near(g.shortest_path(method=method,indices=indices)[0],expected)
   self.near(g.johnson(indices=[3,0])[0],csgraph.johnson(A)[[3,0]])
   limited,_=g.dijkstra(0,limit=2.5);self.assertTrue(np.isinf(limited[2]))
   with self.assertRaises(ValueError):g.dijkstra(0,limit=-1.)
  with self.api.from_edges(3,[0,1,0],[1,2,2],[-3.,2.,10.]) as g:
   self.near(g.bellman_ford(0)[0],[0,-3,-1])
   self.near(g.johnson()[0],csgraph.johnson(g.to_scipy()))
   with self.assertRaises(ValueError):g.dijkstra(0)
  with self.api.from_edges(2,[0,1],[1,0],[-3.,1.]) as g:
   for method in (g.floyd_warshall,g.johnson,g.shortest_path):
    with self.assertRaises(ValueError):method()

 def test_laplacian_owned_outputs_and_failure_preservation(self):
  a=A.copy();a[0,0]=5
  with self.api.from_dense(a) as g:
   for normed in (False,True):
    for outgoing in (False,True):
     for sym in (False,True):
      expected,diag=csgraph.laplacian(a,normed=normed,use_out_degree=outgoing,symmetrized=sym,return_diag=True)
      value,actual_diag=g.laplacian(normed=normed,use_out_degree=outgoing,symmetrized=sym)
      self.near(value,expected);self.near(actual_diag,diag)
      value,actual_diag=g.laplacian(normed=normed,use_out_degree=outgoing,symmetrized=sym,sparse=True)
      with value:self.near(value.toarray(),expected);self.near(actual_diag,diag)
   raw=self.groups['graph_core']
   with self.api.from_dense(np.eye(2)) as destination:
    r=raw.laplacian_sparse(g._handle,destination._handle,n_diagonal1=0)
    self.assertEqual(r.status,9);self.assertEqual(r.outputs['used_diagonal1'],6)
    self.near(destination.toarray(),np.eye(2))
    with self.api.from_edges(2,[0],[1],[-1.]) as negative:
     r=raw.laplacian_sparse(negative._handle,destination._handle,normed=True,n_diagonal1=2)
     self.assertEqual(r.status,1);self.near(destination.toarray(),np.eye(2))
    r=raw.laplacian_sparse(g._handle,destination._handle,n_diagonal1=6)
    self.assertEqual(r.status,0);self.near(destination.toarray(),csgraph.laplacian(a))

 def test_integral_flow_above_binary64_exact_range(self):
  first=2**53-1;second=2**53-2
  with self.api.from_edges(4,[0,0,1,2],[1,2,3,3],[first,second,first,second]) as g:
   count,flow=g.maximum_flow(0,3)
   with flow:
    self.assertEqual(count,2**54-3)
    dense=flow.toarray();self.near(dense,-dense.T)
    self.assertEqual(sum(int(v) for v in dense[0]),count)
    self.assertEqual(sum(int(v) for v in dense[3]),-count)
    self.assertEqual(sum(int(v) for v in dense[1]),0)
    self.assertEqual(sum(int(v) for v in dense[2]),0)
   with self.assertRaises(ValueError):g.maximum_flow(0,0)
   self.assertTrue(g.valid)
  with self.api.from_edges(2,[0],[1],[.5]) as bad:
   with self.api.from_dense(np.eye(2)) as destination:
    r=self.groups['graph_core'].maximum_flow(bad._handle,1,2,destination._handle)
    self.assertEqual(r.status,1);self.near(destination.toarray(),np.eye(2))

 def test_yen_paths_and_zero_request(self):
  with self.api.from_edges(4,[0,0,1,1,2,0],[1,2,2,3,3,3],[1,2,1,4,1,8]) as g:
   distances,parents=g.yen(0,3,10)
   self.near(distances,[3,3,5,8])
   paths=[self.api.path_from_predecessors(0,3,row).tolist() for row in parents]
   self.assertEqual(sorted(paths),sorted([[0,1,2,3],[0,2,3],[0,1,3],[0,3]]))
   distances,parents=g.yen(0,3,0);self.assertEqual(distances.size,0);self.assertEqual(parents.shape,(0,4))
   self.near(g.yen(0,3,np.iinfo(np.intc).max)[0],[3,3,5,8])
   self.near(g.yen(0,3,10,unweighted=True)[0],[1,2,2,3])

 def test_bipartite_construction_matching_and_copies(self):
  pattern=np.array([[1,0,1],[0,1,0]])
  for constructor in (lambda:self.api.bipartite_from_dense(pattern),
   lambda:self.api.bipartite_from_edges(pattern.shape,*np.nonzero(pattern)),
   lambda:self.api.from_scipy(sparse.csr_array(pattern),kind='bipartite')):
   with constructor() as graph:
    self.assertTrue(graph.valid);self.assertEqual(graph.shape,(2,3));self.assertEqual(graph.structural_rank(),2)
    with graph.copy() as other:self.near(other.to_scipy().toarray(),pattern)
    for kind in ('row','column'):
     matching=graph.maximum_bipartite_matching(perm_type=kind)
     self.assertEqual(np.count_nonzero(matching>=0),2)
     for i,j in enumerate(matching):
      if j>=0:self.assertTrue(pattern[j,i] if kind=='row' else pattern[i,j])
  costs=np.array([[4.,1.,6.],[2.,5.,3.]])
  for constructor in (lambda:self.api.weighted_from_dense(costs),
   lambda:self.api.weighted_from_edges(costs.shape,*np.indices(costs.shape).reshape(2,-1),costs.ravel()),
   lambda:self.api.from_scipy(sparse.csr_array(costs),kind='weighted')):
   with constructor() as graph:
    self.assertTrue(graph.valid)
    with graph.copy() as other:self.near(other.to_scipy().toarray(),costs)
    for method in (graph.minimum_weight_full_bipartite_matching,graph.min_weight_full_bipartite_matching):
     for maximize,expected in ((False,3.),(True,11.)):
      rows,columns,total=method(maximize=maximize)
      self.near(total,expected);self.near(costs[rows,columns].sum(),total)
  with self.api.weighted_from_edges((2,2),[0,1],[0,1],[0.,-2.]) as graph:
   self.near(graph.min_weight_full_bipartite_matching()[2],-2.)
  with self.api.from_dense(np.eye(3)) as graph:
   with graph.bipartite() as pattern:self.assertEqual(pattern.structural_rank(),3)
   with graph.weighted_bipartite() as weighted:self.near(weighted.min_weight_full_bipartite_matching()[2],3.)
  with self.api.bipartite_from_edges((0,3),[],[]) as graph:
   np.testing.assert_array_equal(graph.maximum_bipartite_matching(),[-1]*3)
  with self.api.weighted_from_edges((0,3),[],[],[]) as graph:
   rows,columns,total=graph.min_weight_full_bipartite_matching();self.assertEqual(rows.size,0);self.assertEqual(total,0.)

 def test_parallel_independent_graph_calls(self):
  barrier=Barrier(4)
  def worker(seed):
   barrier.wait(timeout=30)
   with self.api.from_edges(80,np.arange(79),np.arange(1,80)) as graph:
    self.near(graph.dijkstra(0)[0],np.arange(80))
    self.assertEqual(graph.connected_components(connection='strong')[0],80)
    self.near(graph.johnson(indices=0)[0],np.arange(80))
   return seed
  with ThreadPoolExecutor(max_workers=4) as pool:self.assertEqual(list(pool.map(worker,range(4))),list(range(4)))

 def test_native_provider_programs(self):
  provider=fixture.ROOT/'src/optimize/assignment.f90';obj=self.folder/'native-assignment.o'
  fixture.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,'-c',provider,'-o',obj],cwd=self.folder)
  for source in sorted((fixture.ROOT/'test').glob('test_sparse_csgraph*.f90')):
   exe=self.folder/(source.stem+'.exe')
   fixture.run([self.compiler,*self.flags,'-I',self.folder,source,obj,*self.objects,'-o',exe],cwd=self.folder)
   fixture.run([exe],cwd=self.folder,env=self.environment)

 def test_documented_python_example(self):
  guide=fixture.ROOT/'docs/sparse_graph_c_api.md'
  code=re.search(r'```python\n(.*?)\n```',guide.read_text(),re.S)[1]
  api=SimpleNamespace(sparse=SimpleNamespace(graph=self.api))
  exec(compile(code,str(guide),'exec'),{'api':api})

 def test_strict_c_cpp_clients(self):
  headers=['scifort_generated_'+g+'.h' for g in GRAPH_GROUPS]
  declarations='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
  def call(name,**changes):
   symbol='scifort_graph_'+name
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',declarations)[1])
   args=dict(status='&status',handle='&g',graph='g',state='g',destination='g',
    n='4',n_source1='4',n_target1='4',n_weight1='4',source='source',target='target',weight='weight',
    flow='flow',flow_value='&count',lap='lap',diagonal='diagonal',n_diagonal1='4',used_diagonal1='&used',
    has_normed='0',normed='0',has_use_out_degree='0',use_out_degree='0',has_symmetrized='0',symmetrized='0',
    n_values1='0',values='out',used_values1='&used',has_directed='0',directed='0',
    n_distances1='4',n_predecessors1='4',distances='distance',predecessors='parent',
    has_limit='0',limit='0.0',used_distances1='&used',used_predecessors1='&used2',
    n_rows1='2',n_columns1='2',n_rows='2',n_cols='3',rows='one_two',columns='one_two',
    n_a1='2',n_a2='3',a='cost',n_row_ind1='2',n_col_ind1='2',row_ind='rows',col_ind='cols',
    total_weight='&total',has_maximize='0',maximize='0',used_row_ind1='&used',used_col_ind1='&used2')
   args.update(changes);return symbol+'('+','.join(args[n] for n in names)+');'
  lines=['\n'.join('#include "'+h+'"' for h in headers),'#include <limits.h>',
   'int main(void){void *g=0,*flow=0,*lap=0,*b=0,*w=0;',
   'int status,used,used2,n,rank,parent[4],rows[2],cols[2];int64_t count;',
   'int source[4]={1,1,2,3},target[4]={2,3,4,4},one[1]={1},one_two[2]={1,2};',
   'double weight[4]={9007199254740991.0,9007199254740990.0,9007199254740991.0,9007199254740990.0};',
   'double out[4],diagonal[4],distance[4],zero[1]={0.0},cost[6]={4,2,1,5,6,3},total;',
   call('csr_create'),call('csr_create',handle='&flow'),call('csr_create',handle='&lap'),
   call('bipartite_create',handle='&b'),call('weighted_create',handle='&w'),
   call('csgraph_from_edges'),'if(status)return 1;',
   call('csr_from_fields',n_pointer='1',n_edge='0',n='INT_MAX',indptr='one',indices='one',data='zero'),
   'if(status!=1)return 2;',call('csr_n',values='&n'),'if(status||n!=4)return 3;',
   'out[0]=1234.0;',call('csr_data'),'if(status!=9||used!=4||out[0]!=1234.0)return 4;',
   call('maximum_flow',source='1',sink='4'),
   'if(status||count!=INT64_C(18014398509481981))return 5;',
   call('maximum_flow',source='1',sink='4',flow='g'),'if(status!=9)return 6;',
   call('dijkstra',source='1'),'if(status||used!=4||used2!=4||distance[0]!=0.0||parent[0]!=0)return 7;',
   call('csgraph_from_edges',n='1',n_source1='1',n_target1='1',n_weight1='1',source='one',target='one',weight='zero',destination='lap'),
   'if(status)return 8;',call('laplacian_sparse',n_diagonal1='0'),
   'if(status!=9||used!=4)return 9;',call('csr_n',state='lap',values='&n'),
   'if(status||n!=1)return 10;',call('laplacian_sparse'),'if(status)return 11;',
   call('csr_n',state='lap',values='&n'),'if(status||n!=4)return 12;',
   call('bipartite_from_edges',destination='b'),'if(status)return 13;',
   call('structural_rank',graph='b',rank='&rank'),'if(status||rank!=2)return 14;',
   call('weighted_bipartite_from_dense',destination='w'),'if(status)return 15;',
   call('minimum_weight_full_bipartite_matching',graph='w',n_row_ind1='0'),
   'if(status!=9||used!=2||used2!=2)return 16;',
   call('minimum_weight_full_bipartite_matching',graph='w'),
   'if(status||total!=3.0||rows[0]!=1||cols[0]!=2||cols[1]!=1)return 17;',
   call('weighted_destroy',handle='&w'),call('bipartite_destroy',handle='&b'),
   call('csr_destroy',handle='&lap'),call('csr_destroy',handle='&flow'),call('csr_destroy'),
   'if(status||g||flow||lap||b||w)return 18;','return 0;}']
  source=self.folder/'graph-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
  for compiler,standard in (('gcc','c11'),('g++','c++11')):
   tool=str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler)
   if tool:
    exe=self.folder/(compiler+'-graph.exe')
    fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
     '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
    fixture.run([exe],cwd=self.folder,env=self.environment)
