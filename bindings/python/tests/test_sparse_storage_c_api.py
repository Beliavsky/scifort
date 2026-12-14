# SPDX-License-Identifier: MIT
"""Boolean/editable sparse records, constructors and grid operators through C."""
import copy,os,pickle,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from threading import Barrier
import numpy as np
from scifort import _generated
from scifort.sparse import Sparse,SPARSE_GROUPS,_checked,_owner
from scifort.sparse_coo import COO_GROUPS
from scifort.sparse_storage import STORAGE_GROUPS
from scifort._runtime import StateBuffer
import test_quadrature_c_api as fixture

GROUPS=SPARSE_GROUPS+COO_GROUPS+STORAGE_GROUPS

class SparseStorageTests(unittest.TestCase):
 roots=('src/c_api/generated/quadrature_generated.f90',)+tuple('src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
 build_label=os.environ.get('SPARSE_BUILD_LABEL','sparse-storage-c-api')
 @classmethod
 def setUpClass(cls):
  fixture.QuadratureTests.setUpClass.__func__(cls)
  cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
  cls.api=Sparse(cls.groups)
 def near(self,a,b):np.testing.assert_allclose(a,b,rtol=3e-12,atol=3e-12)
 def test_raw_boolean_background_and_int64_counts(self):
  h=_owner(self.groups,'bool_mask');c=_owner(self.groups,'bool_count')
  try:
   raw=self.groups['sparse_coo_nd_bool'];reduce=self.groups['sparse_coo_nd_bool_reduce'];fields=self.groups['sparse_storage_fields']
   self.assertEqual(raw.coo_nd_bool_from_points([10**9,10**8],[[1],[1]],default_value=True,destination=h).status,0)
   r=raw.coo_nd_bool_count_true(h);self.assertEqual(r.status,0)
   self.assertEqual(r.outputs['values_out'],10**17-1)
   r=reduce.coo_nd_bool_count_axis(h,1,destination=c);self.assertEqual(r.status,0)
   self.assertEqual(fields.bool_count_default_count(c).outputs['values'],10**9)
   r=fields.bool_count_values(c,n_values1=1);self.assertEqual(r.status,0)
   np.testing.assert_array_equal(r.outputs['values'],[10**9-1])
   self.assertEqual(reduce.coo_nd_bool_count_get(c,[1]).outputs['values_out'],10**9-1)
  finally:h.close();c.close()
 def test_raw_editable_storage(self):
  raw=self.groups['sparse_dok_lil'];fields=self.groups['sparse_storage_fields']
  for label in ('dok','lil'):
   h=_owner(self.groups,label);dest=_owner(self.groups,'csr')
   try:
    self.assertEqual(getattr(raw,label+'_empty')(3,4,destination=h).status,0)
    self.assertEqual(getattr(raw,label+'_set')(h,2,3,7.).status,0)
    self.assertEqual(getattr(raw,label+'_get')(h,2,3).outputs['values_out'],7.)
    self.assertEqual(getattr(raw,label+'_nnz')(h).outputs['values_out'],1)
    self.assertEqual(getattr(fields,label+'_n_rows')(h).outputs['values'],3)
    self.assertEqual(getattr(raw,label+'_set')(h,99,1,2.).status,1)
    self.assertEqual(getattr(raw,label+'_to_csr')(h,destination=dest).status,0)
    dense=self.groups['sparse_core'].csr_to_dense(dest,n_values_out1=3,n_values_out2=4)
    expected=np.zeros((3,4));expected[1,2]=7.;self.near(dense.outputs['values_out'],expected)
   finally:h.close();dest.close()
 def test_raw_random_transaction_and_diagonals(self):
  raw=self.groups['sparse_constructors'];h=_owner(self.groups,'csr');diagonal=_owner(self.groups,'diagonal')
  try:
   state=StateBuffer(self.library,[12345]*6)
   r=raw.csr_random(state,3,4,.5,destination=h);self.assertEqual(r.status,0)
   saved=state.state.copy()
   before=self.groups['sparse_core'].csr_to_dense(h,n_values_out1=3,n_values_out2=4).outputs['values_out']
   self.assertEqual(np.count_nonzero(before),6)
   self.assertEqual(raw.csr_random(state,3,4,-.1,destination=h).status,1)
   np.testing.assert_array_equal(state.state,saved)
   after=self.groups['sparse_core'].csr_to_dense(h,n_values_out1=3,n_values_out2=4).outputs['values_out'];self.near(after,before)
   self.assertEqual(self.groups['sparse_storage_fields'].diagonal_from_fields([1.,2.,3.],destination=diagonal).status,0)
   self.assertEqual(raw.csr_diags_array([diagonal],[0],n_rows=3,n_cols=3,destination=h).status,0)
   r=self.groups['sparse_core'].csr_to_dense(h,n_values_out1=3,n_values_out2=3);self.near(r.outputs['values_out'],np.diag([1.,2.,3.]))
  finally:h.close();diagonal.close()
 def test_raw_grid_operator(self):
  from scipy.sparse.linalg import LaplacianNd
  raw=self.groups['sparse_laplacian_nd'];h=_owner(self.groups,'laplacian')
  try:
   for boundary in ('neumann','dirichlet','periodic'):
    self.assertEqual(raw.laplacian_nd([2,3],boundary_conditions=boundary,destination=h).status,0)
    x=np.arange(6.);r=raw.laplacian_nd_matvec(h,x,n_y1=6)
    self.assertEqual(r.status,0);self.near(r.outputs['y'],LaplacianNd((2,3),boundary_conditions=boundary)@x)
    r=raw.laplacian_nd_eigenvalues(h,n_eigenvalues1=6);self.assertEqual(r.status,0)
    self.near(r.outputs['eigenvalues'],LaplacianNd((2,3),boundary_conditions=boundary).eigenvalues())
  finally:h.close()
 def test_boolean_facade_operations_and_reductions(self):
  a=np.array([[True,False,True],[False,True,False]])
  b=np.array([[False,True,True]])
  with self.api.boolean.from_points(a.shape,np.array(np.nonzero(a))) as p:
   self.assertTrue(p.valid);self.near(p.toarray(),a);self.assertEqual(p.count_true(),3)
   with p.copy() as q:self.near(q.toarray(),a)
   with p.invert() as q:self.near(q.toarray(),~a)
   with self.api.boolean.from_points(b.shape,np.array(np.nonzero(b))) as q:
    for op,expected in ((p.logical_and,a&b),(p.logical_or,a|b),(p.logical_xor,a^b),(p.difference,a&~b)):
     with op(q) as r:self.near(r.toarray(),expected)
    with q.broadcast_to(a.shape) as r:self.near(r.toarray(),np.broadcast_to(b,a.shape))
   with p.logical_and(p) as q:self.near(q.toarray(),a)
   for axis in (0,1):
    with p.count_axis(axis) as q:self.near(q.toarray(),a.sum(axis=axis));self.assertTrue(q.valid)
    with p.any(axis) as q:self.near(q.toarray(),a.any(axis=axis))
    with p.all(axis,keepdims=True) as q:self.near(q.toarray(),a.all(axis=axis,keepdims=True))
   self.assertTrue(p.any());self.assertFalse(p.all())
   with p.tocoo_nd() as q:self.near(q.toarray(),a)
  values=np.arange(6.).reshape(2,3)
  with self.api.nd.from_dense(values) as p:
   with self.api.boolean.compare(p,'==',0.) as mask:
    self.assertTrue(mask.default_value);self.near(mask.toarray(),values==0)
    with mask.filter(p) as q:self.near(q.toarray(),np.where(values==0,values,0))
   with self.api.boolean.from_sparse(p,complement=True) as q:self.near(q.toarray(),values==0)
 def test_editable_facade_copy_conversion_and_mutation(self):
  for format in ('dok','lil'):
   with getattr(self.api,format)((3,4)) as p:
    p.set(0,1,2.).add_at(0,1,3.).set(2,3,7.)
    a=np.zeros((3,4));a[0,1]=5.;a[2,3]=7.
    self.near(p.toarray(),a);self.assertEqual(p.get(0,1),5.);self.assertEqual(p.nnz,2)
    self.near(p.dot(np.arange(4.)),a@np.arange(4.))
    converted=p.to_scipy();self.assertEqual(converted.format,format);self.near(converted.toarray(),a)
    for convert in (p.copy,p.tocsr,p.tocsc,p.tocoo,p.todok,p.tolil):
     with convert() as q:self.near(q.toarray(),a)
    with p.transpose() as q:self.near(q.toarray(),a.T)
    with self.assertRaises(ValueError):p.set(99,0,2.)
    self.near(p.toarray(),a);p.delete(0,1);a[0,1]=0.;self.near(p.toarray(),a)
    p.clear();self.assertEqual(p.nnz,0);self.near(p.toarray(),np.zeros((3,4)))
   with self.api.from_dense([[0.,1.],[2.,0.]],format=format) as p:self.near(p.toarray(),[[0,1],[2,0]])
 def test_grid_and_constructor_facade(self):
  from scipy.sparse.linalg import LaplacianNd
  for boundary in ('neumann','dirichlet','periodic'):
   with self.api.laplacian((2,3),boundary_conditions=boundary) as op:
    ref=LaplacianNd((2,3),boundary_conditions=boundary)
    self.assertEqual(op.grid_shape,(2,3));self.assertEqual(op.shape,(6,6));self.assertTrue(op.valid)
    self.near(op.dot(np.eye(6)),ref.toarray())
    with op.tocsr() as matrix:self.near(matrix.toarray(),ref.toarray())
    eig=op.eigenvalues(3);vec=op.eigenvectors(3)
    self.near(eig,ref.eigenvalues(3));self.near(op.dot(vec),vec*eig)
    self.near(vec.T@vec,np.eye(3))
  with self.api.diags_array([[1.,2.,3.],[4.,5.]],[0,1],(3,3)) as p:self.near(p.toarray(),np.diag([1.,2.,3.])+np.diag([4.,5.],1))
  state=StateBuffer(self.library,[12345]*6)
  with self.api.random(3,4,.5,state,data_values=np.arange(1.,7.)) as p:
   self.assertEqual(p.nnz,6);self.near(np.sort(p.data),np.arange(1.,7.))

 def test_count_field_roundtrip_and_owner_lifetimes(self):
  fields=self.groups['sparse_storage_fields'];h=_owner(self.groups,'bool_count')
  exact=2**60+13
  try:
   result=fields.bool_count_from_fields([3],[[2]],np.array([exact],dtype=np.int64),exact+1,destination=h)
   self.assertEqual(result.status,0)
   count=self.api._value('bool_count',h)
   self.assertEqual(count.default_count,exact+1);self.assertEqual(count.get([1]),exact)
   np.testing.assert_array_equal(count.toarray(),[exact+1,exact,exact+1])
   with count.copy() as other:
    with ThreadPoolExecutor(max_workers=4) as pool:
     results=list(pool.map(lambda _:other.get([1]),range(12)))
    self.assertEqual(results,[exact]*12)
   with self.assertRaises(TypeError):copy.copy(count)
   with self.assertRaises(TypeError):pickle.dumps(count)
   bad=fields.bool_count_from_fields([3],[[2]],np.array([-1],dtype=np.int64),exact+1,destination=h)
   self.assertEqual(bad.status,1);self.assertEqual(count.get([1]),exact)
  finally:h.close()
  self.assertFalse(count.valid)
  with self.assertRaises(ValueError):count.get([0])
  with self.api.boolean.from_points([0,3],np.empty((2,0),dtype=np.int32),default_value=True) as mask:
   self.assertEqual(mask.count_true(),0);self.assertFalse(mask.any());self.assertTrue(mask.all())
   self.assertEqual(mask.toarray().shape,(0,3))
  for background in (False,True):
   with self.api.boolean.from_points([10**9]*3,np.empty((3,0),dtype=np.int32),default_value=background) as mask:
    self.assertEqual(mask.any(),background);self.assertEqual(mask.all(),background)
    if background:
     with self.assertRaises(ValueError):mask.count_true()
    else:self.assertEqual(mask.count_true(),0)
    with self.assertRaises(ValueError):mask.toarray()

 def test_documented_python_example(self):
  guide=fixture.ROOT/'docs/sparse_storage_c_api.md'
  code=re.search(r'```python\n(.*?)\n```',guide.read_text(),re.S)[1]
  api=SimpleNamespace(sparse=self.api,rng=lambda seed:StateBuffer(self.library,[seed]*6))
  exec(compile(code,str(guide),'exec'),{'api':api})

 def test_parallel_independent_sparse_workflows(self):
  barrier=Barrier(4)
  points=np.vstack((np.arange(6000)%40,(np.arange(6000)//40)%50))
  def worker(seed):
   barrier.wait(timeout=30)
   for repeat in range(2):
    with self.api.boolean.from_points((40,50),points) as mask:
     self.assertEqual(mask.count_true(),2000)
     with mask.invert() as inverse:
      with mask.logical_and(inverse) as empty:self.assertFalse(empty.any())
     with mask.count_axis(0) as counts:np.testing.assert_array_equal(counts.toarray(),np.full(50,40))
    dense=np.eye(24)*(seed+1)+np.eye(24,k=1)
    for data in (dense,dense*(1+2j)):
     with self.api.from_dense(data) as matrix:
      self.near(matrix.dot(np.arange(24.)),data@np.arange(24.))
    for label in ('dok','lil'):
     with getattr(self.api,label)((8,8)) as matrix:
      for i in range(8):matrix.set(i,i,seed+1.)
      with matrix.tocsr() as csr:self.near(csr.toarray(),np.eye(8)*(seed+1))
    state=StateBuffer(self.library,[12345+seed]*6)
    with self.api.random(20,20,.1,state) as matrix:self.assertEqual(matrix.nnz,40)
    with self.api.laplacian((8,8)) as op:
     with op.tocsr() as csr:self.near(op.dot(np.arange(64.)),csr.dot(np.arange(64.)))
   return seed
  with ThreadPoolExecutor(max_workers=4) as pool:self.assertEqual(list(pool.map(worker,range(4))),list(range(4)))

 def test_native_provider_programs(self):
  for name in ('test_sparse_coo_nd_bool','test_sparse_coo_nd_bool_reduce',
   'test_sparse_dok_lil','test_sparse_constructors','test_sparse_laplacian_nd'):
   source=fixture.ROOT/('test/'+name+'.f90');exe=self.folder/(name+'.exe')
   extra=[]
   if name=='test_sparse_laplacian_nd':
    # The native regression also checks sparse-bandwidth helpers outside the ABI closure.
    for provider in ('src/optimize/lsmr.f90','src/sparse_linalg.f90'):
     obj=self.folder/('native-'+os.path.basename(provider)+'.o')
     fixture.run([self.compiler,*self.flags,'-I',self.folder,'-J',self.folder,
      '-c',fixture.ROOT/provider,'-o',obj],cwd=self.folder)
     extra.append(obj)
   fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*extra,*self.objects,'-o',exe],cwd=self.folder)
   fixture.run([exe],cwd=self.folder,env=self.environment)

 def test_strict_c_cpp_clients(self):
  headers=['scifort_generated_'+g+'.h' for g in GROUPS]
  declarations='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
  def call(group,name,**args):
   prefix='scifort_sparse_' if group=='sparse_ownership' else (
    'scifort_sparse_bool_' if group in STORAGE_GROUPS[:2] else 'scifort_'+group+'_')
   symbol=prefix+name
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',declarations)[1])
   defaults=dict(status='&status',handle='&a',destination='a',mask='a',state='a',
    n_dims1='2',n_points1='2',n_points2='1',dims='dims',points='point',
    has_default_value='1',default_value='1',has_max_exceptions='0',max_exceptions='INT64_MAX')
   defaults.update(args)
   return symbol+'('+','.join(defaults[n] for n in names)+');'
  owner='sparse_ownership';boolean='sparse_coo_nd_bool';reduce='sparse_coo_nd_bool_reduce'
  fields='sparse_storage_fields';editable='sparse_dok_lil';grid='sparse_laplacian_nd'
  lines=['\n'.join('#include "'+h+'"' for h in headers),
   'int main(void){void *a=0,*c=0,*d=0,*l=0,*op=0,*csr=0;',
   'int status,used,total,grid_shape[2]={2,3},dims[2]={1000000000,100000000},point[2]={1,1};',
   'int64_t count=0,values[1]={0},rng[6]={12345,12345,12345,12345,12345,12345};',
   'double value=0,x[6]={1,1,1,1,1,1},y[6];',
   call(owner,'bool_mask_create'),call(owner,'bool_count_create',handle='&c'),
   call(boolean,'coo_nd_bool_from_points'),'if(status)return 1;',
   call(boolean,'coo_nd_bool_count_true',values_out='&count'),
   'if(status||count!=INT64_C(99999999999999999))return 2;',
   call(reduce,'coo_nd_bool_count_axis',axis='1',has_keepdims='0',keepdims='0',destination='c'),
   'if(status)return 3;',
   call(fields,'bool_count_values',state='c',n_values1='1',values='values',used_values1='&used'),
   'if(status||used!=1||values[0]!=INT64_C(999999999))return 4;',
   call(owner,'dok_create',handle='&d'),call(owner,'lil_create',handle='&l'),
   call(editable,'dok_empty',n_rows='2',n_cols='3',destination='d'),'if(status)return 5;',
   call(editable,'dok_set',a='d',i='2',j='3',value='7.0'),'if(status)return 6;',
   call(editable,'lil_from_dok',a='d',destination='l'),'if(status)return 7;',
   call(editable,'lil_get',a='l',i='2',j='3',values_out='&value'),
   'if(status||value!=7.0)return 8;',
   call(editable,'dok_set',a='d',i='9',j='3',value='99.0'),'if(status!=1)return 9;',
   call(editable,'dok_get',a='d',i='2',j='3',values_out='&value'),
   'if(status||value!=7.0)return 10;',
   call(owner,'laplacian_create',handle='&op'),
   call(grid,'laplacian_nd',n_grid_shape1='2',grid_shape='grid_shape',has_boundary_conditions='0',boundary_conditions='0',destination='op'),
   'if(status)return 11;',
   call(grid,'laplacian_nd_shape',op='op',n_shape1='0',grid_shape='point',size_total='&total',used_shape1='&used'),
   'if(status!=9||used!=2||total!=6||point[0]!=1)return 12;',
   call(grid,'laplacian_nd_matvec',op='op',n_x1='6',n_y1='6',x='x',y='y',used_y1='&used'),
   'if(status||used!=6)return 13;',
   'for(int i=0;i<6;++i){if(y[i]!=0.0)return 14;}',
   call(owner,'csr_create',handle='&csr'),
   call('sparse_constructors','csr_rand',n_rows='2',n_cols='3',density='0.5',state='rng',destination='csr'),
   'if(status)return 15;',
   'int64_t saved=rng[0];',
   call('sparse_constructors','csr_rand',n_rows='2',n_cols='3',density='-0.5',state='rng',destination='csr'),
   'if(status!=1||rng[0]!=saved)return 16;',
   call(owner,'csr_destroy',handle='&csr'),call(owner,'laplacian_destroy',handle='&op'),
   call(owner,'lil_destroy',handle='&l'),call(owner,'dok_destroy',handle='&d'),
   call(owner,'bool_count_destroy',handle='&c'),call(owner,'bool_mask_destroy'),
   'if(status||a||c||d||l||op||csr)return 17;','return 0;}']
  source=self.folder/'sparse-storage-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
  for compiler,standard in (('gcc','c11'),('g++','c++11')):
   tool=str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler)
   if tool:
    exe=self.folder/(compiler+'-sparse-storage.exe')
    fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
     '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
    fixture.run([exe],cwd=self.folder,env=self.environment)
