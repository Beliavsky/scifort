# SPDX-License-Identifier: MIT
"""COO/ND generated interfaces: native agreement, NumPy references and ownership."""
import os,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scifort import _generated
from scifort.sparse import Sparse,SPARSE_GROUPS
from scifort.sparse_coo import COO_GROUPS
import test_quadrature_c_api as fixture

GROUPS=SPARSE_GROUPS+COO_GROUPS

class SparseCOOTests(unittest.TestCase):
 roots=('src/c_api/generated/quadrature_generated.f90',)+tuple('src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
 build_label=os.environ.get('SPARSE_BUILD_LABEL','sparse-coo-c-api')
 @classmethod
 def setUpClass(cls):
  fixture.QuadratureTests.setUpClass.__func__(cls)
  cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
  cls.api=Sparse(cls.groups)
 def near(self,a,b):np.testing.assert_allclose(a,b,rtol=3e-13,atol=3e-13)
 def test_coo_matrix_duplicates_conversions_and_find(self):
  with self.api.from_coo([1,0,1,1],[0,1,0,2],[2.,3.,-1.,0.],(2,3),format='coo') as p:
   a=np.array([[0.,3.,0.],[1.,0.,0.]])
   self.assertEqual(p.nnz,4);self.near(p.toarray(),a)
   self.near(p.to_scipy().toarray(),a)
   with p.copy() as q:self.near(q.row,[1,0,1,1])
   with p.tocsr() as q:self.near(q.toarray(),a)
   with p.tocsc() as q:self.near(q.toarray(),a)
   with p.transpose() as q:self.near(q.toarray(),a.T)
   self.near(p.dot([1,2,3]),a@[1,2,3])
   raw=self.groups['sparse_coo']
   for name in ('coo_find','sparse_find_coo'):
    r=getattr(raw,name)(p._handle,n_rows1=2,n_columns1=2,n_values1=2)
    self.assertEqual(r.status,0);self.near(r.outputs['values'],[3.,1.])
   self.assertEqual(raw.coo_sum_duplicates(p._handle).status,0)
   self.assertEqual(p.nnz,3)
   self.assertEqual(raw.coo_eliminate_zeros(p._handle).status,0);self.assertEqual(p.nnz,2)
  for complex_ in (False,True):
   a=np.arange(6.).reshape(2,3)*(1+2j if complex_ else 1)
   for fmt in ('csr','csc'):
    with self.api.from_dense(a,format=fmt) as p,p.tocoo_nd() as q:
     self.near(q.toarray(),a)
     with q.tocsr() as r:self.near(r.toarray(),a)
     with q.tocsc() as r:self.near(r.toarray(),a)
     if not complex_:
      result=getattr(self.groups['sparse_coo'],'sparse_find_'+fmt)(p._handle,
       n_rows1=5,n_columns1=5,n_values1=5)
      self.assertEqual(result.status,0);self.near(result.outputs['values'],[1.,2.,3.,4.,5.])
 def test_nd_storage_orders_shapes_and_copies(self):
  for shape in ((2,3,4),(0,3),(2,1,2,1,2,1,2,1)):
   a=np.arange(np.prod(shape),dtype=float).reshape(shape)
   for complex_ in (False,True):
    data=a*(1+2j) if complex_ else a
    with self.api.nd.from_dense(data) as p:
     self.assertTrue(p.valid);self.assertEqual(p.shape,shape)
     for order in ('C','F','c','f'):self.near(p.toarray(order=order),data)
     with p.copy() as q:self.near(q.toarray(),data)
     self.assertTrue(p.is_canonical)
     fields=p.data;fields[:]=99;self.near(p.toarray(),data)
     with p.transpose() as q:self.near(q.toarray(),data.transpose())
     with p.reshape((data.size,),order='F') as q:self.near(q.toarray(),data.ravel(order='F'))
 def test_triplets_reduction_broadcast_and_arithmetic(self):
  a=np.array([[[1.,0.,2.]],[[0.,3.,0.]]]);b=np.array([[[2.,4.,0.]]])
  for complex_ in (False,True):
   aa=a*(1+2j) if complex_ else a;bb=b*(2-1j) if complex_ else b
   with self.api.nd.from_dense(aa) as p,self.api.nd.from_dense(bb) as q:
    self.near(p.sum(),aa.sum())
    self.near(p.sum(tuple(range(p.ndim))),aa.sum())
    with p.sum([0,2],keepdims=True) as r:self.near(r.toarray(),aa.sum(axis=(0,2),keepdims=True))
    with p.sum([]) as r:self.near(r.toarray(),aa)
    with q.broadcast_to(aa.shape) as r:self.near(r.toarray(),np.broadcast_to(bb,aa.shape))
    for method,expected in ((lambda:p.add(q),aa+bb),(lambda:p.multiply(q),aa*bb),(lambda:p.add(p),2*aa)):
     with method() as r:self.near(r.toarray(),expected)
    with self.assertRaises(ValueError):q.broadcast_to((2,1,3),max_nnz=0)
  with self.api.nd.from_triplets((2,3),[[1,0,1],[2,1,2]],[2.,3.,-2.]) as p:
   self.assertFalse(p.is_canonical);self.assertEqual(p.get([1,2]),0.)
   self.near(p.toarray(),[[0,3,0],[0,0,0]])
   p.sum_duplicates().eliminate_zeros();self.assertEqual(p.nnz,1)
 def test_contractions_complex_conjugation_and_real_conversion(self):
  a=np.arange(12.).reshape(2,3,2);b=np.arange(24.).reshape(3,2,4)
  for complex_ in (False,True):
   aa=a*(1+2j) if complex_ else a;bb=b*(2-1j) if complex_ else b
   with self.api.nd.from_dense(aa) as p,self.api.nd.from_dense(bb) as q:
    with p.tensordot(q,[1,2],[0,1]) as r:self.near(r.toarray(),np.tensordot(aa,bb,axes=([1,2],[0,1])))
    with p.tensordot(p,[0,1,2],[0,1,2]) as r:
     self.assertEqual(r.shape,(1,));self.near(r.toarray(),[(aa*aa).sum()])
    with p.conjugate() as r:self.near(r.toarray(),aa.conj())
    if complex_:self.near(p.vdot(p),np.vdot(aa,aa))
  with self.api.nd.from_dense(a) as p,p.as_complex() as q,q.as_real() as r:self.near(r.toarray(),a)
  with self.api.nd.from_dense([[1+2j]]) as p:
   with self.assertRaises(ValueError):p.as_real()
   with p.hermitian() as q:self.near(q.toarray(),[[1-2j]])
 def test_indexing_masks_filters_and_transactional_edits(self):
  a=np.arange(24.).reshape(2,3,4)
  with self.api.nd.from_dense(a) as p:
   for selectors,expected in (([None,[2,0,2],slice(None,None,-1)],a[:,[2,0,2],::-1]),
    ([1,None,slice(0,4,2)],a[1,:,::2]),([slice(0,0),None,None],a[:0])):
    with p.select(selectors) as q:self.near(q.toarray(),expected)
   pts=np.array([[1,0,1],[2,1,2],[3,0,3]])
   with p.gather(pts) as q:self.near(q.toarray(),a[tuple(pts)])
   mask=a%2==0
   with p.mask_select(mask) as q:self.near(q.toarray(),a[mask])
   with p.mask_axis(1,np.array([True,False,True])) as q:self.near(q.toarray(),a[:,[0,2],:])
   with p.compare('>',10.) as m:
    self.near(m.toarray(),a>10.)
    with p.filter_sparse(m) as q:self.near(q.toarray(),np.where(a>10,a,0))
   with p.filter_value('>',10.) as q:self.near(q.toarray(),np.where(a>10,a,0))
   expected=np.zeros_like(a);expected[tuple(pts)]=a[tuple(pts)]
   with p.filter_points(pts) as q:self.near(q.toarray(),expected)
   self.assertEqual(p.count_nonzero(),np.count_nonzero(a))
   p.scatter([[0,0],[1,1],[2,2]],[7.,8.]);a[0,1,2]=8.;self.near(p.toarray(),a)
   p.mask_assign(mask,2.,accumulate=True);a[mask]+=2;self.near(p.toarray(),a)
   before=p.toarray()
   with self.assertRaises(ValueError):p.scatter([[99],[0],[0]],[2.])
   self.near(p.toarray(),before)
 def test_native_assumed_rank_inputs_outputs_and_capacity_rollback(self):
  for label in ('coo_nd','coo_nd_complex'):
   group=self.groups['sparse_'+label]
   for rank in range(1,8):
    shape=(2,)+(1,)*(rank-1);a=np.array([1.,2.])*(1+2j if 'complex' in label else 1)
    with self.api.nd.from_dense(a.reshape(shape)) as p:
     r=getattr(group,label+'_from_dense')(shape,a,destination=p._handle)
     self.assertEqual(r.status,0)
     r=getattr(group,label+'_to_dense')(shape,p._handle,n_dense1=2)
     self.assertEqual(r.status,0);self.near(r.outputs['dense'],a)
     r=getattr(group,label+'_to_dense_flat')(p._handle)
     self.assertEqual(r.status,9);self.assertEqual(r.outputs['used_values_out1'],2)
     r=getattr(group,label+'_from_triplets')([2],[[3]],[1.],destination=p._handle)
     self.assertEqual(r.status,1);self.near(p.toarray().ravel(),a)
 def test_owners_threads_limits_and_empty_records(self):
  with self.api.nd.from_dense(np.arange(12.).reshape(3,4)) as p:
   with ThreadPoolExecutor(max_workers=4) as pool:
    for result in pool.map(lambda _:p.toarray(),range(12)):self.near(result,np.arange(12.).reshape(3,4))
   with self.assertRaises(ValueError):p.toarray(max_elements=1)
  self.assertFalse(p.valid)
  with self.assertRaises(ValueError):p.toarray()
  with self.api.nd.from_triplets((0,2),np.empty((2,0),dtype=int),[]) as p:self.assertEqual(p.shape,(0,2))
 def test_large_logical_shapes_limits_and_invalid_parameters(self):
  dims=(10**9,10**9)
  coordinates=np.array([[0,10**9-1],[0,10**9-1]],dtype='>i4')
  values=np.array([1.,2.],dtype='>f8')
  with self.api.nd.from_triplets(dims,coordinates,values) as p:
   coordinates[:]=0;values[:]=99
   self.assertEqual(p.get([10**9-1,10**9-1]),2.)
   self.assertEqual(p.nnz,2);self.assertEqual(p.count_nonzero(),2)
   with self.assertRaises(ValueError):p.toarray()
   with p.reshape(dims,order='F') as q:self.assertEqual(q.get([10**9-1,10**9-1]),2.)
   with p.broadcast_to((1,)+dims,max_nnz=2**40) as q:self.assertEqual(q.shape,(1,)+dims)
  with self.api.nd.from_dense([1.,0.,2.]) as p:
   with self.assertRaises(ValueError):p.compare('==',0.)
   for axes in ([0,0],[2]):
    with self.assertRaises(ValueError):p.sum(axes)
   with self.assertRaises(TypeError):p.mask_select([1,0,1])
   with self.assertRaises(ValueError):p.select([99])
   with self.assertRaises(ValueError):p.scatter([[0]],[np.nan])
   self.near(p.toarray(),[1.,0.,2.])
 def test_native_provider_programs(self):
  for name in ('test_sparse_coo','test_sparse_coo_nd','test_sparse_coo_nd_ops','test_sparse_coo_nd_complex',
   'test_sparse_coo_nd_index','test_sparse_coo_nd_edit','test_sparse_coo_nd_filter'):
   source=fixture.ROOT/('test/'+name+'.f90');exe=self.folder/(name+'.exe')
   fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],cwd=self.folder)
   fixture.run([exe],cwd=self.folder,env=self.environment)

 def test_strict_c_cpp_clients(self):
  headers=['scifort_generated_'+g+'.h' for g in GROUPS]
  text='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
  def call(group,name,**changes):
   symbol='scifort_sparse_'+name if group=='sparse_ownership' else 'scifort_'+group+'_'+name
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',text)[1])
   args=dict(handle='&a',a='a',destination='a',status='&status',dims='dims',coordinates='coords',
    values='data',n_dims1='3',n_coordinates1='3',n_coordinates2='2',n_values1='2',
    selectors='selectors',n_selectors1='3',has_keepdims='0',keepdims='0',has_max_nnz='0',
    max_nnz='INT64_MAX',n_values_out1='2',used_values_out1='&used',values_out='out',
    has_order='0',order='0',has_max_elements='0',max_elements='INT64_MAX')
   args.update(changes)
   return symbol+'('+','.join(args[n] for n in names)+');'
  owner='sparse_ownership';nd='sparse_coo_nd';index='sparse_coo_nd_index';comp='sparse_coo_nd_complex'
  lines=['\n'.join('#include "'+h+'"' for h in headers),'#include <stdint.h>',
   'int main(void){void *a=0,*b=0,*s=0,*z=0,*selectors[3];int status,used;',
   'int dims[3]={2,1,1},coords[6]={1,1,1,2,1,1};int64_t count;',
   'double data[2]={1,2},complexdata[4]={1,2,3,4},out[4];',
   call(owner,'coo_nd_create'),call(owner,'coo_nd_create',handle='&b'),
   call(nd,'coo_nd_from_triplets'),'if(status)return 1;',
   call(owner,'coo_selector_create',handle='&s'),call(index,'coo_nd_all',destination='s'),
   'if(status)return 2;','selectors[0]=s;selectors[1]=s;selectors[2]=s;',
   call(index,'coo_nd_select',destination='b'),'if(status)return 3;',
   'out[0]=1234;',call(nd,'coo_nd_to_dense_flat',a='b',n_values_out1='0'),
   'if(status!=9||used!=2||out[0]!=1234)return 4;',
   call(nd,'coo_nd_to_dense_flat',a='b'),'if(status||out[1]!=2)return 5;',
   'selectors[1]=0;',call(index,'coo_nd_select',destination='b'),'if(status!=9)return 6;',
   call(nd,'coo_nd_to_dense_flat',a='b'),'if(status||out[1]!=2)return 7;',
   'selectors[1]=s;',call(index,'coo_nd_at',index='0',destination='s'),
   'if(status)return 12;',call(index,'coo_nd_select',destination='b'),
   'if(status!=1)return 13;',call(nd,'coo_nd_to_dense_flat',a='b'),
   'if(status||out[1]!=2)return 14;',
   call('sparse_coo_nd_filter','coo_nd_count_nonzero',values_out='&count'),
   'if(status||count!=2)return 8;',call(owner,'coo_nd_complex_create',handle='&z'),
   call(comp,'coo_nd_complex_from_triplets',destination='z',values='complexdata'),
   'if(status)return 9;',call(comp,'coo_nd_complex_to_dense_flat',a='z',has_order='1',order='3',
    has_max_elements='1',max_elements='INT64_C(1099511627776)'),
   'if(status||out[1]!=2||out[3]!=4)return 10;',
   call(owner,'coo_nd_complex_destroy',handle='&z'),call(owner,'coo_selector_destroy',handle='&s'),
   call(owner,'coo_nd_destroy',handle='&b'),call(owner,'coo_nd_destroy'),
   'if(status||a||b||s||z)return 11;','return 0;}']
  source=self.folder/'sparse-coo-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
  for compiler,standard in (('gcc','c11'),('g++','c++11')):
   tool=str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler)
   if tool:
    exe=self.folder/(compiler+'-sparse-coo.exe')
    fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
     '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
    fixture.run([exe],cwd=self.folder,env=self.environment)
