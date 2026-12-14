# SPDX-License-Identifier: MIT
"""Core sparse ownership, canonical formats, mutations and C/Python agreement."""
import copy
import os
import re
import shutil
import unittest
from unittest import mock
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import sparse
from scifort import _generated
from scifort.sparse import Sparse,SPARSE_GROUPS
import test_quadrature_c_api as fixture

A=np.array([[1.,0.,2.,0.],[0.,3.,0.,4.],[5.,0.,6.,0.],[0.,7.,0.,8.]])


class SparseCoreTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in SPARSE_GROUPS)
    build_label=os.environ.get('SPARSE_BUILD_LABEL','sparse-core-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in SPARSE_GROUPS}
        cls.api=Sparse(cls.groups)

    def near(self,a,b):np.testing.assert_allclose(a,b,rtol=3e-13,atol=3e-13)

    def test_all_formats_fields_copies_and_scipy(self):
        for fmt in ('csr','csc','dia','bsr'):
            for complex_ in (False,True) if fmt in ('csr','csc') else (False,):
                values=A*(1+2j) if complex_ else A
                with self.api.from_dense(values,format=fmt,blocksize=(2,2)) as p:
                    self.assertTrue(p.valid)
                    self.assertEqual(p.shape,A.shape)
                    self.near(p.toarray(),values)
                    self.near(p.to_scipy().toarray(),values)
                    data=p.data;data[:]=99
                    self.near(p.toarray(),values)
                    with p.copy() as q:self.near(q.toarray(),values)
                    with self.api.from_scipy(p.to_scipy()) as q:self.near(q.toarray(),values)
                    with p.transpose() as q:self.near(q.toarray(),values.T)
        for fmt in ('csr','csc','dia','bsr'):
            with self.api.from_dense(np.empty((0,0)),format=fmt) as p:
                self.assertTrue(p.valid);self.assertEqual(p.toarray().shape,(0,0))
        for values in (A.astype('>f8'),np.repeat(A,2,axis=1)[:,::2]):
            with self.api.from_dense(values) as p:self.near(p.toarray(),A)

    def test_triplets_fields_and_failure_preservation(self):
        for fmt in ('csr','csc'):
            for data in ([1.,2.,3.],[1+1j,2+2j,3+3j]):
                with self.api.from_coo([0,0,1],[1,1,0],data,(2,3),format=fmt) as p:
                    expected=sparse.coo_array((data,([0,0,1],[1,1,0])),shape=(2,3)).toarray()
                    self.near(p.toarray(),expected)
                    self.assertEqual(len(p.data),2)
        with self.api.from_dense(A) as p:
            before=p.toarray()
            raw=self.groups['sparse_core']
            result=raw.csr_from_dense([[np.nan]],destination=p._handle)
            self.assertEqual(result.status,1)
            self.near(p.toarray(),before)
            f=self.groups['sparse_fields']
            result=f.csr_from_fields(4,4,[1],[1],[1.],destination=p._handle)
            self.assertEqual(result.status,1)
            self.near(p.toarray(),before)
            probe=raw.csr_to_dense(p._handle)
            self.assertEqual((probe.status,probe.outputs['used_values_out1'],probe.outputs['used_values_out2']),(9,4,4))
            arrays=raw.csr_to_coo(p._handle,n_rows1=p.nnz,n_columns1=p.nnz,n_values1=p.nnz)
            self.assertEqual(arrays.status,0)
            coo=sparse.coo_array((arrays.outputs['values'],
                (arrays.outputs['rows']-1,arrays.outputs['columns']-1)),shape=p.shape)
            self.near(coo.toarray(),A)

    def test_arithmetic_products_and_conversion_paths(self):
        with self.api.from_dense(A) as p,self.api.from_dense(A.T) as q:
            for method,expected in ((lambda:p.add(q,alpha=2.,beta=-1.),2*A-A.T),
                (lambda:p.add(p),2*A),(lambda:p.multiply(p),A*A),
                (lambda:p.matmul(q),A@A.T),(lambda:p.scale(-2),-2*A)):
                with method() as r:self.near(r.toarray(),expected)
            self.near(p.dot(np.arange(4.)),A@np.arange(4.))
            for method in (p.tocsc,p.todia,lambda:p.tobsr((2,2))):
                with method() as r:
                    self.near(r.toarray(),A)
                    with r.tocsr() as t:self.near(t.toarray(),A)
            with self.api.kron(p,p) as r:self.near(r.toarray(),np.kron(A,A))
            with self.api.kronsum(p,q) as r:self.near(r.toarray(),sparse.kronsum(sparse.csr_array(A),sparse.csr_array(A.T)).toarray())

    def test_selection_diagonals_and_transactional_mutation(self):
        with self.api.from_dense(A) as p:
            with p.select([3,0,3],[2,0]) as q:self.near(q.toarray(),A[np.ix_([3,0,3],[2,0])])
            with p.slice(slice(None,None,-1),slice(0,4,2)) as q:self.near(q.toarray(),A[::-1,::2])
            with p.slice(slice(0,0),slice(None)) as q:self.assertEqual(q.shape,(0,4))
            with p.reshape((2,8)) as q:self.near(q.toarray(),A.reshape(2,8))
            for k in (-1,0,2):
                self.near(p.diagonal(k),np.diag(A,k))
                with p.triu(k) as q:self.near(q.toarray(),np.triu(A,k))
                with p.tril(k) as q:self.near(q.toarray(),np.tril(A,k))
            self.assertEqual(p.get(0,2),2.)
            expected=A.copy();p.set(0,1,9.);expected[0,1]=9.
            p.assign([0,2],[1,3],[[2.,3.],[4.,5.]])
            expected[np.ix_([0,2],[1,3])]=[[2.,3.],[4.,5.]]
            p.assign([1],[0,2],7.);expected[1,[0,2]]=7.
            with self.api.from_dense([[3.,4.]]) as r:p.assign([3],[0,2],r)
            expected[3,[0,2]]=[3.,4.]
            p.assign_coo([0,0],[0,0],[7.,8.]);expected[0,0]=8.
            self.near(p.toarray(),expected)
            before=p.toarray()
            with self.assertRaises(ValueError):p.set(99,0,1.)
            self.near(p.toarray(),before)
            p.setdiag([1.,2.,3.,4.]);np.fill_diagonal(expected,[1.,2.,3.,4.])
            p.delete_entries([0],[1]);expected[0,1]=0.
            p.delete_rows([2]);expected=np.delete(expected,2,axis=0)
            p.delete_columns([1]);expected=np.delete(expected,1,axis=1)
            p.set(0,0,0.);expected[0,0]=0.;n=p.nnz;p.eliminate_zeros()
            self.assertLess(p.nnz,n);self.near(p.toarray(),expected)
        with self.api.eye(3,4,1) as p:self.near(p.toarray(),np.eye(3,4,k=1))
        with self.api.eye(3) as p:self.near(p.toarray(),np.eye(3))
        with self.api.diags((3,3),[0],[0,3],[1.,2.,3.]) as p:self.near(p.toarray(),np.diag([1.,2.,3.]))

    def test_block_assembly_and_omitted_blocks(self):
        with self.api.from_dense([[1.,2.]]) as p,self.api.from_dense([[3.,4.]]) as q:
            for method,expected in ((lambda:self.api.hstack([p,q]),[[1,2,3,4]]),
                (lambda:self.api.vstack([p,q]),[[1,2],[3,4]]),
                (lambda:self.api.block_diag([p,q]),[[1,2,0,0],[0,0,3,4]])):
                with method() as r:self.near(r.toarray(),expected)
            with self.api.bmat([[p,None],[None,q]],col_sizes=[2,2]) as r:
                self.near(r.toarray(),[[1,2,0,0],[0,0,3,4]])
        with self.api.block_diag([]) as p:self.assertEqual(p.shape,(0,0))
        with self.api.bmat([[None]],row_sizes=[2],col_sizes=[3]) as p:self.near(p.toarray(),np.zeros((2,3)))

    def test_complex_coo_and_optional_int64_limits(self):
        values=A*(1+2j)
        for fmt in ('csr','csc'):
            with self.api.from_dense(values,format=fmt) as p:
                self.near(p.toarray(max_elements=2**40),values)
                with mock.patch.object(p._raw(),p._label+'_to_dense',side_effect=AssertionError('allocated before limit check')):
                    with self.assertRaises(ValueError):p.toarray(max_elements=15)
                for invalid in (-1,2**63):
                    with self.assertRaises(ValueError):p.toarray(max_elements=invalid)
                for invalid in (True,.5):
                    with self.assertRaises(TypeError):p.toarray(max_elements=invalid)
                self.near(p.dot(np.arange(4.)+1j),values@(np.arange(4.)+1j))
                with p.hermitian() as q:self.near(q.toarray(),values.conj().T)
                with p.conjugate() as q:self.near(q.toarray(),values.conj())
        with self.api.from_dense(A) as p,p.as_complex() as q,q.tocoo_nd() as coo:
            self.assertTrue(coo.valid)
            with coo.copy() as r,r.tocsr() as s:self.near(s.toarray(),A)
            x=np.arange(8.).reshape(4,2)+1j
            self.near(q.dot(x),A@x)
            self.assertEqual(coo.coords.shape[0],2)

    def test_rectangular_empty_nd_records_and_block_alias(self):
        for shape in ((2,3),(0,3),(3,0)):
            a=np.arange(np.prod(shape),dtype=float).reshape(shape)
            for fmt in ('csr','csc','dia','bsr'):
                with self.api.from_dense(a,format=fmt) as p:
                    self.near(p.toarray(),a)
                    with p.transpose() as q:self.near(q.toarray(),a.T)
                    self.near(p.dot(np.ones(shape[1])),a@np.ones(shape[1]))
            for fmt in ('csr','csc'):
                with self.api.from_dense(a*(1+2j),format=fmt) as p:
                    with p.hermitian() as q:self.near(q.toarray(),a.T*(1-2j))
        fields=dict(shape=[2,3,4],coords=[[2,2],[1,1],[4,4]],data=[1+2j,3+4j])
        with self.api._from_native_fields('coo_nd_complex',fields) as p:
            self.assertTrue(p.valid);self.assertEqual(p.shape,(2,3,4))
            self.near(p.coords,[[1,1],[0,0],[3,3]])
            with p.copy() as q:self.near(q.data,[1+2j,3+4j])
            failed=self.groups['sparse_fields'].coo_nd_complex_from_fields(
                [2,3,4],[[3],[1],[1]],[9j],destination=p._handle)
            self.assertEqual(failed.status,1);self.near(p.data,[1+2j,3+4j])
        with self.api.from_dense([[1.,2.]]) as p,self.api.eye(1,2) as q:
            result=self.groups['sparse_core'].csr_block([p._handle,p._handle],
                blocks_shape=[1,2],destination=q._handle)
            self.assertEqual(result.status,0);self.near(q.toarray(),[[1.,2.,1.,2.]])
        # Raw compressed-field inputs are validated rather than silently sorted.
        noncanonical=sparse.csr_array(([1.,2.],[1,0],[0,2]),shape=(1,2))
        with self.assertRaises(ValueError):self.api.from_scipy(noncanonical)

    def test_lifetimes_copies_and_threads(self):
        source=A.copy()
        with self.api.from_dense(source) as p:
            source[:]=99
            with ThreadPoolExecutor(max_workers=4) as pool:
                result=list(pool.map(lambda _:p.toarray(),range(12)))
            for values in result:self.near(values,A)
            with self.assertRaises(TypeError):copy.copy(p)
        self.assertFalse(p.valid)
        with self.assertRaises(ValueError):p.toarray()
        p.close()

    def test_native_provider_programs(self):
        for name in ('test_sparse_matrix','test_sparse_assembly','test_sparse_block_assignment',
                     'test_sparse_csc_diagonals','test_sparse_deletion_reshape','test_sparse_kronsum'):
            source=fixture.ROOT/('test/'+name+'.f90')
            if not source.exists():raise AssertionError('missing native test '+name)
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        headers=['scifort_generated_'+g+'.h' for g in SPARSE_GROUPS]
        declarations='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)

        def call(group,name,**changes):
            symbol=('scifort_sparse_'+name if group=='sparse_ownership'
                    else 'scifort_'+group+'_'+name)
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',declarations)[1]
            names=re.findall(r'\barg_(\w+)\b',parameters)
            args=dict(handle='&a',destination='a',a='a',status='&status',dense='data',
                n_dense1='2',n_dense2='2',n_values_out1='2',n_values_out2='2',
                used_values_out1='&rows',used_values_out2='&columns',values_out='out',
                has_max_elements='0',max_elements='INT64_MAX')
            args.update(changes)
            return symbol+'('+','.join(args[n] for n in names)+');'

        owner='sparse_ownership';core='sparse_core';comp='sparse_complex'
        lines=['\n'.join('#include "'+h+'"' for h in headers),'#include <stdint.h>',
            '#include <math.h>','int main(void){',
            'void *a=0,*z=0,*d=0,*b=0;int status,rows,columns,valid;',
            'double data[4]={1,0,2,3},bad[1]={NAN},out[8];',
            'double complexdata[8]={1,2,0,0,2,4,3,6};',
            call(owner,'csr_create'),'if(status)return 1;',
            call(core,'csr_from_dense'),'if(status)return 2;',
            call(core,'valid_csr',values_out='&valid'),'if(status||!valid)return 3;',
            call(core,'csr_to_dense'),'if(status||rows!=2||columns!=2||out[2]!=2)return 4;',
            'out[0]=1234;',call(core,'csr_to_dense',n_values_out1='0',n_values_out2='0'),
            'if(status!=9||rows!=2||columns!=2||out[0]!=1234)return 5;',
            call(core,'csr_from_dense',n_dense1='1',n_dense2='1',dense='bad'),
            'if(status!=1)return 6;',call(core,'csr_to_dense'),
            'if(status||out[0]!=1||out[2]!=2)return 7;',
            call(owner,'dia_create',handle='&d'),call(core,'csr_to_dia',destination='d'),
            'if(status)return 8;',call(core,'dia_to_dense',a='d'),
            'if(status||out[3]!=3)return 9;',
            call(owner,'bsr_create',handle='&b'),
            call(core,'csr_to_bsr',destination='b',block_rows='1',block_cols='2'),
            'if(status)return 10;',call(core,'bsr_to_dense',a='b'),
            'if(status||out[2]!=2)return 11;',
            call(owner,'csr_complex_create',handle='&z'),
            call(comp,'csr_complex_from_dense',destination='z',dense='complexdata'),
            'if(status)return 12;',
            call(comp,'csr_complex_to_dense',a='z',has_max_elements='1',max_elements='INT64_MAX'),
            'if(status||out[0]!=1||out[1]!=2||out[7]!=6)return 13;',
            'out[0]=1234;',call(comp,'csr_complex_to_dense',a='z',has_max_elements='1',max_elements='3'),
            'if(status!=1||out[0]!=1234)return 14;',
            call(owner,'csr_complex_destroy',handle='&z'),
            call(owner,'bsr_destroy',handle='&b'),call(owner,'dia_destroy',handle='&d'),
            call(owner,'csr_destroy'),'if(status||a||b||d||z)return 15;','return 0;}']
        source=self.folder/'sparse-core-client.c'
        source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler)
            if tool:
                exe=self.folder/(compiler+'-sparse-core.exe')
                fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)
