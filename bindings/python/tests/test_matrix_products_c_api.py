# SPDX-License-Identifier: MIT
"""Generated typed products and borrowed block lists across native, C and Python."""
import ctypes as C
import inspect
import json
import os
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._matrix_products import PRODUCT_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class MatrixProductsTests(unittest.TestCase):
    build_label='matrix-products-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in PRODUCT_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in PRODUCT_GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.raw=cls.groups['block_diagonal']
        cls.samples=json.loads((ROOT/'bindings/cabi_config/tests/fixtures/matrix_products_samples.json').read_text())

    @staticmethod
    def decode(record,category):
        dtype={'i32':np.int32,'i64':np.int64,'r':np.float64,'c':np.complex128}[category]
        if record['complex']:
            pairs=np.asarray(record['values'],dtype=float).reshape(-1,2)
            values=pairs[:,0]+1j*pairs[:,1]
        else:values=np.asarray(record['values'],dtype=dtype)
        return values.reshape(record['shape'],order='F')

    def test_all_64_raw_overloads_and_high_level_selection(self):
        self.assertEqual(len(self.samples),64)
        for sample in self.samples:
            with self.subTest(group=sample['group']):
                ta,tb,tc=sample['types'];a=self.decode(sample['inputs']['a'],ta);b=self.decode(sample['inputs']['b'],tb)
                expected=self.decode(sample['expected'],tc)
                method=self.groups[sample['group']].khatri_rao
                args={d:value for d,value in sample['dimensions'].items() if d in inspect.signature(method).parameters}
                result=method(a,b,**args);self.assertEqual(result.status,0)
                actual=self.api.khatri_rao(a,b)
                self.assertEqual(actual.dtype,expected.dtype)
                for value in (result.outputs['c'],actual):
                    if tc.startswith('i'):np.testing.assert_array_equal(value,expected)
                    else:np.testing.assert_allclose(value,expected,atol=3e-11,rtol=3e-11)

    def test_integer_extrema_all_16_routes_and_exact_wide_values(self):
        for sample in self.samples:
            ta,tb,tc=sample['types']
            if not all(t.startswith('i') for t in (ta,tb)):continue
            dtype_a=np.dtype('int'+ta[1:]);dtype_b=np.dtype('int'+tb[1:])
            a=np.full([1]*sample['ranks'][0],np.iinfo(dtype_a).max,dtype=dtype_a)
            b=np.full([1]*sample['ranks'][1],np.iinfo(dtype_b).max,dtype=dtype_b)
            options={'p':1,**({'batch':1} if max(sample['ranks'])==3 else {})}
            result=self.groups[sample['group']].khatri_rao(a,b,**options)
            self.assertEqual(result.status,4);np.testing.assert_array_equal(result.outputs['c'],0)
            with self.assertRaises(np.linalg.LinAlgError):self.api.khatri_rao(a,b)
        a=np.array([[9007199254740993]],dtype=np.int64)
        np.testing.assert_array_equal(self.api.khatri_rao(a,np.ones((1,1),dtype=np.int64)),a)

    def test_khatri_shapes_empty_extents_layout_and_aliasing(self):
        a=np.arange(1.,7.).reshape(2,3);b=np.arange(1.,10.).reshape(3,3)
        for value in (a,a.astype('>f8'),np.repeat(a,2,axis=1)[:,::2]):
            np.testing.assert_allclose(self.api.khatri_rao(value,b),linalg.khatri_rao(a,b))
        np.testing.assert_allclose(self.api.khatri_rao(a,a),linalg.khatri_rao(a,a))
        base=np.arange(1.,13.).reshape(2,6);left=base[:,::2];right=base[:,1::2]
        np.testing.assert_allclose(self.api.khatri_rao(left,right),linalg.khatri_rao(left,right))
        self.assertEqual(self.api.khatri_rao(np.empty((0,3)),b).shape,(0,3))
        self.assertEqual(self.api.khatri_rao(np.empty((2,0)),np.empty((3,0))).shape,(6,0))
        for left,right in (([1],b),(np.zeros((2,3)),np.zeros((3,4))),
                           (np.empty((0,2,3)),b),(np.zeros((1,1,2,3)),b)):
            with self.assertRaises(ValueError):self.api.khatri_rao(left,right)
        with self.assertRaises(np.linalg.LinAlgError):self.api.khatri_rao(np.ones((2,2,3)),np.ones((3,3,3)))
        truth=np.array([[True,False],[True,True]])
        result=self.api.khatri_rao(truth,truth)
        self.assertEqual(result.dtype,np.dtype(np.int32))
        np.testing.assert_array_equal(result,linalg.khatri_rao(truth,truth))
        nonfinite=np.array([[np.nan],[np.inf],[-np.inf]])
        np.testing.assert_array_equal(self.api.khatri_rao(nonfinite,np.ones((1,1))),nonfinite)

    def test_block_constructors_all_types_and_ranks_native_query(self):
        self.assertEqual(len(self.raw._specs),14)
        for dtype,kind in ((np.int32,1),(np.int64,2),(np.float64,3),(np.complex128,4)):
            for shape in ((),(3,),(2,3),(2,2,3)):
                values=np.arange(1,np.prod(shape,dtype=int)+1,dtype=dtype).reshape(shape)
                if dtype==np.complex128:values=values+.25j*values
                if dtype==np.int64:values=values+np.int64(9007199254740993)
                handle=self.api.as_block(values)
                try:
                    rank=3 if len(shape)==3 else 2
                    info=self.raw.blocks_shape([handle],output_kind=kind,output_rank=rank)
                    self.assertEqual(info.status,0)
                    dims=info.outputs;self.assertEqual(dims['rows'],shape[-2] if len(shape)>=2 else 1)
                    self.assertEqual(dims['cols'],shape[-1] if shape else 1)
                    self.assertEqual(dims['batches'],shape[0] if len(shape)==3 else 1)
                    name={1:'i32',2:'i64',3:'real',4:'complex'}[kind]
                    options=dict(rows=dims['rows'],cols=dims['cols'])
                    if rank==3:options['batch']=dims['batches']
                    result=getattr(self.raw,f'block_diag_{name}_{rank}')([handle],**options)
                    self.assertEqual(result.status,0)
                    np.testing.assert_array_equal(result.outputs['a'],values if len(shape)>=2 else values.reshape(1,-1))
                finally:handle.close()
                self.assertTrue(handle.closed)

    def test_block_diag_heterogeneous_scalars_vectors_and_matrices(self):
        cases=((),(2,),([1,2],),([],),([],np.eye(2)),(np.empty((0,3)),np.array([2.,3.])),
               (np.array([[1,2],[3,4]],np.int32),np.array([5,6],np.int64),7),
               (np.eye(2),[3.,4.],2+3j))
        for arrays in cases:
            actual=self.api.block_diag(*arrays);expected=linalg.block_diag(*arrays)
            np.testing.assert_array_equal(actual,expected)
        large=np.array([[9007199254740993]],dtype=np.int64)
        np.testing.assert_array_equal(self.api.block_diag(large),large)
        original=np.arange(6.).reshape(2,3)
        result=self.api.block_diag(original.astype('>f8'),np.repeat(original,2,axis=1)[:,::2])
        np.testing.assert_array_equal(result,linalg.block_diag(original,original))
        nonfinite=np.array([[np.nan,np.inf],[-np.inf,0.]])
        np.testing.assert_array_equal(self.api.block_diag(nonfinite),nonfinite)
        truth=np.array([[True,False]])
        result=self.api.block_diag(truth)
        self.assertEqual(result.dtype,np.dtype(np.int32));np.testing.assert_array_equal(result,truth)

    def test_block_batch_broadcasting_and_empty_batches(self):
        for dtype in (np.int32,np.int64,np.float64,np.complex128):
            a=np.arange(4,dtype=dtype).reshape(1,2,2);b=np.arange(2,dtype=dtype).reshape(2,1,1)
            actual=self.api.block_diag(a,b,np.array([4,5],dtype=dtype))
            expected=np.stack([linalg.block_diag(a[0],b[q],np.array([4,5],dtype=dtype)) for q in range(2)])
            np.testing.assert_array_equal(actual,expected)
            self.assertEqual(self.api.block_diag(np.empty((0,2,2),dtype=dtype),1).shape,(0,3,3))
        with self.assertRaises(np.linalg.LinAlgError):self.api.block_diag(np.zeros((2,2,2)),np.zeros((3,1,1)))
        with self.assertRaises(np.linalg.LinAlgError):self.api.block_diag(np.zeros((0,2,2)),np.zeros((2,1,1)))

    def test_explicit_output_kinds_and_rejected_narrowing(self):
        for dtype in (np.int32,np.int64,np.float64,np.complex128):
            actual=self.api.block_diag(np.array([1,2],dtype=np.int64),dtype=dtype)
            self.assertEqual(actual.dtype,np.dtype(dtype));np.testing.assert_array_equal(actual,[[1,2]])
        for arrays,dtype in (((np.array([2.]),),np.int64),((np.array([2+0j]),),np.float64),
                             ((np.array([2**40],dtype=np.int64),),np.int32)):
            with self.assertRaises(np.linalg.LinAlgError):self.api.block_diag(*arrays,dtype=dtype)
        with self.assertRaises(TypeError):self.api.block_diag([1],dtype=np.float32)
        with self.assertRaises(ValueError):self.api.block_diag(np.zeros((1,1,1,1)))
        with self.assertRaises(TypeError):self.api.as_block(['text'])

    def test_owned_copies_repeated_handles_and_closed_validation(self):
        a=np.arange(4.).reshape(2,2);handle=self.api.as_block(a);expected=a.copy();a[:]=-71
        try:
            result=self.raw.block_diag_real_2([handle,handle],rows=4,cols=4)
            self.assertEqual(result.status,0)
            np.testing.assert_array_equal(result.outputs['a'],linalg.block_diag(expected,expected))
            with ThreadPoolExecutor(max_workers=4) as pool:
                results=list(pool.map(lambda q:self.raw.blocks_shape([handle,handle],output_kind=3,output_rank=2).status,range(20)))
            self.assertEqual(results,[0]*20)
        finally:handle.close()
        handle.close()
        with self.assertRaises(ValueError):self.raw.blocks_shape([handle],output_kind=3,output_rank=2)
        with self.assertRaises(TypeError):self.raw.blocks_shape([None],output_kind=3,output_rank=2)

    def test_raw_geometry_errors_constructor_rejection_and_output_contracts(self):
        result=self.raw.block_real([1.,2.],input_rank=0,batches=1,rows=1,cols=1)
        self.assertEqual(result.status,1);self.assertIsNone(result.outputs['handle'])
        handle=self.api.as_block(np.eye(2))
        try:
            for kind,rank in ((0,2),(5,2),(3,1),(3,4)):
                result=self.raw.blocks_shape([handle],output_kind=kind,output_rank=rank)
                self.assertEqual(result.status,1);self.assertEqual(result.outputs,dict(rows=0,cols=0,batches=0))
            out=np.full((1,1),-71.,order='F')
            result=self.raw.block_diag_real_2([handle],rows=1,cols=1,out={'a':out})
            self.assertEqual(result.status,1);np.testing.assert_array_equal(out,0)
            out=np.full((1,1),-71+2j,order='F')
            result=self.raw.block_diag_complex_2([handle],rows=1,cols=1,out={'a':out})
            self.assertEqual(result.status,1);np.testing.assert_array_equal(out,-71+2j)
        finally:handle.close()

    def test_temporary_owners_close_after_success_and_failure(self):
        original=self.api.as_block;created=[]
        def track(a):
            handle=original(a);created.append(handle);return handle
        self.api.as_block=track
        try:
            self.api.block_diag(np.eye(2),[1.,2.]);self.assertTrue(all(h.closed for h in created))
            created.clear()
            with self.assertRaises(np.linalg.LinAlgError):self.api.block_diag(np.eye(2),dtype=np.int64)
            self.assertTrue(all(h.closed for h in created));created.clear()
            with self.assertRaises(ValueError):self.api.block_diag(np.eye(2),np.array([2**63],dtype=np.uint64))
            self.assertTrue(all(h.closed for h in created))
        finally:self.api.as_block=original

    def test_original_native_and_geometry_programs(self):
        for name in ('test_linalg_block_diag_khatri_rao','test_linalg_khatri_rao_overflow','test_linalg_block_diag_shape'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement_all_78_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_products_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
        self.assertIn('78 product/block methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients_all_78_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_products_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:continue
            target=self.folder/(compiler+'-products.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                         self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            self.assertIn('78 product/block methods',fixture.run([target],cwd=self.folder,env=self.environment))
