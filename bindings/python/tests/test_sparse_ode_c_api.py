# SPDX-License-Identifier: MIT
"""Owned CSC records and real/complex state-dependent ODE Jacobian callbacks."""
import unittest
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import integrate,sparse
from scifort import _generated
from scifort.integrate import Integration
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


def robertson(t,y):
    transfer=1e4*y[1]*y[2]
    reaction=3e7*y[1]*y[1]
    return np.array([-.04*y[0]+transfer,.04*y[0]-transfer-reaction,reaction])


def robertson_jac(t,y):
    return sparse.csc_matrix(np.array([[-.04,1e4*y[2],1e4*y[1]],
        [.04,-1e4*y[2]-6e7*y[1],-1e4*y[1]],[0,6e7*y[1],0]]))


class SparseODETests(unittest.TestCase):
    build_label='sparse-ode'
    roots=('src/c_api/generated/quadrature_generated.f90',
           'src/c_api/generated/ode_generated.f90','src/c_api/generated/complex_ode_generated.f90')
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.real=_generated.Ode(cls.library)
        cls.complex=_generated.Complex_ode(cls.library)
        cls.api=Integration(cls.raw,ode=cls.real,complex_ode=cls.complex)

    def test_csc_record_roundtrip_validity_shapes_and_ownership(self):
        for raw in (self.real,self.complex):
            for size in (0,1,3,9):
                data=np.arange(1,size+1,dtype=float)
                if raw is self.complex:data=data+1j*np.arange(size)
                pointers=np.arange(size+1,dtype=np.int64)+1
                indices=np.arange(size,dtype=np.int64)+1
                value=raw.csc_make(size,size,pointers,indices,data)
                self.assertEqual(value.status,0)
                owner=value.outputs['handle']
                try:
                    info=raw.csc_info(owner)
                    self.assertEqual(info.status,0)
                    self.assertEqual(info.outputs['nrows'],size)
                    self.assertEqual(info.outputs['valid'],1)
                    copied=raw.csc_arrays(owner,c=size+1,i=size,z=size)
                    self.assertEqual(copied.status,0)
                    np.testing.assert_array_equal(copied.outputs['indptr'],pointers)
                    np.testing.assert_array_equal(copied.outputs['indices'],indices)
                    np.testing.assert_array_equal(copied.outputs['data'],data)
                    self.assertEqual(raw.csc_arrays(owner,c=0,i=0,z=0).status,1)
                finally:owner.close()
                owner.close()
                self.assertTrue(owner.closed)
            owner=raw.csc_make(2,2,[1],[9],[np.inf,2]).outputs['handle']
            try:
                info=raw.csc_info(owner).outputs
                self.assertEqual(info['valid'],0)
                self.assertEqual(info['index_count'],1)
                self.assertEqual(info['data_count'],2)
                copied=raw.csc_arrays(owner,c=1,i=1,z=2)
                np.testing.assert_array_equal(copied.outputs['indices'],[9])
                np.testing.assert_array_equal(copied.outputs['data'],[np.inf,2])
            finally:owner.close()

    def test_state_dependent_real_and_complex_changing_structure(self):
        times=np.array([0,1e-6,1e-4,.01,.1,1.])
        for method,complex_state in (('BDF',False),('Radau',False),('BDF',True)):
            initial=np.array([1,0,0],dtype=complex if complex_state else float)
            sizes=[]
            saved=[]
            def jac(t,y):
                self.assertFalse(y.flags.writeable)
                saved.append(y)
                value=robertson_jac(t,y)
                sizes.append(value.nnz)
                return value
            expected=integrate.solve_ivp(robertson,(0,1),initial,method=method,t_eval=times,
                jac=robertson_jac,rtol=1e-7,atol=1e-11)
            with self.api.solve_ivp(robertson,(0,1),initial,method=method,t_eval=times,
                    jac_sparse=jac,rtol=1e-7,atol=1e-11,dense_output=True) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y,expected.y,rtol=2e-5,atol=2e-9)
                self.assertGreaterEqual(len(sizes),2)
                self.assertIn(2,sizes)
                self.assertIn(7,sizes)
                self.assertEqual(result.njev,len(sizes))
                self.assertGreater(result.nlu,0)
                self.assertEqual(result.sol(.2).shape,(3,))
            np.testing.assert_array_equal(saved[0],initial)

    def test_owned_records_transfer_and_sparse_canonicalization(self):
        for raw,initial in ((self.real,[1.]),(self.complex,[1+1j])):
            owners=[]
            def jac(t,y):
                data=np.array([-2.]) if raw is self.real else np.array([-2+0j])
                owner=raw.csc_make(1,1,[1,2],[1],data).outputs['handle']
                owners.append(owner)
                return owner
            with self.api.solve_ivp(lambda t,y:-2*y,(0,1),initial,method='BDF',
                    jac_sparse=jac,rtol=1e-8,atol=1e-11) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y[:,-1],np.asarray(initial)*np.exp(-2),rtol=1e-6)
            self.assertTrue(owners)
            self.assertTrue(all(owner.closed for owner in owners))
        matrix=sparse.csc_matrix(([-1.,-1.],[0,0],[0,2]),shape=(1,1))
        original_data=matrix.data.copy()
        with self.api.solve_ivp(lambda t,y:-2*y,(0,1),[1.],method='BDF',
                jac_sparse=lambda t,y:matrix,rtol=1e-8,atol=1e-11) as result:
            self.assertTrue(result.success,result.message)
            np.testing.assert_allclose(result.y[0,-1],np.exp(-2),rtol=1e-6)
        np.testing.assert_array_equal(matrix.data,original_data)

    def test_callback_errors_invalid_candidates_and_old_constructor_regression(self):
        error=KeyboardInterrupt('dynamic CSC')
        def broken(*args):raise error
        for initial in ([1.],[1+1j]):
            for _ in range(5):
                with self.assertRaises(KeyboardInterrupt) as caught:
                    self.api.solve_ivp(lambda t,y:-y,(0,1),initial,method='BDF',jac_sparse=broken)
                self.assertIs(caught.exception,error)
            with self.assertRaises(TypeError):
                self.api.solve_ivp(lambda t,y:-y,(0,1),initial,method='BDF',jac_sparse=lambda t,y:None)
            with self.assertRaises(ValueError):
                self.api.solve_ivp(lambda t,y:-y,(0,1),initial,method='BDF',jac_sparse=broken,jac=np.eye(1))
            raw=self.complex if np.iscomplexobj(initial) else self.real
            def invalid(t,y):return raw.csc_make(1,1,[1],[7],[1]).outputs['handle']
            with self.api.solve_ivp(lambda t,y:-y,(0,1),initial,method='BDF',jac_sparse=invalid) as result:
                self.assertFalse(result.success)
            consumed=[]
            def late_failure(t,y):
                if consumed:raise error
                matrix=robertson_jac(t,y)
                owner=raw.csc_make(3,3,matrix.indptr+1,matrix.indices+1,matrix.data).outputs['handle']
                consumed.append(owner)
                return owner
            state=np.array([1,0,0],dtype=complex if np.iscomplexobj(initial) else float)
            with self.assertRaises(KeyboardInterrupt) as caught:
                self.api.solve_ivp(robertson,(0,1),state,method='BDF',jac_sparse=late_failure,
                                   rtol=1e-7,atol=1e-11)
            self.assertIs(caught.exception,error)
            self.assertEqual(len(consumed),1)
            self.assertTrue(consumed[0].closed)
        with self.api.solve_ivp(lambda t,y:-y,(0,1),[1.],method='BDF',
                jac=lambda t,y:np.array([[-1.]])) as result:
            self.assertTrue(result.success)

    def test_reentry_and_concurrent_dynamic_jacobians(self):
        nested=[]
        def outer_jac(t,y):
            if not nested:
                nested.append(True)
                with self.api.solve_ivp(lambda t,y:-y,(0,.1),[1j],method='BDF',
                        jac_sparse=lambda t,y:sparse.csc_matrix([[-1.]])) as result:
                    self.assertTrue(result.success)
            return sparse.csc_matrix([[-2.]])
        with self.api.solve_ivp(lambda t,y:-2*y,(0,.2),[1.],method='Radau',jac_sparse=outer_jac) as result:
            self.assertTrue(result.success)
        def work(item):
            complex_state=item%3==0
            rate=-np.arange(1,9,dtype=float)
            if complex_state:rate=rate+1j
            initial=np.full(8,complex(item,1) if complex_state else float(item+1))
            method='Radau' if item%3==2 else 'BDF'
            with self.api.solve_ivp(lambda t,y:rate*y,(0,.1),initial,method=method,
                    jac_sparse=lambda t,y:sparse.diags(rate,format='csc'),rtol=1e-8,atol=1e-11) as result:
                self.assertTrue(result.success,result.message)
                np.testing.assert_allclose(result.y[:,-1],initial*np.exp(.1*rate),rtol=4e-7)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))

    def test_native_exact_agreement(self):
        for prefix in ('ode','complex_ode'):
            source=ROOT/'bindings/cabi_config/tests/fixtures'/(prefix+'_sparse_native.f90')
            target=self.folder/(prefix+'-sparse-native.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            self.assertIn('native/C exact agreement passed',
                          fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/sparse_ode_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-sparse-ode.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
