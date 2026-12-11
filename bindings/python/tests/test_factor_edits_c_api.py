# SPDX-License-Identifier: MIT
"""Generated LDL/RQ and QR edits: geometry, reconstruction and native/C agreement."""
import inspect
import json
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._factor_edits import FACTOR_EDIT_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class FactorEditsTests(unittest.TestCase):
    build_label='factor-edits-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in FACTOR_EDIT_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in FACTOR_EDIT_GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.samples=json.loads((ROOT/'bindings/cabi_config/tests/fixtures/factor_edits_samples.json').read_text())

    @staticmethod
    def decode(record):
        if record['complex']:
            data=np.asarray(record['values'],dtype=float).reshape(-1,2)
            values=data[:,0]+1j*data[:,1]
        else:values=np.asarray(record['values'],dtype=float)
        return values.reshape(record['shape'],order='F')

    def factor_check(self,q,r,a,tol=3e-10):
        np.testing.assert_allclose(q@r,a,atol=tol,rtol=tol)
        np.testing.assert_allclose(q.conj().T@q,np.eye(q.shape[1]),atol=tol,rtol=tol)

    def test_all_20_raw_typed_methods(self):
        self.assertEqual(len(self.samples),20)
        for sample in self.samples:
            with self.subTest(group=sample['group'],method=sample['method']):
                method=getattr(self.groups[sample['group']],sample['method'])
                values={arg:self.decode(value) for arg,value in sample['inputs'].items()}
                options=dict(sample['options']);parameters=inspect.signature(method).parameters
                options.update({d:v for d,v in sample['dimensions'].items() if d in parameters})
                result=method(**values,**options);self.assertEqual(result.status,0)
                out=result.outputs;expected=self.decode(sample['expected'])
                if sample['method']=='ldl':
                    np.testing.assert_allclose(out['lu']@out['d']@out['lu'].conj().T,expected,atol=3e-10)
                    np.testing.assert_array_equal(np.sort(out['perm']),np.arange(1,expected.shape[0]+1))
                elif sample['method']=='rq':
                    np.testing.assert_allclose(out['r']@out['q'],expected,atol=3e-10)
                    np.testing.assert_allclose(out['q']@np.swapaxes(out['q'].conj(),-1,-2),
                                               np.broadcast_to(np.eye(out['q'].shape[-2]),out['q'].shape[:-2]+(out['q'].shape[-2],)*2),atol=3e-10)
                elif sample['method']=='rq_r':
                    r=out['r'];adj=lambda a:np.swapaxes(a.conj(),-1,-2)
                    np.testing.assert_allclose(r@adj(r),expected@adj(expected),atol=3e-10)
                else:self.factor_check(out['qnew'],out['rnew'],expected)

    def test_ldl_real_complex_upper_lower_and_symmetric_modes(self):
        rng=np.random.default_rng(17)
        for complex_values in (False,True):
            for hermitian in ((True,False) if complex_values else (True,)):
                for n in (0,1,2,5):
                    data=rng.normal(size=(n,n))
                    if complex_values:data=data+1j*rng.normal(size=(n,n))
                    adjoint=lambda x:x.conj().T if hermitian else x.T
                    a=data+adjoint(data)
                    for lower in (False,True):
                        lu,d,p=self.api.ldl(a,lower=lower,hermitian=hermitian)
                        np.testing.assert_allclose(lu@d@adjoint(lu),a,atol=3e-10,rtol=3e-10)
                        np.testing.assert_array_equal(np.sort(p),np.arange(n))
                        triangular=lu[p,:]
                        np.testing.assert_allclose(triangular,np.tril(triangular) if lower else np.triu(triangular),atol=3e-10)
                        if n:
                            ref_l,ref_d,_=linalg.ldl(a,lower=lower,hermitian=hermitian)
                            np.testing.assert_allclose(ref_l@ref_d@adjoint(ref_l),lu@d@adjoint(lu),atol=3e-10)
        for a in (np.zeros((3,3)),np.array([[0.,1.],[1.,0.]]),np.diag([2.,0.,-1.])):
            lu,d,p=self.api.ldl(a);np.testing.assert_allclose(lu@d@lu.T,a,atol=3e-12)

    def test_ldl_selected_triangle_and_invalid_inputs(self):
        a=np.array([[2.,np.nan],[1.,-3.]])
        lu,d,_=self.api.ldl(a);np.testing.assert_allclose(lu@d@lu.T,[[2,1],[1,-3]],atol=3e-12)
        lu,d,_=self.api.ldl(a.T,lower=False);np.testing.assert_allclose(lu@d@lu.T,[[2,1],[1,-3]],atol=3e-12)
        for bad in (np.diag([np.nan,1.]),np.diag([np.inf,1.]),np.diag([1+1j,2+0j])):
            with self.assertRaises(np.linalg.LinAlgError):self.api.ldl(bad)
        with self.assertRaises(ValueError):self.api.ldl(np.zeros((2,3)))
        with self.assertRaises(TypeError):self.api.ldl(np.eye(2),lower=1)

    def test_rq_all_geometries_modes_batches_and_phase_independent_references(self):
        rng=np.random.default_rng(19)
        for complex_values in (False,True):
            for m,n in ((0,0),(0,3),(3,0),(1,4),(4,1),(2,4),(4,2),(3,3)):
                a=rng.normal(size=(m,n))
                if complex_values:a=a+1j*rng.normal(size=(m,n))
                for mode in ('full','economic'):
                    r,q=self.api.rq(a,mode)
                    h=n if mode=='full' else min(m,n)
                    self.assertEqual(r.shape,(m,h));self.assertEqual(q.shape,(h,n))
                    np.testing.assert_allclose(r@q,a,atol=3e-10)
                    np.testing.assert_allclose(q@q.conj().T,np.eye(h),atol=3e-10)
                    batch=np.stack([a,2*a]);rb,qb=self.api.rq(batch,mode)
                    np.testing.assert_allclose(rb@qb,batch,atol=3e-10)
                    if m and n:
                        ref_r,ref_q=linalg.rq(a,mode=mode)
                        np.testing.assert_allclose(ref_r@ref_q,r@q,atol=3e-10)
                only_r=self.api.rq(a,'r');self.assertEqual(only_r.shape,(m,n))
                np.testing.assert_allclose(only_r@only_r.conj().T,a@a.conj().T,atol=3e-10)
                rb=self.api.rq(np.stack([a,2*a]),'r')
                np.testing.assert_allclose(rb@np.swapaxes(rb.conj(),-1,-2),
                                           np.stack([a@a.conj().T,4*a@a.conj().T]),atol=3e-10)
        with self.assertRaises(ValueError):self.api.rq(np.empty((0,2,3)))
        with self.assertRaises(ValueError):self.api.rq(np.eye(2),'raw')
        for mode in ('full','economic','r'):
            with self.assertRaises(np.linalg.LinAlgError):self.api.rq(np.array([[np.nan]]),mode,check_finite=False)

    def test_qr_rank_one_rank_k_zero_rank_and_mixed_complex_updates(self):
        rng=np.random.default_rng(21)
        for complex_values in (False,True):
            for m,n in ((4,2),(2,4),(3,3)):
                a=rng.normal(size=(m,n))
                if complex_values:a=a+1j*rng.normal(size=(m,n))
                for mode in ('full','economic'):
                    q,r=linalg.qr(a,mode=mode)
                    for rank in (0,1,2):
                        u=rng.normal(size=(m,rank));v=rng.normal(size=(n,rank))
                        if complex_values:u=u+.25j*u;v=v-.125j*v
                        qn,rn=self.api.qr_update(q,r,u,v)
                        self.factor_check(qn,rn,a+u@v.conj().T)
                        if rank==0:
                            np.testing.assert_array_equal(qn,q);np.testing.assert_array_equal(rn,r)
                        if rank==1:
                            qn,rn=self.api.qr_update(q,r,u[:,0],v[:,0]);self.factor_check(qn,rn,a+u@v.conj().T)
        q,r=linalg.qr(np.arange(8.).reshape(4,2)+np.eye(4,2),mode='economic')
        u=np.arange(4.)+.2j;v=np.array([.1,.2])
        qn,rn=self.api.qr_update(q,r,u,v);self.factor_check(qn,rn,q@r+np.outer(u,v.conj()))

    def test_qr_insert_vectors_blocks_zero_edits_and_dependent_columns(self):
        rng=np.random.default_rng(23)
        for complex_values in (False,True):
            a=rng.normal(size=(4,2))
            if complex_values:a=a+.3j*rng.normal(size=a.shape)
            for mode in ('full','economic'):
                q,r=linalg.qr(a,mode=mode)
                for which in ('row','col'):
                    for count in (0,1,2):
                        u=rng.normal(size=(count,2) if which=='row' else (4,count))
                        if complex_values:u=u+.25j*u
                        for k in (0,4 if which=='row' else 2):
                            axis=0 if which=='row' else 1
                            before=a[:k,:] if axis==0 else a[:,:k]
                            after=a[k:,:] if axis==0 else a[:,k:]
                            expected=np.concatenate([before,u,after],axis=axis)
                            qn,rn=self.api.qr_insert(q,r,u,k,which)
                            self.factor_check(qn,rn,expected)
                            if count==1:
                                vector=u[0] if which=='row' else u[:,0]
                                qn,rn=self.api.qr_insert(q,r,vector,k,which)
                                self.factor_check(qn,rn,expected)
                qn,rn=self.api.qr_insert(q,r,a[:,0],1,which='col')
                self.factor_check(qn,rn,np.concatenate([a[:,:1],a[:,:1],a[:,1:]],axis=1))

    def test_qr_delete_counts_absence_and_entire_axes(self):
        rng=np.random.default_rng(29)
        for complex_values in (False,True):
            a=rng.normal(size=(4,3))
            if complex_values:a=a+.3j*rng.normal(size=a.shape)
            for mode in ('full','economic'):
                q,r=linalg.qr(a,mode=mode)
                for which,axis in (('row',0),('col',1)):
                    for p,k in ((None,0),(1,a.shape[axis]-1),(2,1),(a.shape[axis],0)):
                        count=1 if p is None else p
                        qn,rn=self.api.qr_delete(q,r,k,p,which)
                        expected=np.delete(a,np.arange(k,k+count),axis=axis)
                        self.factor_check(qn,rn,expected)
        q,r=linalg.qr(np.eye(3))
        for k,p in ((2**31-1,2**31-1),(-1,1),(0,0),(0,4)):
            with self.assertRaises(ValueError):self.api.qr_delete(q,r,k,p)

    def test_layouts_aliasing_invalid_parameters_and_raw_buffer_contracts(self):
        q=np.eye(3);r=np.diag([2.,3.,4.]);u=np.array([.1,.2,.3]);v=np.array([.3,.2,.1])
        for qa in (q,q.astype('>f8'),np.repeat(q,2,axis=1)[:,::2]):
            qn,rn=self.api.qr_update(qa,r,u,v);self.factor_check(qn,rn,q@r+np.outer(u,v))
        qn,rn=self.api.qr_update(q,q,u,u);self.factor_check(qn,rn,q+np.outer(u,u))
        with self.assertRaises(TypeError):self.api.qr_insert(q,r,u,True)
        with self.assertRaises(ValueError):self.api.qr_insert(q,r,u,4)
        with self.assertRaises(ValueError):self.api.qr_update(q,r,u,v[:,None])
        with self.assertRaises(ValueError):self.api.qr_insert(q,r,u,0,'bad')
        with self.assertRaises(np.linalg.LinAlgError):self.api.qr_update(q,r,u,np.full(3,np.nan))
        raw=self.groups['qr_edit_real_vector']
        out=raw.qr_delete(q,r,2**31-1,p=2**31-1,which='row',mnew=3,hnew=3,nnew=3)
        self.assertEqual(out.status,1);np.testing.assert_array_equal(out.outputs['qnew'],0)
        zraw=self.groups['qr_edit_complex_vector'];qz=q.astype(complex);rz=r.astype(complex)
        buffers={name:np.full((3,3),-71+2j,order='F') for name in ('qnew','rnew')}
        result=zraw.qr_delete(qz,rz,2**31-1,p=2**31-1,which='col',mnew=3,hnew=3,nnew=3,out=buffers)
        self.assertEqual(result.status,1)
        for a in buffers.values():np.testing.assert_array_equal(a,-71+2j)

    def test_native_exact_agreement_all_20_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/factor_edits_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
        self.assertIn('20 factor/edit methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_native_programs_and_safe_range_regression(self):
        for name in ('test_linalg_ldl','test_linalg_rq','test_linalg_qr_updates','test_linalg_qr_delete_range'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients_all_20_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/factor_edits_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:continue
            target=self.folder/(compiler+'-factor-edits.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                         self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            self.assertIn('20 factor/edit methods',fixture.run([target],cwd=self.folder,env=self.environment))
