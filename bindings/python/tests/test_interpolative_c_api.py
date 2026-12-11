# SPDX-License-Identifier: MIT
"""Generated dense ID/SVD interfaces, capacities, reconstruction and native agreement."""
import inspect
import json
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._interpolative import INTERPOLATIVE_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class InterpolativeTests(unittest.TestCase):
    build_label='interpolative-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in INTERPOLATIVE_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in INTERPOLATIVE_GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.samples=json.loads((ROOT/'bindings/cabi_config/tests/fixtures/interpolative_samples.json').read_text())

    @staticmethod
    def decode(record):
        if record['category']=='c':
            values=np.asarray(record['values']).reshape(-1,2);values=values[:,0]+1j*values[:,1]
        else:values=np.asarray(record['values'],dtype=np.int32 if record['category']=='i' else float)
        return values.reshape(record['shape'],order='F')

    def assert_svd(self,u,s,v,expected):
        np.testing.assert_allclose((u*s)@v.conj().T,expected,atol=3e-9,rtol=3e-9)
        np.testing.assert_allclose(u.conj().T@u,np.eye(s.size),atol=3e-9)
        np.testing.assert_allclose(v.conj().T@v,np.eye(s.size),atol=3e-9)
        self.assertTrue(np.all(s>=0));self.assertTrue(np.all(np.diff(s)<=3e-12))

    def test_all_24_generated_methods(self):
        self.assertEqual(len(self.samples),24)
        for sample in self.samples:
            with self.subTest(group=sample['group'],method=sample['method']):
                method=getattr(self.groups[sample['group']],sample['method'])
                options=dict(sample['options']);parameters=inspect.signature(method).parameters
                options.update({k:v for k,v in sample['dimensions'].items() if k in parameters})
                inputs={k:self.decode(v) for k,v in sample['inputs'].items()}
                result=method(**inputs,**options);self.assertEqual(result.status,0)
                out=result.outputs;original=self.decode(sample['original'])
                for key,value in sample['expected'].items():np.testing.assert_allclose(out[key],self.decode(value),atol=3e-9)
                if 'u' in out:self.assert_svd(out['u'],out['s'],out['v'],original)
                elif 'idx' in out and 'proj' in out:
                    k=out.get('k',2);indices=out['idx']-1;proj=out['proj'][:k,:5-k]
                    answer=self.api.reconstruct_matrix_from_id(original[:,indices[:k]],indices,proj)
                    np.testing.assert_allclose(answer,original,atol=3e-9,rtol=3e-9)
                    np.testing.assert_array_equal(np.sort(indices),np.arange(5))

    def test_fixed_and_adaptive_rank_reconstruction_and_svd(self):
        rng=np.random.default_rng(97)
        for z in (False,True):
            for m,n in ((5,7),(7,5),(4,4)):
                left=rng.normal(size=(m,2));right=rng.normal(size=(2,n))
                if z:left=left+.2j*rng.normal(size=left.shape);right=right+.3j*rng.normal(size=right.shape)
                a=left@right
                for randomized in (False,True):
                    options=dict(seed=17,oversampling=2) if randomized else {}
                    for target in (2,1e-10):
                        result=self.api.interp_decomp(a,target,rand=randomized,**options)
                        if isinstance(target,int):k=target;idx,proj=result
                        else:k,idx,proj=result
                        self.assertEqual(k,2);self.assertEqual(proj.shape,(k,n-k))
                        np.testing.assert_array_equal(np.sort(idx),np.arange(n))
                        b=self.api.reconstruct_skel_matrix(a,k,idx)
                        p=self.api.reconstruct_interp_matrix(idx,proj)
                        np.testing.assert_allclose(b@p,a,atol=3e-9,rtol=3e-9)
                        approx=self.api.reconstruct_matrix_from_id(b,idx,proj)
                        np.testing.assert_allclose(approx,a,atol=3e-9,rtol=3e-9)
                        self.assert_svd(*self.api.id_to_svd(b,idx,proj),a)
                        u,s,v=self.api.interpolative_svd(a,target,rand=randomized,**options)
                        self.assert_svd(u,s,v,a)
                        np.testing.assert_allclose(s,linalg.svdvals(a)[:2],atol=3e-9,rtol=3e-9)

    def test_frobenius_tolerance_and_nonmaximal_approximations(self):
        rng=np.random.default_rng(101)
        for z in (False,True):
            a=rng.normal(size=(7,5))
            if z:a=a+.25j*rng.normal(size=a.shape)
            for randomized in (False,True):
                options=dict(seed=123) if randomized else {}
                for eps in (0.,.25,.8):
                    k,idx,proj=self.api.interp_decomp(a,eps,rand=randomized,**options)
                    b=self.api.reconstruct_skel_matrix(a,k,idx)
                    approx=self.api.reconstruct_matrix_from_id(b,idx,proj)
                    self.assertLessEqual(np.linalg.norm(a-approx),(eps+3e-9)*np.linalg.norm(a))
                    u,s,v=self.api.interpolative_svd(a,eps,rand=randomized,**options)
                    self.assertLessEqual(np.linalg.norm(a-(u*s)@v.conj().T),(eps+3e-9)*np.linalg.norm(a))
                idx,proj=self.api.interp_decomp(a,1,rand=randomized,**options)
                b=self.api.reconstruct_skel_matrix(a,1,idx)
                approx=self.api.reconstruct_matrix_from_id(b,idx,proj)
                self.assertEqual(np.linalg.matrix_rank(approx),1)
                self.assert_svd(*self.api.id_to_svd(b,idx,proj),approx)

    def test_empty_extents_zero_and_full_rank(self):
        for z in (False,True):
            for shape in ((0,0),(0,3),(3,0),(3,4),(4,3)):
                a=np.zeros(shape,dtype=complex if z else float);m,n=shape
                for randomized in (False,True):
                    for target in (0,min(shape),1e-9):
                        result=self.api.interp_decomp(a,target,rand=randomized)
                        k=target if isinstance(target,int) else result[0]
                        idx,proj=result if isinstance(target,int) else result[1:]
                        self.assertEqual(proj.shape,(k,n-k))
                        b=self.api.reconstruct_skel_matrix(a,k,idx)
                        np.testing.assert_array_equal(self.api.reconstruct_matrix_from_id(b,idx,proj),a)
                        self.assert_svd(*self.api.interpolative_svd(a,target,rand=randomized),a)
                if n:
                    k,idx,proj=self.api.interp_decomp(a,1e-9,rand=False)
                    self.assertEqual(k,0);np.testing.assert_array_equal(idx,np.arange(n))

    def test_local_seed_defaults_extrema_and_repeatability(self):
        rng=np.random.default_rng(103);a=rng.normal(size=(6,5))
        for method in (self.api.interp_decomp,self.api.interpolative_svd):
            for target in (2,.2):
                first=method(a,target,rand=True)
                second=method(a,target,rand=True,seed=20261110,oversampling=8)
                for one,two in zip(first,second):np.testing.assert_array_equal(one,two)
                for seed in (-(2**63),2**63-1):
                    first=method(a,target,rand=True,seed=seed,oversampling=2**31-1)
                    second=method(a,target,rand=True,seed=seed,oversampling=2**31-1)
                    for one,two in zip(first,second):np.testing.assert_array_equal(one,two)
        with self.assertRaises((ValueError,OverflowError)):self.api.interp_decomp(a,2,seed=2**63)
        with self.assertRaises(np.linalg.LinAlgError):self.api.interp_decomp(a,2,oversampling=-1)

    def test_adaptive_capacity_required_rank_and_failure_publication(self):
        a=np.diag([3.,2.,0.]);cap=1
        for category in ('real','complex'):
            raw=self.groups['id_adaptive_'+category];matrix=a.astype(complex) if category=='complex' else a
            for randomized in (False,True):
                prefix='randomized_' if randomized else '';options=dict(seed=17) if randomized else {}
                method=getattr(raw,prefix+'interp_decomp_tol')
                out=np.full((cap,3),-71+2j if category=='complex' else -71.,order='F')
                result=method(matrix,1e-10,cap=cap,**options,out={'proj':out})
                self.assertEqual(result.status,9);self.assertEqual(result.outputs['k'],2)
                np.testing.assert_array_equal(result.outputs['idx'],0)
                np.testing.assert_array_equal(out,-71+2j if category=='complex' else 0)
                result=method(matrix,1e-10,cap=3,**options)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs['k'],2)
                np.testing.assert_array_equal(result.outputs['proj'][2:,:],0)
                np.testing.assert_array_equal(result.outputs['proj'][:,1:],0)
                svd=getattr(raw,prefix+'interpolative_svd_tol')
                result=svd(matrix,1e-10,cap=cap,**options)
                self.assertEqual(result.status,9);self.assertEqual(result.outputs['k'],2)
                result=svd(matrix,1e-10,cap=3,**options)
                self.assertEqual(result.status,0)
                np.testing.assert_array_equal(result.outputs['s'][2:],0)
                np.testing.assert_array_equal(result.outputs['u'][:,2:],0)
                np.testing.assert_array_equal(result.outputs['v'][:,2:],0)
                self.assert_svd(result.outputs['u'][:,:2],result.outputs['s'][:2],result.outputs['v'][:,:2],matrix)

    def test_layouts_aliasing_invalid_parameters_and_permutations(self):
        a=np.arange(20.).reshape(4,5)
        for array in (a,a.astype('>f8'),np.repeat(a,2,axis=1)[:,::2]):
            idx,proj=self.api.interp_decomp(array,2,rand=False)
            b=self.api.reconstruct_skel_matrix(array,2,idx)
            np.testing.assert_allclose(self.api.reconstruct_matrix_from_id(b,idx,proj),a,atol=3e-9)
        storage=np.arange(1.,13.);before=storage.copy();b=storage[:8].reshape(4,2,order='F');proj=storage[4:10].reshape(2,3,order='F')
        expected=b.copy()@np.concatenate([np.eye(2),proj.copy()],axis=1)
        answer=self.api.reconstruct_matrix_from_id(b,np.arange(5),proj)
        np.testing.assert_allclose(answer,expected);np.testing.assert_array_equal(storage,before)
        for value in (-1,6):
            with self.assertRaises(ValueError):self.api.interp_decomp(a,value)
        for value in (True,'2',2j):
            with self.assertRaises(TypeError):self.api.interp_decomp(a,value)
        for value in (-.1,1.,np.nan,np.inf):
            with self.assertRaises(np.linalg.LinAlgError):self.api.interp_decomp(a,value)
        with self.assertRaises(TypeError):self.api.interp_decomp(a,2,rand=1)
        with self.assertRaises(ValueError):self.api.interp_decomp(a,2,rand=False,seed=1)
        with self.assertRaises(np.linalg.LinAlgError):self.api.interp_decomp(a*np.nan,2)
        for idx in ([0,0,2,3,4],[-1,1,2,3,4],[0,1,2,3,2**63-1]):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.reconstruct_skel_matrix(a,2,idx)
        raw=self.groups['id_fixed_real'];idx=np.full(5,-71,dtype=np.int32);proj=np.full((2,4),-71.,order='F')
        result=raw.interp_decomp(a,2,tail=4,out={'idx':idx,'proj':proj})
        self.assertEqual(result.status,9);np.testing.assert_array_equal(idx,-71);np.testing.assert_array_equal(proj,-71)

    def test_native_exact_all_24_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/interpolative_native.f90';target=self.folder/'interpolative-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
        self.assertIn('24 interpolative methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_native_and_dependent_operator_programs(self):
        for name in ('test_linalg_interpolative','test_linalg_interpolative_random','test_linalg_interpolative_svd',
                     'test_linalg_interpolative_svd_random','test_linalg_interpolative_operator','test_linalg_interpolative_svd_operator',
                     'test_linalg_interpolative_seed_bounds'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            extra=[ROOT/'src/linalg_interpolative_operator.f90'] if 'operator' in name or 'seed_bounds' in name else []
            if name in ('test_linalg_interpolative_svd_operator','test_linalg_interpolative_seed_bounds'):extra.append(ROOT/'src/linalg_interpolative_svd_operator.f90')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,*extra,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients_all_24_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/interpolative_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:continue
            target=self.folder/(compiler+'-interpolative.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,self.path,
                         *(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            self.assertIn('24 interpolative methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_concurrent_independent_calls(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/interpolative_concurrent.py'
        result=fixture.run(['python',source,ROOT/'bindings/python',self.path],cwd=self.folder,env=self.environment)
        self.assertIn('Concurrent dense interpolative calls: PASS',result)
