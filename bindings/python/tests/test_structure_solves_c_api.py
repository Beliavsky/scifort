# SPDX-License-Identifier: MIT
"""Generated structural inspection, band reductions and LDL solve integration."""
import inspect
import json
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._structure_solves import STRUCTURE_SOLVE_GROUPS
from build_library import ROOT,run_compiler,PLAN
import test_quadrature_c_api as fixture


class StructureSolvesTests(unittest.TestCase):
    build_label='structure-solves-interface'
    roots=('src/c_api/generated/quadrature_generated.f90','src/c_api/generated/ldl_real_generated.f90',
           'src/c_api/generated/ldl_complex_generated.f90',PLAN['modules']['scifort_linalg_diagsvd'])+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in STRUCTURE_SOLVE_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in STRUCTURE_SOLVE_GROUPS}
        cls.groups.update(ldl_real=_generated.Ldl_real(cls.library),ldl_complex=_generated.Ldl_complex(cls.library))
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)
        cls.samples=json.loads((ROOT/'bindings/cabi_config/tests/fixtures/structure_solves_samples.json').read_text())

    @staticmethod
    def decode(record):
        cat=record['category'];values=record['values']
        if cat=='c':
            values=np.asarray(values).reshape(-1,2);values=values[:,0]+1j*values[:,1]
        else:values=np.asarray(values,dtype={'i':np.int32,'i32':np.int32,'i64':np.int64,'r':float,'l':bool}[cat])
        return values.reshape(record['shape'],order='F')

    def test_all_34_raw_methods(self):
        self.assertEqual(len(self.samples),34)
        for sample in self.samples:
            with self.subTest(group=sample['group'],method=sample['method']):
                method=getattr(self.groups[sample['group']],sample['method'])
                args={k:self.decode(v) for k,v in sample['inputs'].items()}
                options=dict(sample['options']);params=inspect.signature(method).parameters
                options.update({d:v for d,v in sample['dimensions'].items() if d in params})
                if sample['method']=='band_to_tridiagonal':options['want_q']=1
                result=method(**args,**options);self.assertEqual(result.status,0)
                for key,record in sample['expected'].items():
                    np.testing.assert_allclose(result.outputs[key],self.decode(record),atol=3e-10,rtol=3e-10)
                if 'result_value' in result.outputs:
                    flag=result.outputs['result_value']
                    if np.ndim(flag):self.assertEqual(flag.dtype,np.dtype(bool))
                    else:self.assertIsInstance(flag,bool)

    def test_structural_types_exact_int64_batches_and_rectangles(self):
        for dtype in (np.int32,np.int64,np.float64,np.complex128):
            for shape in ((0,0),(0,3),(3,0),(1,4),(4,1),(3,3),(3,5),(5,3)):
                a=np.zeros(shape,dtype=dtype)
                if min(shape)>1:
                    a[-2,0]=2;a[0,-2]=3
                expected=self.api.bandwidth(a)
                actual=self.api.bandwidth(np.stack([a,a]))
                for one,many in zip(expected,actual):np.testing.assert_array_equal(many,[one,one])
                if shape[0]==shape[1]:
                    n=shape[0];s=np.eye(n,dtype=dtype)
                    self.assertTrue(self.api.issymmetric(s));self.assertTrue(self.api.ishermitian(s))
                    for method in ('issymmetric','ishermitian'):
                        np.testing.assert_array_equal(getattr(self.api,method)(np.stack([s,s])),[True,True])
        a=np.array([[0,9007199254740993],[9007199254740994,0]],dtype=np.int64)
        self.assertFalse(self.api.issymmetric(a,atol=100,rtol=1))
        self.assertFalse(self.api.ishermitian(a,atol=100,rtol=1))
        np.testing.assert_array_equal(self.api.issymmetric(np.stack([a,a.T])),[False,False])
        c=np.array([[1,1+.2j],[1-.2j,2]])
        self.assertTrue(self.api.ishermitian(c));self.assertFalse(self.api.issymmetric(c))
        self.assertEqual(self.api.bandwidth(np.ones((1,5))),(0,0))
        # Preserve the native SciPy-1.17 rectangular last-row/column convention.
        self.assertEqual(self.api.bandwidth(np.ones((3,5))),(2,4))
        self.assertEqual(self.api.bandwidth(np.ones((5,3))),(4,2))
        for shape in ((3,5),(5,3)):
            edge=np.zeros(shape);edge[-1,-1]=1
            self.assertEqual(self.api.bandwidth(edge),(0,0))

    def test_symmetry_tolerances_nonfinite_and_shape_errors(self):
        a=np.array([[1,1.0001],[1,2.]])
        self.assertFalse(self.api.issymmetric(a));self.assertTrue(self.api.issymmetric(a,atol=.001))
        self.assertTrue(self.api.ishermitian(a,rtol=.001))
        for method in (self.api.issymmetric,self.api.ishermitian):
            for tolerance in (-1,np.nan,np.inf):
                with self.assertRaises(np.linalg.LinAlgError):method(a,atol=tolerance)
            with self.assertRaises(ValueError):method(np.ones((2,3)))
            with self.assertRaises(ValueError):method(np.empty((0,2,2)))
        # Native exact transpose-symmetry ignores real diagonal NaNs.
        diagonal=np.diag([np.nan,1.])
        self.assertTrue(self.api.issymmetric(diagonal))
        self.assertFalse(self.api.issymmetric(diagonal,atol=1e-10))
        self.assertTrue(self.api.issymmetric([[np.inf,2],[2,3]]))
        self.assertFalse(self.api.ishermitian([[1,np.nan],[np.nan,2]]))
        self.assertTrue(self.api.issymmetric(np.array([[1,2],[2,3]],dtype='>f8')))
        raw=self.groups['matrix_inspect_r_batch']
        out=np.full(2,-71,dtype=np.int32)
        result=raw.issymmetric(np.stack([a,a]),atol=-1,out={'result_value':out})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(out,[0,0])
        np.testing.assert_array_equal(result.outputs['result_value'],[False,False])

    def test_indefinite_solve_and_ldl_reuse_all_modes(self):
        rng=np.random.default_rng(83)
        for complex_values in (False,True):
            for hermitian in (False,True):
                for lower in (False,True):
                    for n in (0,2,5):
                        a=rng.normal(size=(n,n))
                        if complex_values:a=a+.2j*rng.normal(size=a.shape)
                        a=a+(a.conj().T if hermitian else a.T)
                        if n:a+=np.diag(np.linspace(-3,4,n))
                        if n==2:a=np.array([[0,1-.2j],[1+.2j,0]]) if complex_values and hermitian else np.array([[0,1],[1,0]],dtype=a.dtype)
                        lu,d,perm=self.api.ldl(a,lower,hermitian)
                        for nrhs in (0,1,3):
                            x=rng.normal(size=(n,nrhs))
                            if complex_values:x=x+.3j*rng.normal(size=x.shape)
                            b=a@x
                            direct=self.api.solve_indefinite(a,b,lower,hermitian)
                            reused=self.api.ldl_solve(lu,d,perm,b,lower,hermitian)
                            np.testing.assert_allclose(direct,x,atol=3e-9,rtol=3e-9)
                            np.testing.assert_allclose(reused,x,atol=3e-9,rtol=3e-9)
                            if nrhs:
                                np.testing.assert_allclose(self.api.solve_indefinite(a,b[:,0],lower,hermitian),x[:,0],atol=3e-9)
                                np.testing.assert_allclose(self.api.ldl_solve(lu,d,perm,b[:,0],lower,hermitian),x[:,0],atol=3e-9)
                            if n and nrhs:
                                reference=linalg.solve(a,b,assume_a='her' if hermitian and complex_values else 'sym',lower=lower)
                                np.testing.assert_allclose(direct,reference,atol=3e-9,rtol=3e-9)

    def test_indefinite_mixed_types_selected_triangle_and_errors(self):
        a=np.array([[0.,2],[2,0]]);b=np.array([1+.25j,2-.5j]);x=np.linalg.solve(a,b)
        np.testing.assert_allclose(self.api.solve_indefinite(a,b),x,atol=3e-10)
        lu,d,p=self.api.ldl(a)
        np.testing.assert_allclose(self.api.ldl_solve(lu,d,p,b),x,atol=3e-10)
        for lower in (False,True):
            selected=a.copy();selected[np.triu_indices(2,1) if lower else np.tril_indices(2,-1)]=np.nan
            np.testing.assert_allclose(self.api.solve_indefinite(selected,b,lower),x,atol=3e-10)
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_indefinite(np.zeros((2,2)),np.ones(2))
        for p in ([0,0],[0,2],[-1,0],[0,np.iinfo(np.int64).max]):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.ldl_solve(lu,d,p,b)
        with self.assertRaises(TypeError):self.api.ldl_solve(lu,d,[0.,1.],b)
        with self.assertRaises(ValueError):self.api.solve_indefinite(a,np.ones(3))
        with self.assertRaises(TypeError):self.api.solve_indefinite(a,b,lower=1)
        raw=self.groups['indefinite_complex_vector'];out=np.full(2,-71+2j)
        result=raw.solve_indefinite(np.zeros((2,2),complex),b,lower=True,hermitian=True,out={'x':out})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(out,[-71+2j]*2)

    @staticmethod
    def packed(a,kd,lower):
        n=a.shape[0];ab=np.full((kd+1,n),np.nan,dtype=a.dtype)
        for j in range(n):
            for k in range(min(kd,n-j-1)+1):
                if lower:ab[k,j]=a[j+k,j]
                else:ab[kd-k,j+k]=a[j,j+k]
        return ab

    def test_band_reduction_real_complex_both_triangles_and_empty_order(self):
        rng=np.random.default_rng(89)
        for z in (False,True):
            for n in (0,1,2,5,8):
                for kd in (0,1,3):
                    a=rng.normal(size=(n,n))
                    if z:a=a+1j*rng.normal(size=a.shape)
                    a=a+a.conj().T
                    a=np.where(np.abs(np.arange(n)[:,None]-np.arange(n))<=kd,a,0)
                    for lower in (False,True):
                        ab=self.packed(a,kd,lower)
                        d,e,q=self.api.band_to_tridiagonal(ab,lower,True)
                        t=np.diag(d)+np.diag(e,1)+np.diag(e,-1) if n else np.empty((0,0))
                        np.testing.assert_allclose(q@t@q.conj().T,a,atol=3e-9,rtol=3e-9)
                        np.testing.assert_allclose(q.conj().T@q,np.eye(n),atol=3e-9)
                        self.assertTrue(np.all(e>=0))
                        d2,e2=self.api.band_to_tridiagonal(ab,lower)
                        np.testing.assert_allclose(d2,d,atol=3e-10);np.testing.assert_allclose(e2,e,atol=3e-10)
                        if n:np.testing.assert_allclose(linalg.eigvalsh_tridiagonal(d,e),np.linalg.eigvalsh(a),atol=3e-9)

    def test_band_reduction_invalid_buffers_flags_and_optional_publication(self):
        with self.assertRaises(ValueError):self.api.band_to_tridiagonal(np.empty((0,3)))
        with self.assertRaises(np.linalg.LinAlgError):self.api.band_to_tridiagonal(np.full((1,2),np.nan))
        with self.assertRaises(TypeError):self.api.band_to_tridiagonal(np.ones((1,2)),compute_q=1)
        raw=self.groups['band_reduce_complex'];q=np.full((2,2),-71+2j,order='F')
        result=raw.band_to_tridiagonal(np.array([[2,3]],complex),ne=1,lower=True,want_q=0,out={'q':q})
        self.assertEqual(result.status,0);self.assertIsNone(result.outputs['q']);np.testing.assert_array_equal(q,-71+2j)
        result=raw.band_to_tridiagonal(np.full((1,2),np.nan+0j),ne=1,lower=True,want_q=1,out={'q':q})
        self.assertNotEqual(result.status,0);self.assertIsNone(result.outputs['q']);np.testing.assert_array_equal(q,-71+2j)

    def test_native_exact_agreement_all_34_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structure_solves_native.f90'
        target=self.folder/'structure-solves-native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('34 structure/solve methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_native_regression_programs(self):
        for name in ('test_linalg_structure_diagsvd','test_linalg_indefinite_solve','test_linalg_banded_tridiagonal'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients_all_34_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structure_solves_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:continue
            target=self.folder/(compiler+'-structure-solves.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                         self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            self.assertIn('34 structure/solve methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_concurrent_structural_inspection(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structure_solves_concurrent.py'
        result=fixture.run(['python',source,ROOT/'bindings/python',self.path],
                           cwd=self.folder,env=self.environment)
        self.assertIn('Concurrent typed structural checks: PASS',result)
