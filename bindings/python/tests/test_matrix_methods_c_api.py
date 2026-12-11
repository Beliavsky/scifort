# SPDX-License-Identifier: MIT
"""Generated matrix methods: factorizations, spectral cutoffs and exponentials."""
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

FAMILIES=('hessenberg','polar','pinvh','expm','expm_frechet')
MANIFESTS=tuple(f+'_'+c+s for f in FAMILIES for c in ('real','complex')
                for s in (('','_batch') if f in ('expm','pinvh') else ('',)))
GROUPS=('matrix_methods_real','matrix_methods_complex','matrix_methods_real_batch','matrix_methods_complex_batch')


class MatrixMethodsTests(unittest.TestCase):
    build_label='matrix-methods-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in MANIFESTS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    @staticmethod
    def matrix(m,n,cx=False,seed=23):
        rng=np.random.default_rng(seed+m+n)
        a=rng.normal(size=(m,n))
        return a+1j*rng.normal(size=(m,n)) if cx else a

    def test_hessenberg_reconstruction_and_layouts(self):
        for cx in (False,True):
            for n in (0,1,2,7):
                a=self.matrix(n,n,cx)
                for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1,::-1]):
                    h,q=self.api.hessenberg(data,calc_q=True)
                    np.testing.assert_allclose(q@h@q.conj().T,data,atol=4e-12,rtol=4e-12)
                    np.testing.assert_allclose(q.conj().T@q,np.eye(n),atol=4e-12,rtol=4e-12)
                    np.testing.assert_allclose(np.tril(h,-2),0,atol=3e-13)
                    np.testing.assert_allclose(self.api.hessenberg(data),h,atol=4e-12,rtol=4e-12)

    def test_polar_sides_rectangular_rank_deficient_and_diagnostics(self):
        for cx in (False,True):
            for m,n in ((1,1),(5,3),(3,5),(4,4)):
                original=self.matrix(m,n,cx)
                for a in (original,np.zeros_like(original),original*np.arange(1,n+1)):
                    for side in ('left','right'):
                        info=self.api.polar(a,side=side,return_info=True)
                        expected=info.p@info.u if side=='left' else info.u@info.p
                        np.testing.assert_allclose(expected,a,atol=2e-10,rtol=2e-10)
                        np.testing.assert_allclose(info.p,info.p.conj().T,atol=2e-11,rtol=2e-11)
                        self.assertGreaterEqual(np.linalg.eigvalsh(info.p).min(),-2e-10)
                        np.testing.assert_allclose(info.u.conj().T@info.u if m>=n else info.u@info.u.conj().T,
                                                   np.eye(min(m,n)),atol=2e-10,rtol=2e-10)
                        self.assertLess(info.residual,1e-9);self.assertLess(info.orthogonality,1e-9)
                        _,reference=linalg.polar(a,side=side)
                        np.testing.assert_allclose(info.p,reference,atol=2e-10,rtol=2e-10)
                        u,p=self.api.polar(a,side=side)
                        np.testing.assert_array_equal(u,info.u);np.testing.assert_array_equal(p,info.p)
            rank_deficient=self.matrix(5,3,cx);rank_deficient[:,2]=rank_deficient[:,1]
            u,p=self.api.polar(rank_deficient)
            np.testing.assert_allclose(u@p,rank_deficient,atol=2e-10,rtol=2e-10)

    def test_pinvh_indefinite_thresholds_triangles_and_rank(self):
        for cx in (False,True):
            q,_=np.linalg.qr(self.matrix(5,5,cx))
            a=(q*np.array([-3.,-1.,.001,2.,5.]))@q.conj().T
            for lower in (False,True):
                for kwargs in ({},{'atol':.002,'rtol':0.},{'rtol':.25}):
                    value,rank=self.api.pinvh(a,lower=lower,return_rank=True,**kwargs)
                    reference,ref_rank=linalg.pinvh(a,lower=lower,return_rank=True,**kwargs)
                    np.testing.assert_allclose(value,reference,atol=3e-8,rtol=3e-10)
                    self.assertEqual(rank,ref_rank)
                broken=a.copy()
                broken[np.triu_indices(5,1) if lower else np.tril_indices(5,-1)]=np.nan
                with self.assertRaises(np.linalg.LinAlgError):self.api.pinvh(broken,lower=lower)
                np.testing.assert_allclose(self.api.pinvh(broken,lower=lower,check_finite=False),
                                           self.api.pinvh(a,lower=lower),atol=3e-8,rtol=3e-10)
            for n in (0,1):
                value,rank=self.api.pinvh(np.eye(n,dtype=complex if cx else float),return_rank=True)
                np.testing.assert_array_equal(value,np.eye(n));self.assertEqual(rank,n)

    def test_pinvh_batches_abort_together_and_layouts(self):
        for cx in (False,True):
            a=np.stack((np.diag([1.,0.,-2.]),np.diag([3.,4.,5.])))
            if cx:a=a.astype(complex)
            for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1]):
                value,rank=self.api.pinvh(data,return_rank=True)
                for index in range(2):
                    reference,ref_rank=self.api.pinvh(data[index],return_rank=True)
                    np.testing.assert_array_equal(value[index],reference);self.assertEqual(rank[index],ref_rank)
            raw=self.groups['matrix_methods_complex_batch' if cx else 'matrix_methods_real_batch']
            bad=a.copy();bad[1,0,0]=np.nan
            out=raw.pinvh(bad)
            self.assertNotEqual(out.status,0);np.testing.assert_array_equal(out.outputs['rank'],0)
            if not cx:np.testing.assert_array_equal(out.outputs['inverse'],0)
            with self.assertRaises(np.linalg.LinAlgError):self.api.pinvh(bad)
            with self.assertRaises(np.linalg.LinAlgError):self.api.pinvh(np.empty((0,2,2),dtype=a.dtype))
            empty,rank=self.api.pinvh(np.empty((2,0,0),dtype=a.dtype),return_rank=True)
            self.assertEqual(empty.shape,(2,0,0));np.testing.assert_array_equal(rank,0)

    def test_expm_reference_batches_scalings_and_empty(self):
        for cx in (False,True):
            for n in (0,1,4):
                a=self.matrix(n,n,cx)/4
                for data in (a,a.astype(a.dtype.newbyteorder('>')),a[::-1,::-1]):
                    info=self.api.expm(data,return_info=True)
                    reference=np.asarray(data,dtype=data.dtype.newbyteorder('='))
                    np.testing.assert_allclose(info.x,linalg.expm(reference),atol=4e-12,rtol=4e-12)
                    self.assertGreaterEqual(info.scalings,0)
                batch=np.stack((a,a*2))
                info=self.api.expm(batch,return_info=True)
                self.assertIsNone(info.scalings)
                for i in range(2):np.testing.assert_allclose(info.x[i],self.api.expm(batch[i]),atol=4e-12,rtol=4e-12)
            a=np.array([[0.,10.],[-10.,0.]],dtype=complex if cx else float)
            info=self.api.expm(a,return_info=True)
            self.assertGreater(info.scalings,0)
            np.testing.assert_allclose(info.x,linalg.expm(a),atol=4e-12,rtol=4e-12)
            self.assertEqual(self.api.expm(np.empty((0,2,2),dtype=a.dtype)).shape,(0,2,2))
            raw=self.groups['matrix_methods_complex_batch' if cx else 'matrix_methods_real_batch']
            batch=np.stack((a,a));batch[1,0,0]=np.nan
            out=raw.expm(batch);self.assertNotEqual(out.status,0)
            if not cx:np.testing.assert_array_equal(out.outputs['x'],0)

    def test_frechet_reference_mixed_categories_and_commuting_direction(self):
        for a_cx in (False,True):
            for e_cx in (False,True):
                for n in (1,4):
                    a=self.matrix(n,n,a_cx)/5;e=self.matrix(n,n,e_cx,71)/3
                    info=self.api.expm_frechet(a,e,return_info=True)
                    expected,derivative=linalg.expm_frechet(a,e)
                    np.testing.assert_allclose(info.expm,expected,atol=4e-12,rtol=4e-12)
                    np.testing.assert_allclose(info.frechet,derivative,atol=4e-12,rtol=4e-12)
                    self.assertGreater(info.terms,0);self.assertGreaterEqual(info.scalings,0)
                    np.testing.assert_array_equal(self.api.expm_frechet(a,e,compute_expm=False),info.frechet)
                    absent=self.api.expm_frechet(a,e,compute_expm=False,return_info=True)
                    self.assertIsNone(absent.expm);np.testing.assert_array_equal(absent.frechet,info.frechet)
                    np.testing.assert_allclose(self.api.expm_frechet(a,a,compute_expm=False),a@expected,
                                               atol=4e-12,rtol=4e-12)

    def test_raw_optional_outputs_canaries_and_failure_diagnostics(self):
        for cx in (False,True):
            raw=self.groups['matrix_methods_complex' if cx else 'matrix_methods_real']
            a=np.eye(3,dtype=complex if cx else float)
            q=np.full((3,3),-71,dtype=a.dtype,order='F')
            out=raw.hessenberg(a,want_q=0,out={'q':q})
            self.assertEqual(out.status,0);self.assertIsNone(out.outputs['q']);np.testing.assert_array_equal(q,-71)
            bad=a.copy();bad[0,0]=np.nan
            out=raw.hessenberg(bad,want_q=1,out={'q':q})
            self.assertNotEqual(out.status,0);self.assertIsNone(out.outputs['q']);np.testing.assert_array_equal(q,-71)
            out=raw.polar(np.ones((3,2),dtype=a.dtype),k=0)
            self.assertNotEqual(out.status,0);self.assertGreater(out.outputs['residual'],1e300)
            e=np.ones_like(a)
            out=raw.expm_frechet(a,e,max_terms=1)
            self.assertNotEqual(out.status,0);self.assertEqual(out.outputs['terms'],1)
            out=raw.expm(bad);self.assertNotEqual(out.status,0);self.assertEqual(out.outputs['scalings'],0)
            if cx:
                x=np.full((3,3),-71+2j,order='F')
                out=raw.expm(bad,out={'x':x})
                self.assertNotEqual(out.status,0);np.testing.assert_array_equal(x,-71+2j)

    def test_invalid_shapes_native_limits_and_options(self):
        for method in (self.api.hessenberg,self.api.pinvh,self.api.expm):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):method(np.ones((2,3)))
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):method(np.full((2,2),np.nan))
        for shape in ((0,0),(65,65),(257,1)):
            with self.assertRaises(np.linalg.LinAlgError):self.api.polar(np.zeros(shape))
        with self.assertRaises(ValueError):self.api.polar(np.eye(2),side='both')
        for kwargs in ({'atol':-1},{'rtol':np.nan},{'max_iterations':0}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.pinvh(np.eye(2),**kwargs)
        for shape in ((0,0),(49,49)):
            with self.assertRaises(np.linalg.LinAlgError):self.api.expm_frechet(np.zeros(shape),np.ones(shape))
        for kwargs in ({'tol':0.},{'tol':np.inf},{'max_terms':0}):
            with self.assertRaises(np.linalg.LinAlgError):self.api.expm_frechet(np.eye(2),np.ones((2,2)),**kwargs)

    def test_original_native_and_dependent_programs(self):
        for name in ('test_linalg_hessenberg','test_linalg_polar_frechet','test_linalg_pinvh',
                     'test_linalg_expm','test_linalg_expm_condition','test_linalg_dense_eigen'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            extra=[ROOT/'src/linalg_expm_condition.f90'] if name=='test_linalg_expm_condition' else []
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,*extra,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_methods_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('14 overloads',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrix_methods_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-matrix.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
