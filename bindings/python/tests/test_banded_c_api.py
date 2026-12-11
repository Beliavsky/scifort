# SPDX-License-Identifier: MIT
"""Packed-band interfaces: storage, pivot fill, transposes and native contracts."""
import ctypes as C
import os
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture

GROUPS=('banded_real','banded_complex','banded_real_matrix','banded_complex_matrix')


def pack(a,lower,upper):
    """Independent compact band layout, with zero padding."""
    n=a.shape[0];ab=np.zeros((lower+upper+1,n),dtype=a.dtype)
    for j in range(n):
        for i in range(max(0,j-upper),min(n,j+lower+1)):
            ab[upper+i-j,j]=a[i,j]
    return ab


class BandedTests(unittest.TestCase):
    build_label='banded-interface'
    roots=('src/c_api/generated/quadrature_generated.f90','src/linalg_banded_eigen.f90')+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    @staticmethod
    def matrix(n,lower,upper,complex_state=False):
        rng=np.random.default_rng(43+n+lower)
        a=rng.normal(size=(n,n))
        if complex_state:a=a+1j*rng.normal(size=(n,n))
        for i in range(n):
            for j in range(n):
                if i-j>lower or j-i>upper:a[i,j]=0
        a+=np.eye(n)*(2*n+2)
        return a

    def test_general_solutions_transposes_layouts_and_pivot_fill(self):
        for complex_state in (False,True):
            for n,l,u in ((1,0,0),(4,0,2),(5,2,0),(7,2,1)):
                a=self.matrix(n,l,u,complex_state)
                if l and u:
                    a[0,0]=.001;a[l,0]=40
                ab=pack(a,l,u)
                for data in (ab,ab.astype(ab.dtype.newbyteorder('>')),np.repeat(ab,2,axis=1)[:,::2]):
                    factor=self.api.lu_factor_banded((l,u),data)
                    self.assertEqual(factor.lu.shape,(u+2*l+1,n))
                    self.assertTrue(np.all(factor.pivots>=np.arange(n)))
                    self.assertTrue(np.all(factor.pivots<=np.minimum(n-1,np.arange(n)+l)))
                    for b in (np.arange(n,dtype=float)+1,np.ones((n,2)),np.empty((n,0)),
                              np.arange(n,dtype=float)+.5j):
                        expected=np.linalg.solve(a,b)
                        np.testing.assert_allclose(self.api.solve_banded((l,u),data,b),expected,
                                                   atol=4e-11,rtol=4e-11)
                        if b.size:
                            np.testing.assert_allclose(self.api.solve_banded((l,u),data,b),
                                linalg.solve_banded((l,u),ab,b.astype(np.result_type(ab,b))),
                                atol=4e-11,rtol=4e-11)
                        for trans,letter in enumerate('NTC'):
                            coefficient=a if trans==0 else a.T if trans==1 else a.conj().T
                            for op in (trans,letter,letter.lower()):
                                np.testing.assert_allclose(self.api.lu_solve_banded(factor,b,trans=op),
                                    np.linalg.solve(coefficient,b),atol=4e-11,rtol=4e-11)

    def test_positive_definite_storage_factors_and_solves(self):
        for complex_state in (False,True):
            for n,bw in ((1,0),(5,0),(5,1),(5,4)):
                a=self.matrix(n,bw,bw,complex_state)
                a=a+a.conj().T
                for lower in (False,True):
                    ab=pack(a,bw,0) if lower else pack(a,0,bw)
                    for data in (ab,ab.astype(ab.dtype.newbyteorder('>'))):
                        cb=self.api.cholesky_banded(data,lower=lower)
                        np.testing.assert_allclose(cb,linalg.cholesky_banded(ab,lower=lower),
                                                   atol=4e-12,rtol=4e-12)
                        for b in (np.arange(n,dtype=float)+1,np.ones((n,2)),np.empty((n,0)),
                                  np.arange(n,dtype=float)+.25j):
                            expected=np.linalg.solve(a,b)
                            np.testing.assert_allclose(self.api.solveh_banded(data,b,lower=lower),expected,
                                                       atol=4e-12,rtol=4e-12)
                            np.testing.assert_allclose(self.api.cho_solve_banded((cb,lower),b),expected,
                                                       atol=4e-12,rtol=4e-12)

    def test_invalid_shapes_parameters_nonfinite_and_singular(self):
        for widths in ((-1,0),(True,0),(0.,1),(715827883,0),(0,)):
            with self.assertRaises((TypeError,ValueError)):
                self.api.solve_banded(widths,np.ones((1,2)),np.ones(2))
        for ab in (np.empty((0,2)),np.empty((1,0)),np.ones((2,2))):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):
                self.api.solve_banded((0,0),ab,np.ones(ab.shape[1]))
        with self.assertRaises(np.linalg.LinAlgError):
            self.api.solve_banded((0,0),np.zeros((1,3)),np.ones(3))
        with self.assertRaises(ValueError):
            self.api.lu_factor_banded((715827882,715827882),np.ones((1,2)))
        for operation in (self.api.cholesky_banded,):
            with self.assertRaises(np.linalg.LinAlgError):operation(np.array([[-1.,2.]]))
        for cx in (False,True):
            ab=np.ones((3,4),dtype=complex if cx else float);ab[0,0]=np.nan
            # Unused padding is deliberately finite-checked by the native routines.
            with self.assertRaises(np.linalg.LinAlgError):self.api.solve_banded((1,1),ab,np.ones(4))
            with self.assertRaises(np.linalg.LinAlgError):self.api.cholesky_banded(ab)
        factor=self.api.lu_factor_banded((1,1),pack(np.eye(4),1,1))
        for piv in ([0,0,2,3],[2,1,2,3],[0.,1.,2.,3.]):
            with self.assertRaises((ValueError,TypeError)):
                self.api.lu_solve_banded((factor.lu,piv,1,1),np.ones(4))
        with self.assertRaises(ValueError):self.api.lu_solve_banded(factor,np.ones(4),trans='H')
        with self.assertRaises(TypeError):self.api.cho_solve_banded(np.eye(2),np.ones(2))

    def test_raw_buffers_shape_and_alias_guards(self):
        for cx in (False,True):
            raw=self.groups['banded_complex' if cx else 'banded_real']
            ab=pack(np.eye(4,dtype=complex if cx else float)*2,1,1)
            out=np.full(4,-71,dtype=ab.dtype)
            result=raw.solve_banded(ab,1,1,np.ones(4),out={'x':out})
            self.assertEqual(result.status,0);np.testing.assert_array_equal(out,.5)
            result=raw.lu_factor_banded(ab,1,1,t=4)
            self.assertEqual(result.status,0)
            # The raw dimension is explicit; the facade supplies its reviewed formula.
            self.assertNotEqual(raw.lu_factor_banded(ab,1,1,t=3).status,0)
            with self.assertRaises(ValueError):raw.solve_banded(ab,1,1,out,out={'x':out})
            with self.assertRaises(ValueError):raw.solve_banded(ab,1,1,np.ones(3))
            with self.assertRaises(ValueError):raw.solve_banded(ab,715827883,1,np.ones(4))
            # By-value scalar range guards must preserve raw C outputs as well.
            x=np.full(4*(2 if cx else 1),-71.,dtype=np.float64)
            packed=np.asfortranarray(ab);rhs=np.ones(4,dtype=ab.dtype);status=C.c_int()
            getattr(self.library,'scifort_'+('complex_' if cx else '')+'solve_banded_vector_f64')(
                C.c_int(3),C.c_int(4),C.c_void_p(packed.ctypes.data),C.c_int(715827883),C.c_int(1),
                C.c_void_p(rhs.ctypes.data),C.c_void_p(x.ctypes.data),C.byref(status))
            self.assertEqual(status.value,9);np.testing.assert_array_equal(x,-71.)

    def test_checked_concurrent_reuse(self):
        barrier=Barrier(4)
        def work(index):
            a=self.matrix(12,2,1,index%2==0);ab=pack(a,2,1);b=np.arange(12.)+.3j
            barrier.wait(timeout=30)
            factor=self.api.lu_factor_banded((2,1),ab)
            np.testing.assert_allclose(self.api.lu_solve_banded(factor,b,trans='C'),
                                       np.linalg.solve(a.conj().T,b),atol=3e-12,rtol=3e-12)
            h=self.matrix(12,1,1,index%2==0);h=h+h.conj().T
            packed=pack(h,1,0);cb=self.api.cholesky_banded(packed,lower=True)
            np.testing.assert_allclose(self.api.cho_solve_banded((cb,True),b),np.linalg.solve(h,b),
                                       atol=3e-12,rtol=3e-12)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))

    def test_original_native_programs(self):
        for name in ('test_linalg_banded','test_linalg_banded_lu','test_linalg_banded_auto',
                     'test_linalg_banded_bulge','test_linalg_banded_eigen',
                     'test_linalg_banded_full_inverse','test_linalg_banded_sturm',
                     'test_linalg_banded_vectors'):
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,ROOT/'test'/(name+'.f90'),
                         *self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/banded_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('20 overloads',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/banded_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-banded.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
