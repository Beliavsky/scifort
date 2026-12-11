# SPDX-License-Identifier: MIT
"""Large numeric structured-matrix batch through generated C/Python adapters."""
import inspect
import json
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._structured_matrices import STRUCTURED_GROUPS
from build_library import ROOT,run_compiler
import test_quadrature_c_api as fixture


class StructuredMatricesTests(unittest.TestCase):
    build_label='structured-matrices-interface'
    roots=('src/c_api/generated/quadrature_generated.f90','src/linalg_toeplitz.f90')+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in STRUCTURED_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in STRUCTURED_GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    @staticmethod
    def decode(record,info=None):
        if record['complex']:
            pairs=np.asarray(record['values'],dtype=float).reshape(-1,2)
            values=pairs[:,0]+1j*pairs[:,1]
        else:
            dtype=np.dtype('int'+str(info.get('integer_bits',32))) if info and info['category']=='integer' else None
            values=np.asarray(record['values'],dtype=dtype)
        return values.reshape(record['shape'],order='F')

    def test_all_86_raw_typed_overloads_against_saved_scipy_values(self):
        path=ROOT/'bindings/cabi_config/tests/fixtures/structured_matrices_samples.json'
        samples=json.loads(path.read_text());self.assertEqual(len(samples),86)
        for sample in samples:
            with self.subTest(group=sample['group'],method=sample['method']):
                group=self.groups[sample['group']];method=getattr(group,sample['method'])
                spec=group._specs[sample['method']]
                arguments={a:self.decode(v,spec['metadata'][a]) if isinstance(v,dict) else v
                           for a,v in sample['inputs'].items()}
                parameters=inspect.signature(method).parameters
                arguments.update({d:n for d,n in sample['dimensions'].items()
                                  if d in parameters and d not in arguments})
                result=method(**arguments);self.assertEqual(result.status,0)
                expected=self.decode(sample['expected'])
                actual=result.outputs[sample['output']]
                if spec['metadata'][sample['output']]['category']=='integer':
                    np.testing.assert_array_equal(actual,expected)
                else:np.testing.assert_allclose(actual,expected,atol=3e-10,rtol=3e-10)

    def test_hilbert_pascal_inverse_and_integer_overflow(self):
        for n in (0,1,3,5):
            np.testing.assert_allclose(self.api.hilbert(n),linalg.hilbert(n),atol=0,rtol=0)
            for exact in (False,True):
                np.testing.assert_allclose(self.api.invhilbert(n,exact),linalg.invhilbert(n,exact),atol=1e-11)
                for kind in ('symmetric','lower','upper'):
                    p=self.api.pascal(n,kind,exact);inv=self.api.invpascal(n,kind,exact)
                    np.testing.assert_allclose(p,linalg.pascal(n,kind,exact),atol=1e-11)
                    np.testing.assert_allclose(inv,linalg.invpascal(n,kind,exact),atol=1e-11)
                    np.testing.assert_allclose(p@inv,np.eye(n),atol=3e-10)
        with self.assertRaises(np.linalg.LinAlgError):self.api.invhilbert(20,exact=True)
        with self.assertRaises(np.linalg.LinAlgError):self.api.pascal(40,exact=True)

    def test_hadamard_dft_and_helmert_geometry(self):
        for dtype in (np.int32,np.int64,np.float64,np.complex128):
            for n in (1,2,4,8):
                h=self.api.hadamard(n,dtype)
                self.assertEqual(h.dtype,np.dtype(dtype))
                np.testing.assert_array_equal(h,linalg.hadamard(n,dtype))
                np.testing.assert_array_equal(h@h.conj().T,n*np.eye(n))
        for n in (0,1,3,5):
            for scale in (None,'sqrtn','n'):
                d=self.api.dft(n,scale)
                if n:np.testing.assert_allclose(d,linalg.dft(n,scale),atol=2e-14)
                else:self.assertEqual(d.shape,(0,0))
        for n in (1,3,5):
            for full in (False,True):
                h=self.api.helmert(n,full)
                np.testing.assert_allclose(h,linalg.helmert(n,full),atol=2e-15)
                np.testing.assert_allclose(h@h.T,np.eye(h.shape[0]),atol=3e-15)

    def test_companion_and_fiedler_vectors_native_batches_and_layouts(self):
        for dtype in (np.intc,np.float64,np.complex128):
            a=np.array([1,-3,2],dtype=dtype)
            if dtype==np.complex128:a=a+np.array([0,.1j,.2j])
            for method in ('companion','fiedler_companion'):
                expected=getattr(linalg,method)(a)
                for data in (a,a.astype(a.dtype.newbyteorder('>')),np.repeat(a,2)[::2]):
                    np.testing.assert_allclose(getattr(self.api,method)(data),expected,atol=2e-14)
                batch=np.stack([a,2*a])
                values=getattr(self.api,method)(batch)
                for i in range(2):np.testing.assert_allclose(values[i],getattr(linalg,method)(batch[i]),atol=2e-14)
            values=np.array([1,3,7],dtype=dtype)
            if dtype==np.complex128:values+=np.array([.2j,.1j,-.1j])
            for data in (values,np.stack([values,values+2])):
                actual=self.api.fiedler(data)
                reference=linalg.fiedler(data) if data.ndim==1 else np.stack([linalg.fiedler(row) for row in data])
                np.testing.assert_allclose(actual,reference,atol=2e-14)
        self.assertEqual(self.api.fiedler(np.empty((0,3))).shape,(0,3,3))
        self.assertEqual(self.api.companion(np.empty((0,3))).shape,(0,2,2))

    def test_integer_fiedler_boundary_status_and_batch_failure(self):
        raw=self.groups['matrix_fiedler_integer'];batch=self.groups['matrix_fiedler_integer_batch']
        limits=np.iinfo(np.intc)
        for a in ([limits.min,0],[limits.max,-limits.max]):
            result=raw.fiedler(np.array(a,dtype=np.intc))
            self.assertEqual(result.status,4);np.testing.assert_array_equal(result.outputs['f'],0)
        result=raw.fiedler(np.array([limits.min,-1],dtype=np.intc))
        self.assertEqual(result.status,0);self.assertEqual(result.outputs['f'][0,1],limits.max)
        result=batch.fiedler(np.array([[limits.min,-1],[limits.min,0]],dtype=np.intc))
        self.assertEqual(result.status,4);np.testing.assert_array_equal(result.outputs['f'],0)

    def test_hankel_and_circulant_constructors_mixed_types_and_empty(self):
        for cc,rc in ((False,False),(False,True),(True,False),(True,True)):
            c=np.array([1.,2.,4.]);r=np.array([99.,5.])
            if cc:c=c+.1j
            if rc:r=r-.2j
            np.testing.assert_allclose(self.api.hankel(c,r),linalg.hankel(c,r),atol=0,rtol=0)
            np.testing.assert_allclose(self.api.circulant(c),linalg.circulant(c),atol=0,rtol=0)
            np.testing.assert_allclose(self.api.hankel(c),linalg.hankel(c),atol=0,rtol=0)
        self.assertEqual(self.api.hankel([],[]).shape,(0,0))
        self.assertEqual(self.api.circulant([]).shape,(0,0))
        a=np.array([1.,2.,3.])
        np.testing.assert_array_equal(self.api.hankel(a,a),linalg.hankel(a,a))
        # Disjoint strided views can still trigger the raw conservative alias check.
        base=np.arange(8.,dtype=float);c=base[::2];r=base[1::2]
        self.assertFalse(np.shares_memory(c,r));self.assertTrue(np.may_share_memory(c,r))
        np.testing.assert_array_equal(self.api.hankel(c,r),linalg.hankel(c,r))
        for family in ('toeplitz','hankel'):
            np.testing.assert_allclose(getattr(self.api,'matmul_'+family)((c,r),r),
                                       getattr(linalg,family)(c,r)@r,atol=2e-10)
        np.testing.assert_allclose(self.api.solve_circulant(c,r),linalg.solve_circulant(c,r),atol=2e-11)
        np.testing.assert_array_equal(self.api.leslie(c,r[:3]),linalg.leslie(c,r[:3]))
        np.testing.assert_allclose(self.api.matmul_convolution_matrix(c,r),
                                   linalg.convolution_matrix(c,r.size)@r,atol=2e-10)

    def test_circulant_solves_mixed_types_axes_and_least_squares(self):
        for cc,bc in ((False,False),(False,True),(True,False),(True,True)):
            c=np.array([2.,.2,.1]);b=np.arange(6.,dtype=float).reshape(3,2)
            if cc:c=c+.1j
            if bc:b=b+.2j
            np.testing.assert_allclose(self.api.solve_circulant(c,b[:,0]),linalg.solve_circulant(c,b[:,0]),atol=2e-11)
            for ba in (0,1):
                for oa in (0,1):
                    data=b if ba==0 else b.T
                    value=self.api.solve_circulant(c,data,baxis=ba,outaxis=oa)
                    reference=linalg.solve_circulant(c,data,baxis=ba,outaxis=oa)
                    np.testing.assert_allclose(value,reference,atol=2e-11)
        c=np.ones(3);b=np.array([1.,2.,3.])
        with self.assertRaises(np.linalg.LinAlgError):self.api.solve_circulant(c,b)
        np.testing.assert_allclose(self.api.solve_circulant(c,b,singular='lstsq'),
                                   linalg.solve_circulant(c,b,singular='lstsq'),atol=2e-11)

    def test_leslie_integer_mixed_and_broadcast_batches(self):
        for ft,st in ((np.int32,np.int32),(np.int64,np.int64),(float,float),
                      (float,complex),(complex,float),(complex,complex)):
            f=np.array([1,3,5],dtype=ft);s=np.array([2,4],dtype=st)
            if ft==complex:f=f+.1j
            if st==complex:s=s-.1j
            np.testing.assert_array_equal(self.api.leslie(f,s),linalg.leslie(f,s))
        for fc,sc in ((False,False),(False,True),(True,False),(True,True)):
            f=np.array([[1.,3.,5.]]);s=np.array([[.2,.4],[.3,.5]])
            if fc:f=f+.1j
            if sc:s=s+.2j
            result=self.api.leslie(f,s)
            for i in range(2):np.testing.assert_array_equal(result[i],linalg.leslie(f[0],s[i]))

    def test_convolution_constructors_modes_native_batches_and_products(self):
        for dtype in (np.intc,np.float64,np.complex128):
            a=np.array([1,2,3],dtype=dtype)
            if dtype==np.complex128:a+=.1j
            for n in (1,2,4):
                for mode in ('full','same','valid'):
                    reference=linalg.convolution_matrix(a,n,mode)
                    self.assertEqual(self.api.convolution_matrix_rows(a.size,n,mode),reference.shape[0])
                    np.testing.assert_array_equal(self.api.convolution_matrix(a,n,mode),reference)
                    batch=self.api.convolution_matrix(np.stack([a,2*a]),n,mode)
                    np.testing.assert_array_equal(batch[0],reference);np.testing.assert_array_equal(batch[1],2*reference)
                    for xc in (False,True):
                        x=np.arange(n*2.,dtype=float).reshape(n,2)
                        if xc:x=x+.3j
                        for data in (x[:,0],x):
                            np.testing.assert_allclose(self.api.matmul_convolution_matrix(a,data,mode),
                                                       reference@data,atol=2e-10,rtol=2e-10)

    def test_fft_toeplitz_hankel_products_mixed_types_and_defaults(self):
        for cc,xc in ((False,False),(False,True),(True,False),(True,True)):
            c=np.array([1.,2.,4.]);r=np.array([99.,5.]);x=np.arange(4.).reshape(2,2)
            if cc:c=c+.2j;r=r-.1j
            if xc:x=x+.3j
            for family in ('toeplitz','hankel'):
                matrix=getattr(linalg,family)(c,r)
                for data in (x[:,0],x):
                    np.testing.assert_allclose(getattr(self.api,'matmul_'+family)((c,r),data),
                                               matrix@data,atol=2e-10,rtol=2e-10)
            square_x=np.arange(3.,dtype=float)
            np.testing.assert_allclose(self.api.matmul_toeplitz(c,square_x),linalg.toeplitz(c)@square_x,atol=2e-10)
            np.testing.assert_allclose(self.api.matmul_hankel(c,square_x),linalg.hankel(c)@square_x,atol=2e-10)
            # An absent row has native length n; rectangular operators need an explicit row.
            with self.assertRaises(np.linalg.LinAlgError):self.api.matmul_hankel(c,x)
            np.testing.assert_allclose(self.api.matmul_hankel((c,np.zeros(2)),x),
                                       linalg.hankel(c,np.zeros(2))@x,atol=2e-10)

    def test_invalid_shapes_options_and_output_buffers(self):
        for n in (0,3,6):
            with self.assertRaises(np.linalg.LinAlgError):self.api.hadamard(n)
        with self.assertRaises(TypeError):self.api.hadamard(2,np.float32)
        with self.assertRaises(ValueError):self.api.pascal(2,kind='bad')
        with self.assertRaises(ValueError):self.api.dft(2,scale='bad')
        with self.assertRaises(np.linalg.LinAlgError):self.api.helmert(0)
        with self.assertRaises(np.linalg.LinAlgError):self.api.companion([1])
        with self.assertRaises(np.linalg.LinAlgError):self.api.companion([0,1,2])
        with self.assertRaises(np.linalg.LinAlgError):self.api.leslie([1,2,3],[1])
        with self.assertRaises(np.linalg.LinAlgError):self.api.convolution_matrix([],3)
        with self.assertRaises(ValueError):self.api.solve_circulant([1,2],[1,2,3])
        raw=self.groups['matrix_hadamard_complex'];out=np.full((3,3),-71+2j,order='F')
        result=raw.hadamard(3,out={'h':out})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(out,-71+2j)

    def test_original_native_programs(self):
        names=('test_linalg_pascal','test_linalg_hadamard_leslie_dft',
               'test_linalg_companion','test_linalg_hankel','test_linalg_circulant',
               'test_linalg_convolution_matrix','test_linalg_matmul_toeplitz',
               'test_linalg_fiedler_overflow')
        for name in names:
            source=ROOT/'test'/(name+'.f90')
            target=self.folder/(name+'.exe')
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                         cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_native_exact_agreement(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structured_matrices_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],
                     cwd=self.folder,staging=self.folder)
        self.assertIn('86 methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_strict_c_cpp_clients(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/structured_matrices_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if tool is None:continue
            target=self.folder/(compiler+'-structured.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                         source,self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
