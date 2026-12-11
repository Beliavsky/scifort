# SPDX-License-Identifier: MIT
"""Generated factor maps: typed routes, factor identities and portable C interfaces."""
import inspect
import json
import os
import shutil
import unittest
import numpy as np
from scipy import linalg
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._factor_maps import FACTOR_MAP_GROUPS
from build_library import ROOT,run_compiler,PLAN
import test_quadrature_c_api as fixture


class FactorMapsTests(unittest.TestCase):
    build_label='factor-maps-interface'
    roots=('src/c_api/generated/quadrature_generated.f90','src/c_api/generated/qr_real_generated.f90',
           'src/c_api/generated/qr_complex_generated.f90','src/c_api/generated/svd_real_generated.f90',PLAN['modules']['scifort_linalg_general_eigen'])+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in FACTOR_MAP_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in FACTOR_MAP_GROUPS}
        cls.api=LinearAlgebra(None,None,None,_generated.Qr_real(cls.library),_generated.Qr_complex(cls.library),
                             None,None,decompositions=cls.groups)
        cls.samples=json.loads((ROOT/'bindings/cabi_config/tests/fixtures/factor_maps_samples.json').read_text())

    @staticmethod
    def decode(record,category):
        if record['complex']:
            data=np.asarray(record['values'],dtype=float).reshape(-1,2);values=data[:,0]+1j*data[:,1]
        else:values=np.asarray(record['values'],dtype={'i32':np.int32,'i64':np.int64}.get(category,float))
        return values.reshape(record['shape'],order='F')

    def test_all_30_raw_typed_methods(self):
        self.assertEqual(len(self.samples),30)
        for sample in self.samples:
            with self.subTest(group=sample['group'],method=sample['method']):
                method=getattr(self.groups[sample['group']],sample['method'])
                values={a:self.decode(v,sample['categories'][a]) for a,v in sample['inputs'].items()}
                options=dict(sample['options']);parameters=inspect.signature(method).parameters
                options.update({d:v for d,v in sample['dimensions'].items() if d in parameters})
                if sample['method']=='qr_multiply':options['want_pivots']=1
                result=method(**values,**options);self.assertEqual(result.status,0)
                out=result.outputs;category='c' if sample['expected']['complex'] else sample['categories'].get('result_matrix','r')
                expected=self.decode(sample['expected'],category)
                method_name=sample['method']
                if method_name in ('diagsvd','qr_apply'):
                    np.testing.assert_allclose(out['result_matrix' if method_name=='diagsvd' else 'product'],expected,atol=3e-10,rtol=3e-10)
                elif method_name=='qr_multiply':
                    p=out['pivots']-1;np.testing.assert_array_equal(np.sort(p),[0,1])
                    if values['c'].ndim==2:
                        np.testing.assert_allclose(out['product']@out['r'],expected[:,p]*values['c'][0,0],atol=3e-10)
                    else:np.testing.assert_allclose(np.linalg.norm(out['product']),np.linalg.norm(values['c']),atol=3e-10)
                elif method_name=='cdf2rdf':
                    np.testing.assert_allclose(expected@out['vr'],out['vr']@out['wr'],atol=3e-10)
                elif method_name=='cossin':
                    np.testing.assert_allclose(out['u']@out['cs']@out.get('vh',out.get('vt')),expected,atol=3e-10)
                else:
                    left=linalg.block_diag(out['u1'],out['u2']);right=linalg.block_diag(out.get('v1h',out.get('v1t')),out.get('v2h',out.get('v2t')))
                    co=np.diag(np.cos(out['theta']));si=np.diag(np.sin(out['theta']))
                    np.testing.assert_allclose(left@np.block([[co,-si],[si,co]])@right,expected,atol=3e-10)

    def test_qr_multiply_mixed_types_pivoting_modes_vectors_and_conjugation(self):
        rng=np.random.default_rng(41)
        for m,n in ((4,2),(2,4),(3,3)):
            for ac,cc in ((False,False),(False,True),(True,False),(True,True)):
                a=rng.normal(size=(m,n))
                if ac:a=a+.3j*rng.normal(size=a.shape)
                for pivoting in (False,True):
                    # Mixed real-A/complex-C uses the native complex QR channel.
                    factor_a=a.astype(complex) if cc and not ac else a
                    if pivoting:q,r,p=linalg.qr(factor_a,mode='economic',pivoting=True)
                    else:q,r=linalg.qr(factor_a,mode='economic')
                    for mode in ('left','right'):
                        shape=(min(m,n),2) if mode=='left' else (2,m)
                        c=rng.normal(size=shape)
                        if cc:c=c+.25j*rng.normal(size=shape)
                        for conjugate in (False,True):
                            # Compare through the native factors to avoid imposing a phase gauge.
                            native_q,native_r=self.api.qr_multiply(a,np.eye(min(m,n),dtype=c.dtype),
                                mode='left',pivoting=pivoting)[:2]
                            answer=self.api.qr_multiply(a,c,mode,pivoting,conjugate)
                            op=native_q.conj() if conjugate else native_q
                            expected=op@c if mode=='left' else c@op
                            np.testing.assert_allclose(answer[0],expected,atol=3e-10,rtol=3e-10)
                            np.testing.assert_allclose(answer[1],native_r,atol=3e-10)
                            indices=answer[2] if pivoting else np.arange(n)
                            np.testing.assert_allclose(native_q@native_r,a[:,indices],atol=3e-10)
                            vector=c[:,0] if mode=='left' else c[0,:]
                            product=self.api.qr_multiply(a,vector,mode,pivoting,conjugate)[0]
                            np.testing.assert_allclose(product,op@vector if mode=='left' else vector@op,atol=3e-10)
                    # The backend-independent reconstruction also agrees with SciPy.
                    np.testing.assert_allclose(q@r,factor_a[:,p] if pivoting else factor_a,atol=3e-10)

    def test_qr_apply_reuses_compact_native_factors_and_mixed_inputs(self):
        rng=np.random.default_rng(43)
        for complex_values in (False,True):
            for m,n in ((4,2),(2,4)):
                a=rng.normal(size=(m,n))
                if complex_values:a=a+.3j*rng.normal(size=a.shape)
                af,tau,_=self.api.qr_factor(a)
                q,_=self.api.qr_unpack(af,tau,mode='economic')
                for mode in ('left','right'):
                    shape=(min(m,n),2) if mode=='left' else (2,m)
                    c=rng.normal(size=shape)+.2j*rng.normal(size=shape)
                    for conjugate in (False,True):
                        op=q.conj() if conjugate else q
                        expected=op@c if mode=='left' else c@op
                        np.testing.assert_allclose(self.api.qr_apply(af,tau,c,mode,conjugate),expected,atol=3e-10)
                        v=c[:,0] if mode=='left' else c[0]
                        np.testing.assert_allclose(self.api.qr_apply(af,tau,v,mode,conjugate),op@v if mode=='left' else v@op,atol=3e-10)

    def test_cossin_real_complex_partitions_signs_and_disabled_factors(self):
        rng=np.random.default_rng(47)
        for complex_values in (False,True):
            for m,p,q in ((2,1,1),(4,1,2),(5,3,1),(6,2,4)):
                a=rng.normal(size=(m,m))
                if complex_values:a=a+1j*rng.normal(size=a.shape)
                x=linalg.qr(a)[0]
                for swap in (False,True):
                    u,cs,vh=self.api.cossin(x,p,q,swap_sign=swap)
                    np.testing.assert_allclose(u@cs@vh,x,atol=3e-10)
                    np.testing.assert_allclose(u.conj().T@u,np.eye(m),atol=3e-10)
                    np.testing.assert_allclose(vh@vh.conj().T,np.eye(m),atol=3e-10)
                    left,theta,right=self.api.cossin(x,p,q,separate=True,swap_sign=swap)
                    ref=linalg.cossin(x,p,q,separate=True,swap_sign=swap)
                    np.testing.assert_allclose(theta,ref[1],atol=3e-10)
                    np.testing.assert_allclose(linalg.block_diag(*left)@cs@linalg.block_diag(*right),x,atol=3e-10)
                    for cu,cv in ((False,False),(False,True),(True,False)):
                        uu,middle,vv=self.api.cossin(x,p,q,swap_sign=swap,compute_u=cu,compute_vh=cv)
                        self.assertEqual(uu.shape,(m,m) if cu else (0,0));self.assertEqual(vv.shape,(m,m) if cv else (0,0))
                        np.testing.assert_allclose(middle,cs,atol=3e-10)
        for bad in (np.ones((2,2)),np.eye(3)*np.nan):
            with self.assertRaises(np.linalg.LinAlgError):self.api.cossin(bad)
        with self.assertRaises(ValueError):self.api.cossin(np.eye(3),0,1)

    def test_cdf2rdf_typed_channels_batches_pairs_and_empty_order(self):
        a=np.array([[1.,-2.],[2.,1.]])
        w=np.array([1+2j,1-2j]);v=np.array([[1,1],[-1j,1j]])
        for ww,vv,expected in ((w,v,a),(w.real,np.eye(2),np.eye(2)),
                               (w.real,np.eye(2)*(1+.25j),np.eye(2))):
            wr,vr=self.api.cdf2rdf(ww,vv)
            np.testing.assert_allclose(expected@vr,vr@wr,atol=3e-10)
            wb=np.stack([ww,2*ww]);vb=np.stack([vv,vv])
            rb,basis=self.api.cdf2rdf(wb,vb)
            np.testing.assert_allclose(np.stack([expected,2*expected])@basis,basis@rb,atol=3e-10)
        # Real roots may occur between nonreal pair members in native occurrence order.
        ww=np.array([1+2j,3,1-2j]);vv=np.zeros((3,3),complex)
        vv[:,0]=[1,-1j,0];vv[:,1]=[0,0,1];vv[:,2]=[1,1j,0]
        wr,vr=self.api.cdf2rdf(ww,vv);matrix=linalg.block_diag(a,3.)
        np.testing.assert_allclose(matrix@vr,vr@wr,atol=3e-10)
        wr,vr=self.api.cdf2rdf(np.empty(0),np.empty((0,0)));self.assertEqual(wr.shape,(0,0))
        with self.assertRaises(ValueError):self.api.cdf2rdf(np.empty((0,2)),np.empty((0,2,2)))
        with self.assertRaises(np.linalg.LinAlgError):self.api.cdf2rdf([1+2j,2+3j],np.eye(2))

    def test_diagsvd_all_types_batches_empty_rectangles_and_exact_int64(self):
        for dtype in (np.int32,np.int64,np.float64,np.complex128):
            for m,n in ((0,0),(0,3),(3,0),(2,4),(4,2)):
                s=np.arange(1,min(m,n)+1,dtype=dtype)
                if dtype==np.int64:s=s+np.int64(9007199254740993)
                if dtype==np.complex128:s=s+.25j*s
                expected=np.zeros((m,n),dtype=dtype)
                for i,value in enumerate(s):expected[i,i]=value
                actual=self.api.diagsvd(s,m,n)
                self.assertEqual(actual.dtype,np.dtype(dtype));np.testing.assert_array_equal(actual,expected)
                batch=self.api.diagsvd(np.stack([s,s]),m,n)
                np.testing.assert_array_equal(batch,np.stack([expected,expected]))
        with self.assertRaises(np.linalg.LinAlgError):self.api.diagsvd([1,2],3,4)
        with self.assertRaises(ValueError):self.api.diagsvd(np.empty((0,2)),2,2)
        with self.assertRaises(ValueError):self.api.diagsvd([], -1,0)
        with self.assertRaises(np.linalg.LinAlgError):self.api.diagsvd([np.nan,np.inf],2,2)
        raw=self.groups['svd_diagonal_r'].diagsvd([np.nan,np.inf],2,2)
        self.assertEqual(raw.status,0)
        np.testing.assert_array_equal(raw.outputs['result_matrix'],np.diag([np.nan,np.inf]))
        np.testing.assert_array_equal(self.api.diagsvd(s=[1.,2.],M=2,N=2),np.diag([1.,2.]))

    def test_diagsvd_legacy_group_fallback(self):
        # A previously constructed facade without the new groups still uses SVD.
        api=LinearAlgebra(None,_generated.Svd_real(self.library),None,None,None,None,None)
        np.testing.assert_array_equal(api.diagsvd(s=[1.,2.],M=2,N=2),np.diag([1.,2.]))
        with self.assertRaises(TypeError):api.diagsvd([1j],1,1)
        with self.assertRaises(np.linalg.LinAlgError):api.diagsvd([np.nan],1,1)

    def test_layouts_aliasing_invalid_flags_and_error_outputs(self):
        a=np.arange(1.,7.).reshape(3,2)
        for value in (a,a.astype('>f8'),np.repeat(a,2,axis=1)[:,::2]):
            q,r=self.api.qr_multiply(value,np.eye(2),mode='left')
            np.testing.assert_allclose(q@r,a,atol=3e-10)
        for bad in ('bad',None):
            with self.assertRaises(ValueError):self.api.qr_multiply(a,np.eye(2),mode=bad)
        with self.assertRaises(TypeError):self.api.qr_multiply(a,np.eye(2),mode='left',pivoting=1)
        with self.assertRaises(np.linalg.LinAlgError):self.api.qr_multiply(a,np.ones((3,2)),mode='left')
        wr,vr=self.api.cdf2rdf(np.diag(np.eye(2)),np.eye(2));np.testing.assert_array_equal(wr,np.eye(2))
        raw=self.groups['cs_decomp_complex'];x=np.ones((2,2),complex)
        sentinel=np.full((2,2),-71+2j,order='F')
        result=raw.cossin(x,1,1,urows=2,ucols=2,vrows=2,vcols=2,out={'u':sentinel})
        self.assertNotEqual(result.status,0);np.testing.assert_array_equal(sentinel,-71+2j)

    def test_native_exact_agreement_all_30_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/factor_maps_native.f90';target=self.folder/'native.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
        self.assertIn('30 factor-map methods',fixture.run([target],cwd=self.folder,env=self.environment))

    def test_original_native_programs_and_eigensolver_integration(self):
        for name in ('test_linalg_qr_multiply','test_linalg_cossin','test_linalg_cdf2rdf','test_linalg_cdf2rdf_eig',
                     'test_linalg_structure_diagsvd'):
            source=ROOT/'test'/(name+'.f90');target=self.folder/(name+'.exe')
            extra=[ROOT/'src/linalg_structure.f90'] if name=='test_linalg_structure_diagsvd' else []
            run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,*extra,source,*self.objects,'-o',target],cwd=self.folder,staging=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients_all_30_methods(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/factor_maps_client.c'
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=shutil.which(compiler)
            if not tool:continue
            target=self.folder/(compiler+'-factor-maps.exe')
            fixture.run([tool,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,
                         self.path,*(['-lm'] if os.name!='nt' else []),'-o',target],cwd=self.folder)
            self.assertIn('30 factor-map methods',fixture.run([target],cwd=self.folder,env=self.environment))
