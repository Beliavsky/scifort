# SPDX-License-Identifier: MIT
"""Native operator algorithms through generated real/complex C/Python interfaces."""
import inspect
import os
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.sparse.linalg import LinearOperator as ScipyOperator
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._matrixfree import MATRIXFREE_GROUPS
import test_quadrature_c_api as fixture
from build_library import ROOT,run_compiler


class MatrixFreeTests(unittest.TestCase):
    build_label='matrixfree-interface'
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in MATRIXFREE_GROUPS)
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in MATRIXFREE_GROUPS}
        cls.api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=cls.groups)

    def matrix(self,z=False,m=5,n=7):
        rng=np.random.default_rng(69)
        left=rng.normal(size=(m,2));right=rng.normal(size=(2,n))
        if z:left=left+.2j*rng.normal(size=left.shape);right=right+.3j*rng.normal(size=right.shape)
        return left@right

    def operator(self,a):
        return self.api.operator(a.shape,lambda x:a@x,lambda x:a.conj().T@x,dtype=a.dtype)

    def test_fixed_adaptive_id_and_svd(self):
        for z in (False,True):
            for m,n in ((5,7),(7,5),(4,4)):
                a=self.matrix(z,m,n);op=self.operator(a)
                for target in (2,1e-10):
                    options=dict(seed=17,oversampling=2)
                    if isinstance(target,float):options.update(verification_probes=6,return_error=True)
                    answer=self.api.interp_decomp_operator(op,target,return_skeleton=True,**options)
                    if isinstance(target,int):idx,proj,b=answer;k=target
                    else:
                        k,idx,proj,b,error=answer
                        self.assertLessEqual(error,1e-10);self.assertGreaterEqual(error,0)
                    self.assertEqual(k,2);self.assertEqual(b.shape,(m,k));self.assertEqual(proj.shape,(k,n-k))
                    np.testing.assert_array_equal(np.sort(idx),np.arange(n))
                    np.testing.assert_allclose(b,a[:,idx[:k]],rtol=2e-10,atol=2e-10)
                    np.testing.assert_allclose(b@proj,a[:,idx[k:]],rtol=2e-9,atol=2e-9)
                    factors=self.api.interpolative_svd_operator(op,target,**options)
                    u,s,v=factors[:3]
                    np.testing.assert_allclose((u*s)@v.conj().T,a,rtol=2e-9,atol=2e-9)
                    np.testing.assert_allclose(s,np.linalg.svd(a,compute_uv=False)[:2],rtol=2e-9,atol=2e-9)
                    np.testing.assert_allclose(u.conj().T@u,np.eye(k),atol=2e-9)
                    np.testing.assert_allclose(v.conj().T@v,np.eye(k),atol=2e-9)

    def test_all_20_generated_methods(self):
        seen=set()
        for z in (False,True):
            category='complex' if z else 'real';a=self.matrix(z);op=self.operator(a)
            for name,group in self.groups.items():
                if not name.endswith(category):continue
                methods={method for method in vars(type(group)) if not method.startswith('_')}
                for method in methods:
                    fun=getattr(group,method);parameters=inspect.signature(fun).parameters
                    options=dict(m=5,n=7,a=a,b=.25*a,k=2,eps=1e-10,seed=17,oversampling=2,
                        cap=5,verification_probes=6,want_skeleton=1,want_error=1,its=6,
                        matvec=op.matvec,rmatvec=op.rmatvec,mv=op.matvec,
                        matvec_a=op.matvec,rmatvec_a=op.rmatvec,
                        matvec_b=lambda x:.25*a@x,rmatvec_b=lambda x:.25*a.conj().T@x)
                    result=fun(**{k:v for k,v in options.items() if k in parameters})
                    self.assertEqual(result.status,0,(name,method));seen.add((name,method))
                    if 'rank' in result.outputs:self.assertEqual(result.outputs['rank'],2)
                    if 'estimate' in result.outputs:
                        factor=.75 if '_diff' in method else 1
                        np.testing.assert_allclose(result.outputs['estimate'],factor*np.linalg.norm(a,2),rtol=2e-5)
        self.assertEqual(len(seen),20)

    def test_all_20_methods_against_direct_native_calls(self):
        source=ROOT/'bindings/cabi_config/tests/fixtures/matrixfree_reference.f90'
        executable=self.folder/'matrixfree-reference.exe'
        run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,source,
                     *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
        records={}
        for line in fixture.run([executable],env=self.environment).splitlines():
            key,values=line.split(maxsplit=1);records[key]=np.fromstring(values,sep=' ')
        self.assertEqual(len(records),20)
        i=np.arange(1,5)[:,None];j=np.arange(1,6)[None,:]
        for z in (False,True):
            a=i+(1+i%2)*j
            if z:a=a+.2j*i*j
            op=self.operator(a);category='complex' if z else 'real'
            for suffix,item in (('dense',a),('operator',op)):
                self.assertAlmostEqual(self.api.estimate_spectral_norm(item,3,seed=17),
                                       records['spectral_'+suffix+'_'+category][0],places=11)
                self.assertAlmostEqual(self.api.estimate_spectral_norm_diff(item,.25*a,3,seed=17),
                                       records['spectral_diff_'+suffix+'_'+category][0],places=11)
                self.assertEqual(self.api.estimate_rank(item,1e-10,seed=17,oversampling=2),
                                 records['rank_'+suffix+'_'+category][0])
            for adaptive in (False,True):
                target=1e-10 if adaptive else 2;label='adaptive' if adaptive else 'fixed'
                options=dict(seed=17,oversampling=2)
                if adaptive:options.update(verification_probes=6,return_error=True)
                native=records['id_'+label+'_'+category];offset=0
                if adaptive:self.assertEqual(native[0],2);offset=1
                idx=native[offset:offset+5].astype(int)-1;offset+=5
                def matrix(values,offset,shape):
                    count=int(np.prod(shape));width=2 if z else 1
                    part=values[offset:offset+width*count]
                    if z:part=part[::2]+1j*part[1::2]
                    return part.reshape(shape,order='F'),offset+width*count
                proj,offset=matrix(native,offset,(2,3));b,offset=matrix(native,offset,(4,2))
                expected=np.empty(a.shape,dtype=a.dtype);expected[:,idx[:2]]=b;expected[:,idx[2:]]=b@proj
                result=self.api.interp_decomp_operator(op,target,return_skeleton=True,**options)
                if adaptive:
                    k,ii,pp,bb,error=result
                    np.testing.assert_allclose(error,native[-1],atol=3e-12)
                else:ii,pp,bb=result
                actual=np.empty(a.shape,dtype=a.dtype);actual[:,ii[:2]]=bb;actual[:,ii[2:]]=bb@pp
                np.testing.assert_allclose(actual,expected,rtol=2e-10,atol=2e-10)
                native=records['svd_'+label+'_'+category];offset=1 if adaptive else 0
                u,offset=matrix(native,offset,(4,2));s=native[offset:offset+2];offset+=2
                v,offset=matrix(native,offset,(5,2))
                result=self.api.interpolative_svd_operator(op,target,**options);uu,ss,vv=result[:3]
                np.testing.assert_allclose(ss,s,rtol=2e-10,atol=2e-10)
                np.testing.assert_allclose((uu*ss)@vv.conj().T,(u*s)@v.conj().T,rtol=2e-10,atol=2e-10)
                if adaptive:np.testing.assert_allclose(result[-1],native[-1],atol=3e-12)

    def test_norms_rank_and_scipy_operator_protocol(self):
        for z in (False,True):
            a=self.matrix(z);op=self.operator(a)
            scipy_op=ScipyOperator(a.shape,matvec=op.matvec,rmatvec=op.rmatvec,dtype=op.dtype)
            for item in (a,op,scipy_op):
                np.testing.assert_allclose(self.api.estimate_spectral_norm(item),np.linalg.norm(a,2),rtol=2e-10)
                self.assertEqual(self.api.estimate_rank(item,1e-10),2)
                for b in (.25*a,self.operator(.25*a)):
                    np.testing.assert_allclose(self.api.estimate_spectral_norm_diff(item,b),
                                               .75*np.linalg.norm(a,2),rtol=2e-10)
            forward=self.api.operator(a.shape,op.matvec,dtype=op.dtype)
            self.assertEqual(self.api.estimate_rank(forward,1e-10),2)
            self.assertEqual(self.api.estimate_spectral_norm_diff(a,a),0)
            with self.assertRaises(TypeError):self.api.estimate_spectral_norm(forward)
            with self.assertRaises(TypeError):self.api.interp_decomp_operator(forward,2)

    def test_optional_start_seed_extremes_and_absence(self):
        p=2147483646
        for z in (False,True):
            a=self.matrix(z);op=self.operator(a);start=np.ones(7,dtype=a.dtype)
            for seed in (-(2**63),-(2**63)+1,-p-1,-p,-1,0,1,p,2**63-1):
                for item in (a,op):
                    value=self.api.estimate_spectral_norm(item,3,seed=seed)
                    self.assertEqual(value,self.api.estimate_spectral_norm(item,3,seed=seed%p))
                    self.assertEqual(self.api.estimate_rank(item,1e-10,seed=seed),
                                     self.api.estimate_rank(item,1e-10,seed=seed%p))
                idx,proj=self.api.interp_decomp_operator(op,2,seed=seed)
                ii,pp=self.api.interp_decomp_operator(op,2,seed=seed%p)
                np.testing.assert_array_equal(idx,ii);np.testing.assert_array_equal(proj,pp)
            for item in (a,op):
                expected=np.linalg.norm(a@(start/np.linalg.norm(start)))
                np.testing.assert_allclose(self.api.estimate_spectral_norm(item,0,start=start),expected,rtol=2e-14)
                self.assertEqual(self.api.estimate_spectral_norm(item,3,start=start,seed=1),
                                 self.api.estimate_spectral_norm(item,3,start=start,seed=2))
            defaults=self.api.interp_decomp_operator(op,1e-10)
            explicit=self.api.interp_decomp_operator(op,1e-10,seed=20261110,oversampling=8,verification_probes=16)
            self.assertEqual(defaults[0],explicit[0])
            for x,y in zip(defaults[1:],explicit[1:]):np.testing.assert_array_equal(x,y)

    def test_empty_zero_and_capacity_failures(self):
        for z in (False,True):
            category='complex' if z else 'real'
            for m,n in ((0,0),(0,4),(4,0),(3,4)):
                a=np.zeros((m,n),dtype=complex if z else float);op=self.operator(a)
                self.assertEqual(self.api.estimate_spectral_norm(op),0)
                self.assertEqual(self.api.estimate_rank(op,1e-8),0)
                k,idx,proj,b,error=self.api.interp_decomp_operator(op,1e-8,return_skeleton=True,return_error=True)
                self.assertEqual(k,0);self.assertEqual(b.shape,(m,0));self.assertEqual(proj.shape,(0,n))
                u,s,v=self.api.interpolative_svd_operator(op,0)
                self.assertEqual(u.shape,(m,0));self.assertEqual(s.shape,(0,));self.assertEqual(v.shape,(n,0))
            a=self.matrix(z);op=self.operator(a)
            for family,method in (('operator_id_','id_adaptive'),('operator_svd_','svd_adaptive')):
                fun=getattr(self.groups[family+category],method)
                outputs=(dict(idx=np.full(7,-71,dtype=np.int32),
                              proj=np.full((1,7),-72,dtype=a.dtype,order='F'))
                         if family=='operator_id_' else
                         dict(u=np.full((5,1),-72,dtype=a.dtype,order='F'),
                              s=np.full(1,-74.),v=np.full((7,1),-72,dtype=a.dtype,order='F')))
                result=fun(5,7,1e-10,op.matvec,op.rmatvec,cap=1,out=outputs)
                self.assertEqual(result.status,9);self.assertEqual(result.outputs['k'],2)
                for key,array in result.outputs.items():
                    if isinstance(array,np.ndarray):np.testing.assert_array_equal(array,-72 if array.dtype.kind=='c' else 0)

    def test_callback_exceptions_shapes_reentry_concurrency(self):
        for z in (False,True):
            a=self.matrix(z);error=KeyboardInterrupt('matrix-free product failed');count=[]
            def failed(x):count.append(1);raise error
            for item in (self.api.operator(a.shape,failed,failed,dtype=a.dtype),):
                for call in (lambda:self.api.estimate_spectral_norm(item),lambda:self.api.estimate_rank(item,1e-8),
                    lambda:self.api.interp_decomp_operator(item,2),lambda:self.api.interpolative_svd_operator(item,2)):
                    count.clear()
                    with self.assertRaises(KeyboardInterrupt) as caught:call()
                    self.assertIs(caught.exception,error);self.assertEqual(len(count),1)
            group=self.groups['operator_id_'+('complex' if z else 'real')]
            outputs=dict(idx=np.full(7,-71,dtype=np.int32),
                         proj=np.full((2,7),-72,dtype=a.dtype,order='F'),
                         skeleton=np.full((5,2),-73,dtype=a.dtype,order='F'))
            with self.assertRaises(KeyboardInterrupt):
                group.id_fixed(5,7,2,failed,failed,cap=2,want_skeleton=1,out=outputs)
            for key,value in outputs.items():
                np.testing.assert_array_equal(value,{'idx':-71,'proj':-72,'skeleton':-73}[key])
            wrong=self.api.operator(a.shape,lambda x:np.ones(2),lambda x:np.ones(2),dtype=a.dtype)
            with self.assertRaises(ValueError):self.api.estimate_spectral_norm(wrong)
        a=self.matrix();visits=[]
        def product(x):
            self.assertFalse(x.flags.writeable);visits.append(1)
            self.assertEqual(self.api.estimate_rank(a,1e-10),2)
            return a@x
        self.api.estimate_spectral_norm(self.api.operator(a.shape,product,lambda x:a.T@x))
        self.assertTrue(visits)
        def work(seed):
            op=self.operator(a)
            return self.api.estimate_spectral_norm(op,seed=seed),self.api.estimate_rank(op,1e-10,seed=seed)
        serial=list(map(work,range(12)))
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertEqual(list(pool.map(work,range(12))),serial)

    def test_invalid_parameters_and_operator_contracts(self):
        a=self.matrix();op=self.operator(a)
        for value in (None,True,1.5):
            with self.assertRaises(TypeError):self.api.estimate_spectral_norm(a,seed=value)
        for seed in (-(2**63)-1,2**63):
            with self.assertRaises((ValueError,OverflowError)):self.api.estimate_rank(a,1e-8,seed=seed)
        for its in (-1,):
            with self.assertRaises(np.linalg.LinAlgError):self.api.estimate_spectral_norm(op,its)
        for eps in (-1,1,np.nan,np.inf):
            with self.assertRaises(np.linalg.LinAlgError):self.api.estimate_rank(op,eps)
        for over in (0,-1):
            with self.assertRaises(np.linalg.LinAlgError):self.api.estimate_rank(op,1e-8,oversampling=over)
        for shape in ((-1,2),(1,2,3)):
            with self.assertRaises(ValueError):self.api.operator(shape,lambda x:x)
        for shape in ((True,2),(1.5,2)):
            with self.assertRaises(TypeError):self.api.operator(shape,lambda x:x)
        for dtype in (None,object,'U1'):
            with self.assertRaises(TypeError):self.api.operator((2,2),lambda x:x,dtype=dtype)
        for start in (np.ones(6),np.zeros(7),np.full(7,np.nan)):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):self.api.estimate_spectral_norm(op,start=start)
        with self.assertRaises(ValueError):self.api.estimate_spectral_norm_diff(a,np.ones((2,3)))
        with self.assertRaises(ValueError):self.api.interp_decomp_operator(op,2,return_error=True)
        with self.assertRaises(ValueError):self.api.interpolative_svd_operator(op,2,verification_probes=4)

    def test_nonfinite_inputs_and_products(self):
        for z in (False,True):
            for value in (np.nan,np.inf,-np.inf):
                a=self.matrix(z);a[0,0]=value
                for call in (lambda:self.api.estimate_spectral_norm(a),
                             lambda:self.api.estimate_rank(a,1e-8)):
                    with self.assertRaises(np.linalg.LinAlgError):call()
                dtype=complex if z else float
                op=self.api.operator((5,7),lambda x:np.full(5,value,dtype=dtype),
                                     lambda x:np.full(7,value,dtype=dtype),dtype=dtype)
                for call in (lambda:self.api.estimate_spectral_norm(op),
                             lambda:self.api.estimate_rank(op,1e-8),
                             lambda:self.api.interp_decomp_operator(op,2),
                             lambda:self.api.interpolative_svd_operator(op,2)):
                    with self.assertRaises(np.linalg.LinAlgError):call()

    def test_all_headers_strict_c_and_cpp_clients(self):
        lines=['#include <math.h>','#include <stdint.h>','#include <stddef.h>']
        for group in MATRIXFREE_GROUPS:lines.append('#include "scifort_generated_'+group+'.h"')
        lines += ['struct context {int z,fail,count;double scale;};',
            'static int product(int n,const double*x,int m,double*y,void*data){',
            ' struct context*c=(struct context*)data;c->count++;if(c->fail)return 41;',
            ' if(n!=m){return 42;}',
            ' for(int i=0;i<n*c->z;i++){y[i]=c->scale*x[i];}',
            ' return 0;}',
            'int main(void){',' int status=0,k=0,rank=0,idx[2]={0,0};',
            ' double a[8],b[8],proj[8],skeleton[8],u[8],s[2],v[8],estimate,error,start[4]={1,0,1,0};',
            ' struct context ca={1,0,0,1},cb={1,0,0,.25};']
        count=0
        for group in MATRIXFREE_GROUPS:
            text=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            category='complex' if group.endswith('complex') else 'real';z=2 if category=='complex' else 1
            for symbol,parameters in re.findall(r'void (\w+)\(([^;]+)\);',text):
                count+=1
                names=re.findall(r'\barg_(\w+)\b',parameters)
                values=dict(cols='2',rows='2',cap='2',m='2',n='2',k='&k' if 'int * arg_k' in parameters else '2',
                    eps='1e-10',a='a',b='b',idx='idx',proj='proj',skeleton='skeleton',u='u',s='s',v='v',
                    estimate='&estimate',rank='&rank',estimated_error='&error',status='&status',
                    seed='INT64_C(17)',has_seed='1',oversampling='2',has_oversampling='1',
                    verification_probes='4',has_verification_probes='1',want_skeleton='1',want_error='1',
                    has_start='0',start='start',its='3',has_its='1')
                for arg in ('matvec','rmatvec','mv','matvec_a','rmatvec_a','matvec_b','rmatvec_b'):
                    values[arg]='product';values[arg+'_context']='&cb' if arg.endswith('_b') else '&ca'
                lines += [f' ca.z={z};cb.z={z};ca.count=0;cb.count=0;',
                    ' for(int i=0;i<8;i++){a[i]=0;b[i]=0;u[i]=-71;v[i]=-71;skeleton[i]=-71;proj[i]=-71;}',
                    f' a[0]=1;a[{3*z}]=1;b[0]=.25;b[{3*z}]=.25;',
                    ' k=-71;rank=-71;estimate=-71;error=-71;',
                    ' '+symbol+'('+','.join(values[n] for n in names)+');',f' if(status)return {count};']
                if 'estimate' in names:
                    expected='.75' if 'diff' in symbol else '1'
                    lines.append(f' if(fabs(estimate-{expected})>1e-12)return 31;')
                if 'rank' in names:lines.append(' if(rank!=2)return 32;')
                if 'idx' in names:lines.append(' if(idx[0]+idx[1]!=3 || idx[0]==idx[1])return 33;')
                if 'u' in names:
                    lines += [' if(fabs(s[0]-1)>1e-12 || fabs(s[1]-1)>1e-12)return 34;']
                if 'int * arg_k' in parameters:lines.append(' if(k!=2)return 35;')
                if 'estimated_error' in names:lines.append(' if(error<0 || error>1e-10)return 36;')
                if 'matvec' in names or 'mv' in names or 'matvec_a' in names:
                    nullable=dict(values)
                    nullable[next(n for n in ('matvec','mv','matvec_a') if n in names)]='NULL'
                    lines += [' ca.count=0;cb.count=0;',
                        ' '+symbol+'('+','.join(nullable[n] for n in names)+');',
                        ' if(status!=9 || ca.count!=0 || cb.count!=0)return 43;']
                    lines += [' ca.fail=1;ca.count=0;cb.count=0;k=-71;rank=-71;estimate=-71;',
                        ' for(int i=0;i<8;i++){u[i]=-71;v[i]=-71;skeleton[i]=-71;proj[i]=-71;}',
                        ' '+symbol+'('+','.join(values[n] for n in names)+');',
                        ' if(status!=8 || ca.count!=1 || cb.count!=0)return 37;',
                        ' ca.fail=0;']
                    if 'estimate' in names:lines.append(' if(estimate!=-71)return 38;')
                    if 'rank' in names:lines.append(' if(rank!=-71)return 39;')
                    if 'u' in names:lines.append(' if(u[0]!=-71 || v[0]!=-71)return 40;')
        lines+=[' return 0;','}']
        self.assertEqual(count,20)
        client=self.folder/'matrixfree-client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            executable=self.folder/(compiler+'-matrixfree.exe')
            fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',client,self.path,'-o',executable])
            fixture.run([executable],env=self.environment)

    def test_dependent_native_regressions(self):
        for name in ('linalg_interpolative_operator','linalg_interpolative_svd_operator',
                     'linalg_spectral_norm','linalg_estimate_rank','linalg_estimator_seed_bounds'):
            with self.subTest(program=name):
                source=ROOT/'test'/('test_'+name+'.f90')
                executable=self.folder/(name+'.exe')
                run_compiler(self.compiler,[*self.flags,'-I',self.folder,'-J',self.folder,source,
                             *self.objects,'-o',executable],cwd=self.folder,staging=self.folder)
                output=fixture.run([executable],env=self.environment)
                self.assertRegex(output.lower(),r'\bpass(?:ed)?\b')


if __name__=='__main__':unittest.main()
