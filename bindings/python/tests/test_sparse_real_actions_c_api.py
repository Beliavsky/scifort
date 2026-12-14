# SPDX-License-Identifier: MIT
"""Generated real sparse actions, norm witnesses and owned exponentials."""
import os
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
from scipy.linalg import expm
from scifort import _generated
from scifort.sparse import Sparse, SPARSE_GROUPS
from scifort.sparse_real_actions import REAL_ACTION_GROUPS
import test_quadrature_c_api as fixture

GROUPS=SPARSE_GROUPS+('sparse_iterative',)+REAL_ACTION_GROUPS
A=np.diag([-1.,.2,.5,1.])+np.diag([.2,-.3,.1],1)
B=np.array([1.,2.,-1.,.5])


class RealSparseActionTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label=os.environ.get('REAL_ACTION_BUILD_LABEL','real-sparse-actions')
    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups={g:getattr(_generated,g.capitalize())(cls.library) for g in GROUPS}
        cls.api=Sparse(cls.groups);cls.solvers=cls.api.linalg
    def near(self,actual,expected):
        np.testing.assert_allclose(actual,expected,rtol=2e-9,atol=2e-10)
    def test_exponential_vector_block_and_interval_entries(self):
        with self.api.from_dense(A) as a:
            for b in (B,np.column_stack((B,2*B)),np.empty((4,0))):
                result=self.solvers.expm_multiply(a,b,t=.3,tol=1e-12)
                self.assertEqual(result.info,0);self.near(result.y,expm(.3*A)@b)
                for endpoint in (True,False):
                    result=self.solvers.expm_multiply(a,b,start=-.1,stop=.2,num=4,
                                                     endpoint=endpoint,tol=1e-12)
                    self.assertEqual(result.info,0)
                    self.near(result.y,np.stack([expm(t*A)@b for t in np.linspace(-.1,.2,4,endpoint=endpoint)]))
    def test_norm_lower_bound_exact_probes_and_witnesses(self):
        matrix=np.array([[1.,-3.,0.,.2],[2.,1.,-1.,0.],[0.,2.,4.,-.4],[1.,0.,2.,3.]])
        with self.api.from_dense(matrix) as a:
            for width in (1,2,4):
                result=self.solvers.onenormest(a,t=width)
                self.assertEqual(result.info,0)
                self.assertGreaterEqual(result.estimate,0.)
                self.assertLessEqual(result.estimate,np.linalg.norm(matrix,1)*(1+1e-14))
                self.near(np.linalg.norm(result.v,1),1.)
                self.near(result.w,matrix@result.v)
                self.near(np.linalg.norm(result.w,1),result.estimate)
                if width==4:self.near(result.estimate,np.linalg.norm(matrix,1))
    def test_owned_sparse_exponential_independence_and_rollback(self):
        with self.api.from_dense(A) as a:
            result=self.solvers.expm(a,block_size=2,tol=1e-12)
            self.near(result.toarray(),expm(A))
            with self.api.from_dense(np.eye(4)) as destination:
                raw=self.groups['sparse_real_exponential']
                self.assertLess(raw.expm(a._handle,destination=destination._handle,drop_tol=-1.).status,0)
                self.near(destination.toarray(),np.eye(4))
                self.assertEqual(raw.expm(a._handle,destination=a._handle).status,9)
                self.near(a.toarray(),A)
        with result:self.near(result.toarray(),expm(A))
    def test_analytic_and_matrix_free_functions_with_scaling(self):
        f=lambda h:np.eye(h.shape[0])+.2*h+h@h
        expected=np.eye(4)+.2*.3*A+.3**2*(A@A)
        with self.api.from_dense(A) as a:
            result=self.solvers.funm_multiply(a,B,f,t=.3)
            self.assertEqual(result.info,0);self.near(result.y,expected@B)
        def matvec(x):
            self.assertFalse(x.flags.writeable)
            return A@x
        result=self.solvers.funm_multiply_real_operator(4,B,matvec,f,t=.3)
        self.assertEqual(result.info,0);self.near(result.y,expected@B)
        result=self.solvers.funm_multiply_real_operator(4,B,matvec,expm,
            restart_every_m=2,max_restarts=1,rtol=0.,atol=0.)
        self.assertGreater(result.info,0);self.assertTrue(np.all(np.isfinite(result.y)))
    def test_empty_dimensions_and_invalid_inputs(self):
        with self.api.from_dense(np.empty((0,0))) as a:
            self.assertEqual(self.solvers.expm_multiply(a,[]).y.shape,(0,))
            norm=self.solvers.onenormest(a)
            self.assertEqual(norm.estimate,0.);self.assertEqual(norm.v.size,0);self.assertEqual(norm.w.size,0)
            with self.solvers.expm(a) as result:self.assertEqual(result.toarray().shape,(0,0))
        with self.api.from_dense(A) as a:
            with self.assertRaises(TypeError):self.solvers.expm_multiply(a,B.astype(complex))
            with self.assertRaises(TypeError):self.solvers.expm_multiply(a,np.ma.array(B))
            with self.assertRaises(ValueError):self.solvers.onenormest(a,t=0)
            with self.assertRaises(ValueError):self.solvers.expm_multiply(a,B,start=0,stop=1,num=0)
            raw=self.groups['sparse_real_expm_actions']
            short=raw.expm_vector(a._handle,B,n_y1=3)
            self.assertEqual(short.status,9);self.assertEqual(short.outputs['used_y1'],4)
    def test_callback_cleanup_snapshot_and_reentry(self):
        error=KeyboardInterrupt('real matrix function callback')
        def fail(h):raise error
        with self.api.from_dense(A) as a:
            with self.assertRaises(KeyboardInterrupt) as caught:self.solvers.funm_multiply(a,B,fail)
            self.assertIs(caught.exception,error)
        with self.api.from_dense(A) as a:
            def f(h):
                a.close()
                inner=self.solvers.funm_multiply_real_operator(4,B,lambda x:A@x,
                                                              lambda x:np.eye(x.shape[0]))
                self.assertEqual(inner.info,0)
                return np.eye(h.shape[0])+h
            result=self.solvers.funm_multiply(a,B,f)
            self.assertEqual(result.info,0);self.near(result.y,(np.eye(4)+A)@B)
    def test_concurrent_independent_actions(self):
        def run(i):
            matrix=A+.01*i*np.eye(4)
            with self.api.from_dense(matrix) as a, self.solvers.expm(a) as exponential:
                self.near(exponential.toarray(),expm(matrix))
                self.near(self.solvers.expm_multiply(a,B,t=.1).y,expm(.1*matrix)@B)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run,range(12)))
    def test_documented_example(self):
        guide=fixture.ROOT/'docs/sparse_real_actions_c_api.md'
        code=re.search(r'```python\n(.*?)```',guide.read_text(),re.S)[1]
        exec(compile(code,str(guide),'exec'),{'api':SimpleNamespace(sparse=self.api)})
    def test_strict_c_cpp_callbacks_and_owned_results(self):
        headers=['scifort_generated_'+g+'.h' for g in GROUPS]
        declarations='\n'.join((fixture.ROOT/'include'/h).read_text() for h in headers)
        def call(symbol,**overrides):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',declarations)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            args=dict(handle='&a',status='&status',info='&status',native_info='&native_info',a='a',
                destination='a',n_dense1='2',n_dense2='2',dense='dense',n_b1='2',n_y1='2',n='2',
                b='b',y='y',has_t='0',t='0.0',has_tracea='0',tracea='0.0',has_tol='0',tol='0.0',
                scaling_steps='&steps',products='&products',used_y1='&used',n_v1='2',n_w1='2',v='v',w='w',
                has_itmax='0',itmax='0',used_v1='&uv',used_w1='&uw',values_out='&estimate',
                has_drop_tol='0',drop_tol='0.0',has_block_size='0',block_size='0',
                matvec='mapping',matvec_context='&ctx',f='function_value',f_context='&ctx',
                has_rtol='0',rtol='0.0',has_atol='0',atol='0.0',has_restart_every_m='0',restart_every_m='0',
                has_max_restarts='0',max_restarts='0',has_assume_hermitian='0',assume_hermitian='0',
                cycles='&steps',update_norm='&update')
            args.update(overrides)
            return symbol+'('+','.join(args[n] for n in names)+');'
        lines=['\n'.join('#include "'+h+'"' for h in headers),'#include <math.h>',
            'struct context{int fail;};',
            'static int mapping(int n,const double*x,int m,double*y,void*data){',
            '(void)data;if(n!=2||m!=2)return 3;y[0]=-x[0]+.2*x[1];y[1]=.5*x[1];return 0;}',
            'static int function_value(int n,int m,const double*x,int p,int q,double*y,void*data){',
            'struct context*c=(struct context*)data;if(n!=m||p!=n||q!=m)return 3;',
            'for(int j=0;j<m;j++)for(int i=0;i<n;i++)y[i+n*j]=x[i+n*j]+(i==j?1:0);',
            'return c->fail?2:0;}',
            'int main(void){void*a=NULL,*destination=NULL;struct context ctx={0};',
            'double dense[4]={-1,0,.2,.5},b[2]={1,2},y[2],v[2],w[2],estimate,update;',
            'int status,native_info,steps,products,used,uv,uw,valid;',
            call('scifort_sparse_csr_create'),'if(status||!a)return 1;',
            call('scifort_sparse_core_csr_from_dense'),'if(status)return 2;',
            call('scifort_sparse_real_norm_estimator_onenormest',has_t='1',t='2'),
            'if(status||native_info||uv!=2||uw!=2||fabs(estimate-1)>1e-12)return 3;',
            'if(fabs(w[0]+v[0]-.2*v[1])>1e-12||fabs(w[1]-.5*v[1])>1e-12)return 4;',
            call('scifort_sparse_real_expm_actions_expm_vector',has_t='1',t='.2'),
            'if(status||native_info||used!=2||fabs(y[1]-2*exp(.1))>1e-10)return 5;',
            call('scifort_sparse_real_funm_funm_operator'),
            'if(status||native_info||fabs(y[0]-.4)>1e-10||fabs(y[1]-3)>1e-10)return 6;',
            'ctx.fail=1;y[0]=-71;y[1]=-71;native_info=-72;',
            call('scifort_sparse_real_funm_funm_operator'),
            'if(status!=8||y[0]!=-71||y[1]!=-71||native_info!=-72)return 7;',
            call('scifort_sparse_csr_create',handle='&destination'),'if(status)return 8;',
            call('scifort_sparse_real_exponential_expm',destination='destination'),
            'if(status||native_info)return 9;',
            call('scifort_sparse_core_valid_csr',a='destination',values_out='&valid'),
            'if(status||!valid)return 10;',
            call('scifort_sparse_csr_destroy'),
            call('scifort_sparse_core_valid_csr',a='destination',values_out='&valid'),
            'if(status||!valid)return 11;',call('scifort_sparse_csr_destroy',handle='&destination'),
            'if(status||a||destination)return 12;', 'return 0;}']
        source=self.folder/'real-action-client.c';source.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            tool=(str(self.compiler).replace('gfortran.exe',compiler+'.exe') if os.name=='nt' else shutil.which(compiler))
            if tool:
                exe=self.folder/(compiler+'-real-actions.exe')
                fixture.run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                             '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)
