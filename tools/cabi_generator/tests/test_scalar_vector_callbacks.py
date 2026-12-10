# SPDX-License-Identifier: MIT
"""Independent scalar/vector callbacks with owned parameter copies and mixed ABI signatures."""
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
import test_scalar_callbacks as scalar
from test_generator import run
import generate

INTERFACE=''' function parameter_map(x,params) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar input
  real(c_double),intent(in) :: params(:) !! caller parameters; unrestricted length
  real(c_double) :: value
 end function
'''
BODY='''recursive subroutine evaluate_params(x,params,func,y,status)
 !! @dimension n = size(x)
 !! @dimension m = size(params)
 !! @require n >= 0
 !! @require m >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input points
 real(c_double),intent(in) :: params(:) !! shape (m); arbitrary parameters; empty permitted
 procedure(parameter_map) :: func !! synchronous scalar/vector callback
 real(c_double),intent(out) :: y(:) !! shape (n); evaluations with full and empty parameter vectors
 integer,intent(out) :: status !! zero on success
 integer :: i
 do i=1,size(x)
  y(i)=func(x(i),params)+func(x(i),[real(c_double)::])
 end do
 status=0
end subroutine
'''
SOURCE=scalar.SOURCE.replace('public :: evaluate,vector_summary','public :: evaluate,vector_summary,evaluate_params')
SOURCE=SOURCE.replace('end interface',INTERFACE+'end interface')
SOURCE=SOURCE.rsplit('end module',1)[0]+BODY+'''end module
'''

class ScalarVectorCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        scalar.ScalarCallbackTests.setUp(self)
        self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs'].update(m='parameter count',params='arbitrary parameters')
        self.config['subroutines']['evaluate_params']=dict(symbol='example_evaluate_params',
            dimensions=[dict(name='n',minimum=0),dict(name='m',minimum=0)],
            shapes=dict(x=['n'],params=['m'],y=['n']),status_argument='status',invalid_status=1,
            shape_contract=True,description='Evaluate scalar/vector callbacks.',
            callbacks=dict(func=dict(interface='parameter_map',signature='real_and_vector_to_real',context='context')))

    def test_metadata_and_rejections(self):
        out=generate.generate(self.config,self.root)
        self.assertEqual(out,generate.generate(self.config,self.root))
        self.assertIn('double (*arg_func)(double, int, const double *, void *)',out[self.root/'adapter.h'])
        text=out[self.root/'adapter.f90']
        self.assertIn('size(cg_params,kind=c_size_t)',text)
        for source in (SOURCE.replace('function parameter_map','pure function parameter_map',1),
                       SOURCE.replace('intent(in) :: params(:) !! caller','intent(out) :: params(:) !! caller'),
                       SOURCE.replace('params(:) !! caller','params(:,:) !! caller'),
                       SOURCE.replace('params(:) !! caller','params !! caller'),
                       SOURCE.replace('intent(in) :: x !! scalar input','intent(in) :: x(:) !! scalar input')):
            self.source.write_text(source,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        out=self.python_outputs();out.update(generate.generate(self.config,self.root))
        for path,text in out.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
static double callback(double x,int n,const double *p,void *context) {
 double total=x+*(const double *)context;int i;
 for(i=0;i<n;i++) total+=p[i];
 return total;
}
static double scalar(double x,void *context) {(void)context;return x;}
int main(void) {
 double x[2]={1,2},p[2]={3,4},out[2],offset=.5,total;int status;
 example_evaluate_params(2,2,x,p,callback,&offset,out,&status);
 if(status || out[0]!=10 || out[1]!=12) return 1;
 example_evaluate(2,x,scalar,NULL,out,&total,&status);
 if(status || out[0]!=1 || out[1]!=2) return 2;
 out[0]=-99;
 example_evaluate_params(2,2,x,p,NULL,NULL,out,&status);
 return status!=1 || out[0]!=-99;
}
''',encoding='ascii')
        script=self.root/'check.py'
        script.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]));saved=[]
def callback(x,params):
 assert type(x) is float and not params.flags.writeable
 saved.append(params);return x+np.sum(params)
r=api.evaluate_params([1.,2.],[3.,4.],callback)
np.testing.assert_array_equal(r.outputs['y'],[9,11]);assert r.status==0
np.testing.assert_array_equal(saved[0],[3,4]);assert saved[1].shape==(0,)
np.testing.assert_array_equal(api.evaluate_params([1.],[],callback).outputs['y'],[2])
assert api.evaluate_params([],[],callback).outputs['y'].shape==(0,)
class Failure(BaseException):pass
error=Failure('parameters');out=np.full(2,-99.)
def broken(x,p):raise error
try:api.evaluate_params([1.,2.],[3.],broken,out={'y':out})
except Failure as caught:assert caught is error
else:raise AssertionError('callback failure swallowed')
np.testing.assert_array_equal(out,-99)
def mutate(x,p):p[0]=3;return x
try:api.evaluate_params([1.],[2.],mutate)
except ValueError:pass
else:raise AssertionError('callback parameters writable')
def nested(x,p):return api.evaluate_params([x],p,lambda v,a:v+sum(a)).outputs['y'][0]
np.testing.assert_array_equal(api.evaluate_params([1.],[2.],nested).outputs['y'],[6])
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(lambda i:api.evaluate_params([float(i)],[3.],callback).outputs['y'][0],range(12)))
np.testing.assert_array_equal(results,2*np.arange(12)+3)
''',encoding='ascii')
        for i,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(i);folder.mkdir();lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared',
                 '-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
