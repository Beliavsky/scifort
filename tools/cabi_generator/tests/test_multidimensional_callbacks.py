# SPDX-License-Identifier: MIT
"""Non-pure vector callbacks: mixed signatures, owned inputs and failure rollback."""
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE="""module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: evaluate_vector,evaluate_scalar
abstract interface
 subroutine mapping(x,y)
  import c_double
  implicit none
  real(c_double),intent(in) :: x(:) !! inputs; unrestricted length
  real(c_double),intent(out) :: y(:) !! outputs; unrestricted length
 end subroutine
 function reduction(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x(:) !! inputs; unrestricted length
  real(c_double) :: value
 end function
end interface
contains
recursive subroutine evaluate_vector(x,func,y,total,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 !! @dimension m = size(y)
 !! @require m >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); inputs
 procedure(mapping) :: func !! vector mapping
 real(c_double),intent(out) :: y(:) !! shape (m); outputs
 real(c_double),intent(out) :: total !! sum of output values
 integer,intent(out) :: status !! call status
 call func(x,y)
 total=sum(y)
 call func(x,y)
 total=total+sum(y)
 status=0
end subroutine
recursive subroutine evaluate_scalar(x,func,total,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); inputs
 procedure(reduction) :: func !! non-pure scalar reduction
 real(c_double),intent(out) :: total !! scalar callback result
 integer,intent(out) :: status !! call status
 total=func(x)
 status=0
end subroutine
end module
"""


class MultidimensionalCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs
    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='input length',m='output length',x='inputs',func='mapping',
            context='caller context',y='outputs',total='sum',status='call status')
        vector=dict(symbol='example_evaluate_vector',dimensions=[dict(name='n',minimum=0),dict(name='m',minimum=0)],
            shapes=dict(x=['n'],y=['m']),status_argument='status',invalid_status=1,shape_contract=True,
            description='Evaluate vector callbacks.',callbacks=dict(func=dict(interface='mapping',
            signature='real_vector_to_real_vector',context='context',error_status=8)))
        scalar=dict(symbol='example_evaluate_scalar',dimensions=[dict(name='n',minimum=0)],
            shapes=dict(x=['n']),status_argument='status',invalid_status=1,shape_contract=True,
            description='Evaluate non-pure scalar callbacks.',callbacks=dict(func=dict(interface='reduction',
            signature='real_vector_to_real_impure',context='context')))
        self.config['subroutines']=dict(evaluate_vector=vector,evaluate_scalar=scalar)
        self.policy['array_groups']['optional']['output_dimensions']=dict(evaluate_vector=dict(m=3))

    def test_contract_and_rejections(self):
        generate.generate(self.config,self.root)
        for source in (SOURCE.replace('function reduction(x)','pure function reduction(x)'),
                       SOURCE.replace('intent(in) :: x(:)','intent(inout) :: x(:)',1),
                       SOURCE.replace('intent(out) :: y(:)','intent(out) :: y(:,:)',1)):
            self.source.write_text(source)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(SOURCE)
        for status in (0,True,-1,2**31):
            self.config['subroutines']['evaluate_vector']['callbacks']['func']['error_status']=status
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text("""#include "adapter.h"
#include <stddef.h>
struct context {int calls,fail;};
static int mapping(int nx,const double *x,int ny,double *y,void *context) {
 struct context *c=(struct context *)context;int i;double s=0;c->calls++;
 for(i=0;i<nx;i++)s+=x[i];
 for(i=0;i<ny;i++)y[i]=s+i;
 return c->fail && c->calls==2 ? 5 : 0;
}
static double reduction(int nx,const double *x,void *context) {
 struct context *c=(struct context *)context;int i;double s=0;c->calls++;
 for(i=0;i<nx;i++)s+=x[i];
 return s;
}
int main(void) {
 double x[2]={1,2},y[3],total;int status;struct context c={0,0};
 example_evaluate_vector(2,3,x,mapping,&c,y,&total,&status);
 if(status || total!=24 || y[0]!=3 || y[2]!=5 || c.calls!=2) return 1;
 example_evaluate_scalar(2,x,reduction,&c,&total,&status);
 if(status || total!=3 || c.calls!=3) return 2;
 c.calls=0;c.fail=1;y[0]=-99;total=-99;
 example_evaluate_vector(2,3,x,mapping,&c,y,&total,&status);
 if(status!=8 || y[0]!=-99 || total!=-99) return 3;
 c.calls=0;c.fail=0;
 example_evaluate_vector(0,0,x,mapping,&c,y,&total,&status);
 return status || total!=0 || c.calls!=2;
}
""",encoding='ascii')
        script=self.root/'check.py'
        script.write_text("""import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
saved=[]
def mapping(x):
 assert not x.flags.writeable
 saved.append(x)
 return np.arange(3)+sum(x)
r=api.evaluate_vector([1.,2.],mapping)
assert r.status==0 and r.outputs['total']==24
np.testing.assert_array_equal(r.outputs['y'],[3,4,5])
np.testing.assert_array_equal(saved[0],[1,2])
assert api.evaluate_scalar([1,2],lambda x:sum(x)).outputs['total']==3
assert api.evaluate_scalar([],sum).outputs['total']==0
assert api.evaluate_vector([],lambda x:[],m=0).status==0
out=np.full(3,-99.);error=KeyboardInterrupt('vector mapping');calls=[]
def broken(x):
 calls.append(x)
 if len(calls)==2:raise error
 return np.arange(3)
try:api.evaluate_vector([1,2],broken,out={'y':out})
except KeyboardInterrupt as e:assert e is error
else:raise AssertionError('lost exception')
np.testing.assert_array_equal(out,-99)
for func in (lambda x:1,lambda x:[1,2],lambda x:[1j]*3,lambda x:['a']*3):
 try:api.evaluate_vector([1,2],func,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('bad vector result accepted')
 np.testing.assert_array_equal(out,-99)
def mutate(x):x[0]=0;return 1
try:api.evaluate_scalar([1,2],mutate)
except ValueError:pass
else:raise AssertionError('input mutation accepted')
def nested(x):return api.evaluate_vector(x,lambda t:np.arange(3)+sum(t)).outputs['y']
np.testing.assert_array_equal(api.evaluate_vector([1,2],nested).outputs['y'],[3,4,5])
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(lambda k:api.evaluate_scalar([k],sum).outputs['total'],range(8)))
np.testing.assert_array_equal(results,np.arange(8))
""",encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,library,'-o',exe],folder);run([exe],folder)
            run(['python',script,self.root/'python',library],folder)


del _Fixture
