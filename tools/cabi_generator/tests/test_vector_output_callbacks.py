# SPDX-License-Identifier: MIT
"""Scalar/vector-output callbacks: generic C status, deferred Python errors and rollback."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE="""module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: evaluate
abstract interface
 subroutine mapping(x,y)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar input
  real(c_double),intent(out) :: y(:) !! outputs; unrestricted length
 end subroutine
end interface
contains
recursive subroutine evaluate(x,func,y,total,status)
 !! @dimension n = size(y)
 !! @require n >= 0
 real(c_double),intent(in) :: x !! evaluation point
 procedure(mapping) :: func !! vector mapping
 real(c_double),intent(out) :: y(:) !! shape (n); caller-sized result
 real(c_double),intent(out) :: total !! sum of final vector
 integer,intent(out) :: status !! call status
 call func(x,y)
 total=sum(y)
 call func(x+1,y)
 total=total+sum(y)
 status=0
end subroutine
end module
"""


class VectorOutputCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs
    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='output length',x='scalar input',func='caller mapping',
            context='borrowed context',y='vector result',total='sum of results',status='call status')
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(y=['n']),status_argument='status',
            invalid_status=1,description='Map scalar to vectors.',shape_contract=True,
            callbacks=dict(func=dict(interface='mapping',signature='real_to_real_vector',
                                    context='context',error_status=8))))
        self.policy['array_groups']['optional']['output_dimensions']=dict(evaluate=dict(n=3))

    def test_contract_rejections(self):
        generate.generate(self.config,self.root)
        original=copy.deepcopy(self.config)
        for status in (0,-1,True,2147483648):
            self.config=copy.deepcopy(original)
            self.config['subroutines']['evaluate']['callbacks']['func']['error_status']=status
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=original
        for source in (SOURCE.replace('intent(out) :: y(:) !! outputs','intent(inout) :: y(:) !! outputs'),
                       SOURCE.replace('subroutine mapping(x,y)','pure subroutine mapping(x,y)'),
                       SOURCE.replace('intent(in) :: x !! scalar input','intent(in) :: x(:) !! scalar input')):
            self.source.write_text(source)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text("""#include "adapter.h"
#include <stddef.h>
struct counter {int calls, fail;};
static int map(double x,int n,double *y,void *context) {
 struct counter *c=(struct counter *)context;int i;c->calls++;
 for(i=0;i<n;i++) y[i]=x+i;
 return c->fail && c->calls==2 ? 7 : 0;
}
int main(void) {
 double y[3]={-99,-99,-99},total=-99;int status;struct counter c={0,0};
 example_evaluate(3,2.,map,&c,y,&total,&status);
 if(status || c.calls!=2 || y[0]!=3 || y[2]!=5 || total!=21) return 1;
 c.calls=0;c.fail=1;y[0]=-99;total=-99;
 example_evaluate(3,2.,map,&c,y,&total,&status);
 if(status!=8 || y[0]!=-99 || total!=-99) return 2;
 example_evaluate(3,2.,NULL,NULL,y,&total,&status);
 if(status!=1 || y[0]!=-99 || total!=-99) return 3;
 c.calls=0;c.fail=0;
 example_evaluate(0,2.,map,&c,y,&total,&status);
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
r=api.evaluate(2.,lambda x:np.arange(3)+x)
assert r.status==0 and r.outputs['total']==21
np.testing.assert_array_equal(r.outputs['y'],[3,4,5])
assert api.evaluate(2.,lambda x:[],n=0).status==0
error=KeyboardInterrupt('vector callback failure');calls=[];out=np.full(3,-99.)
def broken(x):
 calls.append(x)
 if len(calls)==2:raise error
 return np.arange(3)+x
try:api.evaluate(2.,broken,out={'y':out})
except KeyboardInterrupt as caught:assert caught is error
else:raise AssertionError('callback error swallowed')
np.testing.assert_array_equal(out,-99)
for bad in (lambda x:1,lambda x:[1,2],lambda x:[1j,2j,3j],lambda x:['a']*3):
 try:api.evaluate(2.,bad,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('invalid callback result accepted')
 np.testing.assert_array_equal(out,-99)
def nested(x):return api.evaluate(x,lambda t:np.arange(3)+t).outputs['y']
np.testing.assert_array_equal(api.evaluate(2.,nested).outputs['y'],[4,5,6])
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(lambda k:api.evaluate(k,lambda x:np.arange(3)+x).outputs['y'],range(8)))
for k,value in enumerate(results):np.testing.assert_array_equal(value,np.arange(3)+k+1)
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
