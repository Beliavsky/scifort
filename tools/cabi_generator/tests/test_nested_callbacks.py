# SPDX-License-Identifier: MIT
"""Fixed scalar arities and integer/vector paired outputs, independent of consumers."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE="""module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: evaluate2,evaluate3,paired,mixed
abstract interface
 function two(a,b) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: a !! first input
  real(c_double),intent(in) :: b !! second input
  real(c_double) :: value
 end function
 function three(a,b,c) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: a !! first input
  real(c_double),intent(in) :: b !! second input
  real(c_double),intent(in) :: c !! third input
  real(c_double) :: value
 end function
 subroutine pair(index,x,first,second)
  import c_double
  implicit none
  integer,intent(in) :: index !! integer input
  real(c_double),intent(in) :: x(:) !! unrestricted input vector
  real(c_double),intent(out) :: first !! first output
  real(c_double),intent(out) :: second !! second output
 end subroutine
end interface
contains
recursive subroutine evaluate2(func,a,b,value,status)
 procedure(two) :: func !! two-input mapping
 real(c_double),intent(in) :: a !! first input
 real(c_double),intent(in) :: b !! second input
 real(c_double),intent(out) :: value !! mapped result
 integer,intent(out) :: status !! call status
 value=func(a,b)
 status=0
end subroutine
recursive subroutine evaluate3(func,a,b,c,value,status)
 procedure(three) :: func !! three-input mapping
 real(c_double),intent(in) :: a !! first input
 real(c_double),intent(in) :: b !! second input
 real(c_double),intent(in) :: c !! third input
 real(c_double),intent(out) :: value !! mapped result
 integer,intent(out) :: status !! call status
 value=func(a,b,c)
 status=0
end subroutine
recursive subroutine paired(index,x,func,first,second,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 integer,intent(in) :: index !! integer input
 real(c_double),intent(in) :: x(:) !! shape (n); input vector
 procedure(pair) :: func !! paired-output mapping
 real(c_double),intent(out) :: first !! first output
 real(c_double),intent(out) :: second !! second output
 integer,intent(out) :: status !! call status
 call func(index,x,first,second)
 status=0
end subroutine
recursive subroutine mixed(index,x,producer,func,value,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 integer,intent(in) :: index !! integer input
 real(c_double),intent(in) :: x(:) !! shape (n); input vector
 procedure(pair) :: producer !! paired producer
 procedure(two) :: func !! two-input mapping
 real(c_double),intent(out) :: value !! mapped result
 integer,intent(out) :: status !! call status
 real(c_double) :: first,second
 call producer(index,x,first,second)
 value=func(first,second)
 status=0
end subroutine
end module
"""


class NestedCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs
    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='input length',index='integer input',x='input vector',
            a='first input',b='second input',c='third input',func='scalar callback',context='context',
            producer='paired callback',producer_context='paired context',value='result',
            first='first output',second='second output',status='call status')
        pair=dict(interface='pair',signature='integer_and_vector_to_real_pair',context='context',error_status=8)
        two=dict(interface='two',signature='reals_to_real',arity=2,context='context')
        three=dict(interface='three',signature='reals_to_real',arity=3,context='context')
        policies={}
        for name,callback in (('evaluate2',two),('evaluate3',three),('paired',pair),('mixed',two)):
            array=name in ('paired','mixed')
            policy=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)] if array else [],
                shapes=dict(x=['n']) if array else {},status_argument='status',invalid_status=1,
                description='Exercise reviewed callbacks.',shape_contract=True,callbacks=dict(func=copy.deepcopy(callback)))
            if not array:policy['scalar_only']=True
            if name=='mixed':policy['callbacks']['producer']=dict(pair,context='producer_context')
            policies[name]=policy
        self.config['subroutines']=policies

    def test_rejected_arities_and_pair_declarations(self):
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.config)
        for arity in (0,1,3,4,True,2.):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['evaluate2']['callbacks']['func']['arity']=arity
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for text in (SOURCE.replace('integer,intent(in) :: index !! integer input',
                                   'real(c_double),intent(in) :: index !! integer input',1),
                     SOURCE.replace('intent(out) :: first','intent(inout) :: first',1),
                     SOURCE.replace('function two(a,b)','pure function two(a,b)')):
            self.source.write_text(text)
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
static double two(double a,double b,void *context) {
 struct context *c=(struct context *)context;c->calls++;return a*b;
}
static double three(double a,double b,double c,void *context) {
 (void)context;return a+2*b+3*c;
}
static int pair(int index,int n,const double *x,double *first,double *second,void *context) {
 struct context *c=(struct context *)context;int i;c->calls++;*first=index;
 for(i=0;i<n;i++)*first+=x[i];
 if(c->fail)return 9;
 *second=*first+1;return 0;
}
int main(void) {
 double x[2]={1,2},value,first,second;int status;struct context p={0,0},s={0,0};
 example_evaluate2(two,&s,2,3,&value,&status);
 if(status || value!=6 || s.calls!=1)return 1;
 example_evaluate3(three,NULL,2,3,4,&value,&status);
 if(status || value!=20)return 2;
 example_paired(2,-2,x,pair,&p,&first,&second,&status);
 if(status || first!=1 || second!=2)return 3;
 example_mixed(2,1,x,pair,&p,two,&s,&value,&status);
 if(status || value!=20 || s.calls!=2)return 4;
 p.fail=1;value=-99;
 example_mixed(2,1,x,pair,&p,two,&s,&value,&status);
 if(status!=8 || value!=-99 || s.calls!=2)return 5;
 example_paired(0,0,x,NULL,NULL,&first,&second,&status);
 return status!=1;
}
""",encoding='ascii')
        script=self.root/'check.py'
        script.write_text("""import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
assert api.evaluate2(lambda a,b:a*b,2,3).outputs['value']==6
assert api.evaluate3(lambda a,b,c:a+2*b+3*c,2,3,4).outputs['value']==20
saved=[]
def pair(index,x):
 assert type(index) is int and not x.flags.writeable
 saved.append(x);return [index+sum(x),index+sum(x)+1]
r=api.paired(-2,[1,2],pair)
assert r.status==0 and r.outputs=={'first':1.,'second':2.}
assert api.paired(0,[],pair).outputs['second']==1
np.testing.assert_array_equal(saved[0],[1,2])
assert api.mixed(1,[1,2],pair,lambda a,b:a*b).outputs['value']==20
error=KeyboardInterrupt('paired callback error')
def broken(*args):raise error
for call in (lambda:api.evaluate2(broken,1,2),lambda:api.evaluate3(broken,1,2,3),
             lambda:api.paired(0,[1],broken),lambda:api.mixed(0,[1],broken,lambda a,b:a*b)):
 try:call()
 except KeyboardInterrupt as caught:assert caught is error
 else:raise AssertionError('lost exception')
for func in (lambda i,x:1,lambda i,x:[1],lambda i,x:[1j,2j],lambda i,x:['a','b']):
 try:api.paired(0,[1],func)
 except TypeError:pass
 else:raise AssertionError('invalid pair accepted')
def nested(a,b):return api.evaluate3(lambda x,y,z:x+y+z,a,b,1).outputs['value']
assert api.evaluate2(nested,2,3).outputs['value']==6
with ThreadPoolExecutor(max_workers=4) as pool:
 values=list(pool.map(lambda k:api.paired(k,[1,2],pair).outputs['first'],range(8)))
np.testing.assert_array_equal(values,np.arange(8)+3)
""",encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder);run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
