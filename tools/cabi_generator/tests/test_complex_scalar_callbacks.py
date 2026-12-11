# SPDX-License-Identifier: MIT
"""Independent complex function/derivative transport, absence and deferred failures."""
import copy
import json
import os
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE='''module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: evaluate
abstract interface
 function scalar_map(z) result(value)
  import c_double
  implicit none
  complex(c_double),intent(in) :: z !! complex input
  complex(c_double) :: value
 end function
 function derivative_map(z,order) result(value)
  import c_double
  implicit none
  complex(c_double),intent(in) :: z !! complex input
  integer,intent(in) :: order !! native integer input
  complex(c_double) :: value
 end function
end interface
contains
recursive subroutine evaluate(x,func,y,status,derivative,used,total)
 !! @dimension n = size(x)
 !! @require n >= 0
 complex(c_double),intent(in) :: x(:) !! shape (n); values, possibly empty
 procedure(scalar_map) :: func !! required complex scalar function
 complex(c_double),intent(out) :: y(:) !! shape (n); callback results
 integer,intent(out) :: status !! zero on success
 procedure(derivative_map),optional :: derivative !! adds a function of the index if present
 logical,intent(out) :: used !! whether derivative was present
 real(c_double),intent(out) :: total !! sum of real result components
 integer :: i
 used=present(derivative)
 do i=1,size(x)
  y(i)=func(x(i))
  if(present(derivative))y(i)=y(i)+derivative(x(i),i)
 end do
 total=sum(real(y,c_double))
 status=0
end subroutine
end module
'''

C_SOURCE=r'''#include "adapter.h"
#include <stddef.h>
struct context { int calls,fail;double bias; };
static int square(double r,double i,double *yr,double *yi,void *context) {
 struct context *c=(struct context *)context;c->calls++;
 if(c->fail)return -7;
 *yr=r*r-i*i+c->bias;*yi=2*r*i;return 0;
}
static int derivative(double r,double i,int order,double *yr,double *yi,void *context) {
 struct context *c=(struct context *)context;c->calls++;
 if(c->fail)return 4;
 *yr=r;*yi=i+order;return 0;
}
int main(void) {
 struct context first={0,0,3.},second={0,0,0.};
 double x[4]={1,2,3,-1},out[6]={-71,-71,-71,-71,-71,-71},total=-71.;
 int status=-71,used=-71;
 example_evaluate(2,x,square,&first,out+1,&status,NULL,NULL,&used,&total);
 if(status || used || first.calls!=2 || second.calls || total!=11.)return 1;
 if(out[0]!=-71 || out[5]!=-71 || out[1]!=0 || out[2]!=4 || out[3]!=11 || out[4]!=-6)return 2;
 example_evaluate(2,x,square,&first,out+1,&status,derivative,&second,&used,&total);
 if(status || used!=1 || first.calls!=4 || second.calls!=2 || total!=15.)return 3;
 if(out[1]!=1 || out[2]!=7 || out[3]!=14 || out[4]!=-5)return 4;
 first.fail=1;first.calls=0;used=-71;total=-71;
 for(int i=0;i<6;i++)out[i]=-71;
 example_evaluate(2,x,square,&first,out+1,&status,derivative,&second,&used,&total);
 if(status!=18 || first.calls!=1 || second.calls!=2 || used!=-71 || total!=-71)return 5;
 for(int i=0;i<6;i++)if(out[i]!=-71)return 6;
 example_evaluate(2,x,NULL,NULL,out+1,&status,NULL,NULL,&used,&total);
 if(status!=9 || used!=-71 || total!=-71)return 7;
 example_evaluate(0,x,square,&first,out+1,&status,NULL,NULL,&used,&total);
 return status || used || total || first.calls!=1;
}
'''

PY_SOURCE=r'''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
x=np.array([1+2j,3-1j]);seen=[]
def square(z):
 assert type(z) is complex
 seen.append(z);return z*z+3
def derivative(z,n):
 assert type(z) is complex and type(n) is int
 return z+n*1j
for kwargs in ({},{'derivative':None}):
 r=api.evaluate(x,square,**kwargs)
 assert r.status==0 and r.outputs['used'] is False and r.outputs['total']==11.
 np.testing.assert_array_equal(r.outputs['y'],[4j,11-6j])
r=api.evaluate(x,square,derivative)
assert r.status==0 and r.outputs['used'] is True
np.testing.assert_array_equal(r.outputs['y'],[1+7j,14-5j])
assert api.evaluate([],square).outputs['y'].shape==(0,)
assert api.evaluate([1],lambda z:2.).outputs['y'][0]==2
assert api.evaluate([1],lambda z:np.array(2+3j)).outputs['y'][0]==2+3j
class Failure(BaseException):pass
error=Failure('complex callback failure');events=[];out=np.full(2,-71+2j)
def tracked(z):events.append('func');return z
def broken(z,n):events.append('derivative');raise error
try:api.evaluate(x,tracked,broken,out={'y':out})
except Failure as exc:assert exc is error
else:raise AssertionError('derivative failure swallowed')
assert events==['func','derivative']
np.testing.assert_array_equal(out,-71+2j)
for bad in (lambda z:[],lambda z:[1j],lambda z:'text',lambda z:None):
 try:api.evaluate(x,bad,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('nonscalar or nonnumeric callback accepted')
 np.testing.assert_array_equal(out,-71+2j)
def nested(z):return api.evaluate([z],lambda v:v+1).outputs['y'][0]
np.testing.assert_array_equal(api.evaluate(x,nested).outputs['y'],x+1)
with ThreadPoolExecutor(max_workers=4) as pool:
 values=list(pool.map(lambda k:api.evaluate([complex(k,1)],lambda z:z*z).outputs['y'][0],range(16)))
np.testing.assert_array_equal(values,(np.arange(16)+1j)**2)
for value in (complex(np.nan,np.inf),complex(-np.inf,1.),complex(-0.,-0.)):
 result=api.evaluate([1],lambda z:value).outputs['y'][0]
 if np.isnan(value.real):assert np.isnan(result.real)
 else:assert result.real==value.real
 assert result.imag==value.imag
 if value.real==0:assert np.signbit(result.real)
 if value.imag==0:assert np.signbit(result.imag)
'''


class ComplexScalarCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='candidate count',x='values',func='complex function',
            func_context='borrowed caller context',y='results',status='call status',
            derivative='optional complex/integer function',derivative_context='borrowed caller context',
            used='whether derivative was present',total='real component sum')
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
            status_argument='status',invalid_status=9,description='Call complex scalar functions.',
            shape_contract=True,logical_outputs={'used':{'false':0,'true':1}},
            nullable_callbacks=['derivative'],callbacks=dict(
                func=dict(interface='scalar_map',signature='complex_to_complex',context='func_context',error_status=18),
                derivative=dict(interface='derivative_map',signature='complex_and_integer_to_complex',
                                context='derivative_context',error_status=18))))

    def test_metadata_and_validation(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        header=outputs[self.root/'adapter.h']
        self.assertIn('int (*arg_func)(double, double, double *, double *, void *)',header)
        self.assertIn('int (*arg_derivative)(double, double, int, double *, double *, void *)',header)
        record=json.loads(outputs[self.root/'coverage.json'])['procedures'][0]
        self.assertEqual(record['nullable_callbacks'],['derivative'])
        self.assertEqual(record['optional_promoted_to_required'],[])
        typed=SOURCE.replace('function scalar_map(z) result(value)',
                             'complex(c_double) function scalar_map(z) result(value)',1)
        typed=typed.replace('  complex(c_double) :: value\n','',1)
        self.source.write_text(typed,encoding='ascii')
        self.assertEqual(generate.generate(self.config,self.root)[self.root/'adapter.h'],header)
        self.source.write_text(SOURCE,encoding='ascii')
        base=copy.deepcopy(self.config)
        for value in ([],{},None,True,1,'unknown'):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['evaluate']['callbacks']['func']['signature']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        for value in (0,-1,True,2147483648):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['evaluate']['callbacks']['func']['error_status']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=base
        for text in (SOURCE.replace('function scalar_map','pure function scalar_map',1),
                     SOURCE.replace('complex(c_double) :: value','real(c_double) :: value',1),
                     SOURCE.replace('intent(in) :: z !!','intent(out) :: z !!',1),
                     SOURCE.replace('intent(in) :: z !!','intent(in) :: z(:) !!',1),
                     SOURCE.replace('integer,intent(in) :: order','integer(kind=8),intent(in) :: order'),
                     SOURCE.replace('complex(c_double) :: value','complex(c_double) :: value(:)',1)):
            self.source.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c';client.write_text(C_SOURCE,encoding='ascii')
        script=self.root/'check.py';script.write_text(PY_SOURCE,encoding='ascii')
        for i,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(i);folder.mkdir()
            lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder);run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
