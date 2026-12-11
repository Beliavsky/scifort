# SPDX-License-Identifier: MIT
"""Independent complex predicates: C decisions, Python exceptions and reentry."""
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
public :: choose,choose_pair,choose_optional,mixed
abstract interface
 logical function predicate(z)
  import c_double
  implicit none
  complex(c_double),intent(in) :: z !! complex value to classify
 end function
 function pair_predicate(z,w) result(selected)
  import c_double
  implicit none
  complex(c_double),intent(in) :: z,w !! independent complex values
 logical :: selected
 end function
 function scalar_map(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar input
  real(c_double) :: value
 end function
end interface
contains
recursive subroutine choose(x,select,y,count,status,used)
 !! @dimension n = size(x)
 !! @require n >= 0
 complex(c_double),intent(in) :: x(:) !! shape (n); values, possibly empty
 procedure(predicate) :: select !! caller predicate
 complex(c_double),intent(out) :: y(:) !! shape (n); selected values or zero
 integer,intent(out) :: count !! selected count
 integer,intent(out) :: status !! zero on success
 logical,intent(out) :: used !! whether input contains values
 integer :: i
 count=0
 used=size(x)>0
 do i=1,size(x)
  y(i)=0
  if(select(x(i)))then
   y(i)=x(i)
   count=count+1
  end if
 end do
 status=0
end subroutine
recursive subroutine choose_pair(x,w,select,y,count,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 complex(c_double),intent(in) :: x(:) !! shape (n); first values
 complex(c_double),intent(in) :: w(:) !! shape (n); second values
 procedure(pair_predicate) :: select !! caller predicate of two values
 complex(c_double),intent(out) :: y(:) !! shape (n); selected first values or zero
 integer,intent(out) :: count !! selected count
 integer,intent(out) :: status !! zero on success
 integer :: i
 count=0
 do i=1,size(x)
  y(i)=0
  if(select(x(i),w(i)))then
   y(i)=x(i)
   count=count+1
  end if
 end do
 status=0
end subroutine
recursive subroutine choose_optional(x,select,y,count,status,used)
 !! @dimension n = size(x)
 !! @require n >= 0
 complex(c_double),intent(in) :: x(:) !! shape (n); values, possibly empty
 procedure(predicate),optional :: select !! absent accepts every value
 complex(c_double),intent(out) :: y(:) !! shape (n); selected values or zero
 integer,intent(out) :: count !! selected count
 integer,intent(out) :: status !! zero on success
 logical,intent(out) :: used !! whether the optional predicate was supplied
 integer :: i
 logical :: accepted
 count=0
 used=present(select)
 do i=1,size(x)
  accepted=.true.
  if(present(select))accepted=select(x(i))
  y(i)=0
  if(accepted)then
   y(i)=x(i)
   count=count+1
  end if
 end do
 status=0
end subroutine
recursive subroutine mixed(x,select,scalar,y,total,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 complex(c_double),intent(in) :: x(:) !! shape (n); values, possibly empty
 procedure(predicate) :: select !! complex predicate
 procedure(scalar_map) :: scalar !! real scalar function
 complex(c_double),intent(out) :: y(:) !! shape (n); selected values
 real(c_double),intent(out) :: total !! scalar callback result
 integer,intent(out) :: status !! zero on success
 integer :: count
 logical :: used
 call choose(x,select,y,count,status,used)
 total=scalar(2._c_double)
end subroutine
end module
'''

C_SOURCE=r'''#include "adapter.h"
#include <stddef.h>
struct context { int calls; int fail; };
static int single(double r,double i,void *ctx) {
 struct context *c=(struct context *)ctx;c->calls++;
 if(c->fail)return 2;
 return r<0. && i>0.;
}
static int pair(double r,double i,double wr,double wi,void *ctx) {
 struct context *c=(struct context *)ctx;c->calls++;
 return r<wr && i>wi;
}
static double scalar(double x,void *ctx) {
 struct context *c=(struct context *)ctx;c->calls++;return x+1.;
}
int main(void) {
 struct context ctx={0,0};
 double x[6]={-2,1,3,-1,-4,2},w[6]={-1,0,2,0,-3,3};
 double guarded[8]={-71,-71,-71,-71,-71,-71,-71,-71};
 int count=-71,status=-71,used=-71;
 example_choose(3,x,single,&ctx,guarded+1,&count,&status,&used);
 if(status || count!=2 || used!=1 || ctx.calls!=3) return 1;
 if(guarded[0]!=-71 || guarded[7]!=-71 || guarded[1]!=-2 || guarded[2]!=1 || guarded[5]!=-4) return 2;
 example_choose_pair(3,x,w,pair,&ctx,guarded+1,&count,&status);
 if(status || count!=1 || ctx.calls!=6) return 3;
 ctx.calls=0;ctx.fail=1;count=-71;used=-71;
 for(int i=0;i<8;i++)guarded[i]=-71;
 example_choose(3,x,single,&ctx,guarded+1,&count,&status,&used);
 if(status!=17 || count!=-71 || used!=-71 || ctx.calls!=1) return 4;
 for(int i=0;i<8;i++)if(guarded[i]!=-71)return 5;
 example_choose(3,x,NULL,NULL,guarded+1,&count,&status,&used);
 if(status!=9 || count!=-71 || used!=-71) return 6;
 example_choose(0,x,single,&ctx,guarded+1,&count,&status,&used);
 if(status || count || used || ctx.calls!=1) return 7;
 example_choose(-1,x,single,&ctx,guarded+1,&count,&status,&used);
 if(status!=9 || ctx.calls!=1)return 8;
 example_choose_optional(3,x,NULL,NULL,guarded+1,&count,&status,&used);
 if(status || count!=3 || used || guarded[1]!=-2 || guarded[3]!=3) return 9;
 ctx.fail=0;
 example_choose_optional(3,x,single,&ctx,guarded+1,&count,&status,&used);
 if(status || count!=2 || used!=1 || ctx.calls!=4)return 10;
 ctx.calls=0;ctx.fail=1;
 { double total=-71.;
 example_mixed(3,x,single,&ctx,scalar,&ctx,guarded+1,&total,&status);
 if(status!=17 || ctx.calls!=1 || total!=-71.)return 11;
 }
 return 0;
}
'''

PY_SOURCE=r'''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
x=np.array([-2+1j,3-1j,-4+2j]);w=np.array([-1+0j,2+0j,-3+3j])
seen=[]
def select(z):
 assert type(z) is complex
 seen.append(z);return np.bool_(z.real<0)
r=api.choose(x,select)
assert r.status==0 and r.outputs['count']==2 and r.outputs['used'] is True
assert seen==list(x)
np.testing.assert_array_equal(r.outputs['y'],[-2+1j,0,-4+2j])
r=api.choose_pair(x,w,lambda z,v:z.real<v.real and z.imag>v.imag)
assert r.status==0 and r.outputs['count']==1
np.testing.assert_array_equal(r.outputs['y'],[-2+1j,0,0])
r=api.choose([],select);assert r.status==0 and r.outputs['count']==0 and r.outputs['used'] is False
for kwargs in ({},{'select':None}):
 r=api.choose_optional(x,**kwargs)
 assert r.status==0 and r.outputs['count']==3 and r.outputs['used'] is False
 np.testing.assert_array_equal(r.outputs['y'],x)
r=api.choose_optional(x,select)
assert r.status==0 and r.outputs['count']==2 and r.outputs['used'] is True
class Failure(BaseException):pass
error=Failure('predicate failure');calls=[];out=np.full(3,-71+2j)
def broken(z):
 calls.append(z)
 if len(calls)==2:raise error
 return True
try:api.choose(x,broken,out={'y':out})
except Failure as exc:assert exc is error
else:raise AssertionError('predicate exception swallowed')
assert len(calls)==2
np.testing.assert_array_equal(out,-71+2j)
calls.clear()
try:api.mixed(x,broken,lambda v:(_ for _ in ()).throw(AssertionError('called after failure')),out={'y':out})
except Failure as exc:assert exc is error
else:raise AssertionError('mixed callback failure swallowed')
assert len(calls)==2
np.testing.assert_array_equal(out,-71+2j)
result=api.mixed(x,lambda z:z.real<0,lambda t:t+1)
assert result.status==0 and result.outputs['total']==3.
for bad in (lambda z:1,lambda z:0.,lambda z:[],lambda z:np.array([True]),lambda z:None):
 try:api.choose(x,bad,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('nonboolean decision accepted')
 np.testing.assert_array_equal(out,-71+2j)
def nested(z):
 return api.choose([z],lambda v:v.real<0).outputs['count']==1
np.testing.assert_array_equal(api.choose(x,nested).outputs['y'],[-2+1j,0,-4+2j])
def work(k):return api.choose([complex(k,1)],lambda z:z.real%2==0).outputs['count']
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(work,range(20)))==[int(k%2==0) for k in range(20)]
special=[complex(np.nan,1),complex(np.inf,-np.inf),complex(-0.,0.)]
observed=[]
api.choose(special,lambda z:observed.append(z) or False)
assert np.isnan(observed[0].real) and np.isposinf(observed[1].real) and np.isneginf(observed[1].imag)
assert np.signbit(observed[2].real)
'''


class PredicateCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='candidate count',x='values',w='second values',
            select='caller predicate',context='borrowed caller context',y='selected values',
            count='selected count',status='call status',used='whether values were classified')
        self.config['subroutines']={}
        for name,interface,signature in (('choose','predicate','complex_to_logical'),
                                         ('choose_pair','pair_predicate','two_complex_to_logical'),
                                         ('choose_optional','predicate','complex_to_logical')):
            rule=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],
                shapes=dict(x=['n'],y=['n']),status_argument='status',invalid_status=9,
                description='Classify complex values.',shape_contract=True,
                callbacks=dict(select=dict(interface=interface,signature=signature,context='context',error_status=17)))
            if name in ('choose','choose_optional'):rule['logical_outputs']={'used':{'false':0,'true':1}}
            else:rule['shapes']['w']=['n']
            if name=='choose_optional':rule['nullable_callbacks']=['select']
            self.config['subroutines'][name]=rule
        self.config['argument_docs'].update(scalar='real scalar callback',scalar_context='borrowed context',
                                            total='scalar callback result')
        self.config['subroutines']['mixed']=dict(symbol='example_mixed',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
            status_argument='status',invalid_status=9,description='Mix predicate and real callbacks.',
            shape_contract=True,callbacks=dict(select=dict(interface='predicate',signature='complex_to_logical',
            context='context',error_status=17),scalar=dict(interface='scalar_map',signature='real_to_real',
            context='scalar_context')))

    def test_metadata_and_validation(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        header=outputs[self.root/'adapter.h']
        self.assertIn('int (*arg_select)(double, double, void *)',header)
        self.assertIn('int (*arg_select)(double, double, double, double, void *)',header)
        records=json.loads(outputs[self.root/'coverage.json'])['procedures']
        self.assertEqual(records[0]['callbacks']['select']['error_status'],17)
        optional=next(r for r in records if r['procedure']=='choose_optional')
        self.assertEqual(optional['optional_promoted_to_required'],[])
        self.assertEqual(optional['nullable_callbacks'],['select'])
        generated=self.python_outputs()[self.root/'python/example/_generated.py']
        self.assertIn('def choose_optional(self, x, select=None, *, out=None):',generated)
        base=copy.deepcopy(self.config)
        for value in ([],{},None,True,1):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['choose']['callbacks']['select']['signature']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        for value in ([],{},'select',['unknown'],['select','select']):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['choose_optional']['nullable_callbacks']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(base)
        self.config['subroutines']['choose']['nullable_callbacks']=['select']
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        for value in (0,-1,True,2147483648,'17'):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['choose']['callbacks']['select']['error_status']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=base
        for text in (SOURCE.replace('logical function predicate','pure logical function predicate'),
                     SOURCE.replace('logical function predicate','integer function predicate'),
                     SOURCE.replace(':: z !!',':: z(:) !!'),
                     SOURCE.replace('complex(c_double),intent(in) :: z !!','real(c_double),intent(in) :: z !!'),
                     SOURCE.replace('intent(in) :: z !!','intent(inout) :: z !!'),
                     SOURCE.replace('logical :: selected','logical(kind=1) :: selected')):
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
