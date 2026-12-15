# SPDX-License-Identifier: MIT
"""Nested native operators are synchronous, bounded, exception-safe and call-scoped."""
import copy
import os
import shutil
import unittest
import generate
import nested_operator_callbacks as protocol
import test_optional_arrays as fixture
from test_generator import run


SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public::perform
abstract interface
 subroutine operator(x,y,ok)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double),intent(out)::y(:) !! shape (n); product
  logical,intent(out)::ok !! numerical outcome
 end subroutine
 subroutine solver(action,preconditioner,rhs,tolerance,budget,solution,ok,transport)
  import c_double,operator
  implicit none
  procedure(operator)::action,preconditioner
  real(c_double),intent(in)::rhs(:) !! shape (n); n=size(rhs)>=0
  real(c_double),intent(in)::tolerance !! requested tolerance
  integer,intent(in)::budget !! iteration budget
  real(c_double),intent(out)::solution(:) !! shape (n); solution
  logical,intent(out)::ok !! numerical outcome
  integer,intent(out)::transport !! foreign transport status
 end subroutine
end interface
contains
recursive subroutine perform(rhs,mode,func,values,outcome,calls,status)
 !! @dimension n = size(rhs)
 !! @dimension ncalls = size(calls)
 !! @require n >= 0
 !! @require ncalls >= 2
 real(c_double),intent(in)::rhs(:) !! shape (n); right-hand side
 integer,intent(in)::mode !! one makes the first operator numerically fail
 procedure(solver),optional::func !! synchronous foreign solver
 real(c_double),intent(out)::values(:) !! shape (n); solution
 logical,intent(out)::outcome !! numerical callback completion
 integer,intent(out)::calls(:) !! shape (ncalls); first two entries count operator calls
 integer,intent(out)::status !! native completion; deliberately ignores transport
 integer::transport
 calls=0
 values=rhs
 outcome=.true.
 if(present(func))call func(action,preconditioner,rhs,0.25_c_double,7,values,outcome,transport)
 status=0
contains
 recursive subroutine action(x,y,ok)
  real(c_double),intent(in)::x(:) !! shape (n); operator input
  real(c_double),intent(out)::y(:) !! shape (n); operator output
  logical,intent(out)::ok !! numerical success
  calls(1)=calls(1)+1
  y=2*x
  ok=mode/=1
 end subroutine
 recursive subroutine preconditioner(x,y,ok)
  real(c_double),intent(in)::x(:) !! shape (n); operator input
  real(c_double),intent(out)::y(:) !! shape (n); operator output
  logical,intent(out)::ok !! numerical success
  calls(2)=calls(2)+1
  y=x/2
  ok=.true.
 end subroutine
end subroutine
end module
'''


class NestedOperatorTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='vector length, >=0',ncalls='counter capacity, >=2',
            rhs='right-hand side',mode='native operator failure selector',func='foreign inner solver',
            values='solution vector',outcome='zero false; one true',calls='operator evaluation counts',
            context='borrowed foreign context',status='zero transport success')
        self.config['subroutines']=dict(perform=dict(symbol='example_perform',
            dimensions=[dict(name='n',minimum=0),dict(name='ncalls',minimum=2)],
            shapes=dict(rhs=['n'],values=['n'],calls=['ncalls']),status_argument='status',invalid_status=9,
            recursive_adapter=True,shape_contract=True,description='Borrow two native operators during a solver callback.',
            logical_outputs=dict(outcome=dict(false=0,true=1)),nullable_callbacks=['func'],
            callbacks=dict(func=dict(interface='solver',signature=protocol.SIGNATURE,
                context='context',error_status=8,native_status_argument='transport'))))
        self.policy['array_groups']['optional']['output_dimensions']=dict(perform=dict(ncalls=2))

    def test_schema_and_reproducibility(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        self.assertIn('bind(c,name="")',outputs[self.root/'adapter.f90'])
        self.assertNotIn('save',outputs[self.root/'adapter.f90'].lower())
        self.assertIn('int (*)(int, const double *, int, double *, int *, void *)',
                      outputs[self.root/'adapter.h'])
        baseline=copy.deepcopy(self.config)
        for key,value in (('error_status',0),('error_status',True),('native_status_argument','missing')):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['perform']['callbacks']['func'][key]=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for before,after in [('logical,intent(out)::ok','integer,intent(out)::ok'),
            ('integer,intent(in)::budget','integer,intent(out)::budget'),
            ('procedure(operator)::action,preconditioner','procedure(operator),pointer::action,preconditioner')]:
            self.source.write_text(SOURCE.replace(before,after),encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(SOURCE,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=generate.generate(self.config,self.root);outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none',
                 '-Werror=implicit-interface','-shared','-fPIC',self.source,
                 self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


CLIENT='''#include "adapter.h"
typedef int (*operator_type)(int,const double*,int,double*,int*,void*);
static int solver(operator_type op,void*opctx,operator_type pre,void*prectx,
 int n,const double*rhs,double tol,int budget,int m,double*x,int*ok,void*ctx){
 int mode=*(int*)ctx,flag=7,status;double work[2]={71,72};
 if(n!=2||m!=2||tol!=0.25||budget!=7){return 21;}
 if(mode==1){
  status=op(n+1,rhs,m,work,&flag,opctx);
  if(status!=8||work[0]!=71||flag!=7){return 22;}
  status=pre(n,rhs,m,work,&flag,prectx);
  if(status!=8||work[0]!=71||flag!=7){return 23;}
  *ok=1;return 0;
 }
 status=pre(n,rhs,m,work,&flag,prectx);if(status||!flag){return 24;}
 status=op(n,work,m,x,&flag,opctx);if(status){return 25;}
 *ok=mode==2?2:flag;
 return mode==3?19:0;
}
int main(void){int status=0,flag=1,calls[2]={71,72},mode=0;double rhs[2]={2,4},x[2]={7,8};
 example_perform(2,2,rhs,0,solver,&mode,x,&flag,calls,&status);
 if(status||!flag||x[0]!=2||x[1]!=4||calls[0]!=1||calls[1]!=1){return 1;}
 for(mode=1;mode<=3;mode++){
  x[0]=7;x[1]=8;calls[0]=71;calls[1]=72;flag=1;
  example_perform(2,2,rhs,0,solver,&mode,x,&flag,calls,&status);
  if(status!=8||x[0]!=7||x[1]!=8||calls[0]!=71||calls[1]!=72||flag!=1){return 2;}
 }
 mode=0;
 example_perform(2,2,rhs,1,solver,&mode,x,&flag,calls,&status);
 if(status||flag||x[0]!=0||x[1]!=0){return 3;}
 example_perform(2,2,rhs,0,NULL,NULL,x,&flag,calls,&status);
 if(status||!flag||x[0]!=2||calls[0]||calls[1]){return 4;}return 0;
}
'''


PYTHON='''import ctypes as C,os,shutil,sys,copy
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(index):
 held=[];rhs=np.array([2.,4.])+index
 def solver(op,pre,b,tol,budget):
  assert not b.flags.writeable and tol==0.25 and budget==7
  held.extend((op,pre,copy.copy(op)))
  value,ok=pre(b);assert ok and not value.flags.writeable
  result,ok=op(value);return result*3,ok
 r=api.perform(rhs,0,solver);assert r.status==0 and r.outputs['outcome']
 np.testing.assert_array_equal(r.outputs['values'],rhs*3)
 np.testing.assert_array_equal(r.outputs['calls'],[1,1])
 for operator in held:
  try:operator(rhs)
  except RuntimeError as error:assert 'expired' in str(error)
  else:raise AssertionError('escaped borrowed operator remained callable')
 r=api.perform(rhs,1,solver);assert r.status==0 and not r.outputs['outcome']
 np.testing.assert_array_equal(r.outputs['values'],0)
 r=api.perform(rhs,0,None);assert r.status==0 and r.outputs['outcome']
 np.testing.assert_array_equal(r.outputs['values'],rhs)
 out=dict(values=np.full(2,71.),calls=np.full(2,72,dtype=np.intc))
 error=KeyboardInterrupt('nested solver exception')
 def fail(*args):raise error
 try:api.perform(rhs,0,fail,out=out)
 except KeyboardInterrupt as caught:assert caught is error
 else:raise AssertionError('callback exception lost')
 for bad in ((np.zeros(1),True),(np.zeros(2),1),(np.zeros(2,dtype=complex),True)):
  try:api.perform(rhs,0,lambda *args:bad,out=out)
  except (TypeError,ValueError):pass
  else:raise AssertionError('invalid solution accepted')
  np.testing.assert_array_equal(out['values'],71)
  np.testing.assert_array_equal(out['calls'],72)
 def nested(op,pre,b,tol,budget):
  inner=api.perform(b,0,None);assert inner.status==0
  result,ok=op(inner.outputs['values']);return result,ok
 r=api.perform(rhs,0,nested);np.testing.assert_array_equal(r.outputs['values'],rhs*2)
 def threaded(op,pre,b,tol,budget):
  with ThreadPoolExecutor(max_workers=2) as pool:
   results=list(pool.map(op,[b,b+1]))
  return results[0]
 r=api.perform(rhs,0,threaded);assert r.status==0
 np.testing.assert_array_equal(r.outputs['calls'],[2,0])
 def empty(op,pre,b,tol,budget):
  result,ok=op(b);assert result.size==0
  return result,ok
 assert api.perform([],0,empty).status==0
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
'''
