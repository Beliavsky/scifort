# SPDX-License-Identifier: MIT
"""Higher-order callbacks preserve native signatures and owned-result rollback."""
import copy
import os
import re
import shutil
import unittest
import forward_nested_operator_callbacks as helper
import forward_array_subroutines
import nested_operator_callbacks as protocol
import generate
import test_forward_owned_results as fixture
from test_generator import run


INTERFACES='''abstract interface
 subroutine native_mapping(x,y)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double),intent(out)::y(:) !! shape (n); mapped values
 end subroutine
 subroutine native_operator(x,y,ok)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double),intent(out)::y(:) !! shape (n); product
  logical,intent(out)::ok !! numerical completion
 end subroutine
 subroutine native_solver(op1,op2,rhs,tolerance,budget,solution,ok)
  import c_double,native_operator
  implicit none
  procedure(native_operator)::op1,op2
  real(c_double),intent(in)::rhs(:) !! shape (n); n=size(rhs)>=0
  real(c_double),intent(in)::tolerance !! requested tolerance
  integer,intent(in)::budget !! iteration budget
  real(c_double),intent(out)::solution(:) !! shape (n); solution
  logical,intent(out)::ok !! numerical completion
 end subroutine
end interface
'''

FUNCTION='''recursive function build_solver(x,inner,objective) result(out)
 real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
 procedure(native_solver),optional::inner !! optional inner solver
 procedure(native_mapping),optional::objective !! optional foreign operator implementation
 procedure(native_mapping),pointer::objective_ptr
 type(counter)::out
 real(c_double)::values(size(x))
 logical::ok
 nullify(objective_ptr)
 if(present(objective))objective_ptr=>objective
 values=x
 ok=.true.
 if(present(inner))call inner(action,preconditioner,x,0.25_c_double,7,values,ok)
 out%position=int(sum(values))
 if(.not.ok)out%position=-1
 out%storage%data=values
 out%result_status=0
contains
 recursive subroutine action(x,y,ok)
  real(c_double),intent(in)::x(:) !! unrestricted input vector
  real(c_double),intent(out)::y(:) !! shape (n); n=size(x)
  logical,intent(out)::ok !! numerical completion
  if(associated(objective_ptr))then
   call objective_ptr(x,y)
  else
   y=x*2
  end if
  ok=.true.
 end subroutine
 recursive subroutine preconditioner(x,y,ok)
  real(c_double),intent(in)::x(:) !! unrestricted input vector
  real(c_double),intent(out)::y(:) !! shape (n); n=size(x)
  logical,intent(out)::ok !! numerical completion
  y=x/2
  ok=.true.
 end subroutine
end function
'''


class ForwardNestedTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        text=self.text.replace('build,shifted','build,shifted,build_solver',1)
        text=text.replace('type :: payload',INTERFACES+'type :: payload')
        text=text.rsplit('end module',1)[0]+FUNCTION+'end module\n'
        self.native.write_text(text,encoding='ascii')
        for optional in (True,False):
            name='build_optional_solver' if optional else 'build_required_solver'
            rule=dict(source='native.f90',module='original',interface='native_solver',
                mode='nested_operator_solver_subroutine',lifetime='call',capture_status=True,
                **({'preserve_optional':True} if optional else {'promote_optional':True}))
            docs=dict(x='right-hand side vector',inner='synchronous inner solver',
                objective='optional foreign operator implementation',
                destination='live destination; retain ownership throughout callbacks',status='transport status')
            mapping=dict(source='native.f90',module='original',interface='native_mapping',
                mode='array_subroutine',lifetime='call',capture_status=True,preserve_optional=True,
                arguments=[dict(category='real',rank=1,intent=i) for i in ('in','out')])
            self.bridge['entries'].append(dict(name=name,target='build_solver',shapes=dict(x=['n']),
                description='Capture nested solver failure before committing an owned result.',argument_docs=docs,
                owned_result=dict(argument='destination',type='counter',completion=dict(component='result_status')),
                callback_adapters=dict(inner=rule,objective=mapping)))
            policy=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Borrow operators during an inner solver callback.',argument_docs=dict(docs,context='borrowed context'),
                opaque_handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy')),
                callback_input_handles=['destination'],callbacks=dict(inner=dict(interface=helper.PAIRED,
                    signature=protocol.SIGNATURE,context='context',error_status=8,native_status_argument='fb_native_status')))
            if optional:policy['nullable_callbacks']=['inner']
            policy.setdefault('nullable_callbacks',[]).append('objective')
            policy['argument_docs']['objective_context']='borrowed objective context'
            policy['callbacks']['objective']=dict(interface=forward_array_subroutines.interface_name(mapping),
                signature='arrays_to_arrays',context='objective_context',error_status=8,
                native_status_argument='fb_native_status',arguments=copy.deepcopy(mapping['arguments']))
            self.config['subroutines'][name]=policy
        self.emit()

    def test_schema_and_reproducibility(self):
        outputs=self.emit();self.assertEqual(outputs,self.emit())
        text=outputs[self.source]
        start=text.index('recursive subroutine build_optional_solver')
        self.assertLess(text.index('if (fb_callback_failure/=0)',start),text.index('call move_alloc',start))
        baseline=copy.deepcopy(self.bridge)
        for update in (dict(capture_status=False),dict(interface='missing'),dict(preserve_optional=False)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-2]['callback_adapters']['inner'].update(update)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.emit();outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name):
            declaration=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',declaration)
            values=dict(handle='&handle',state='handle',destination='handle',status='&status',n='2',x='x',
                        inner='solver',context='&mode',objective='NULL',objective_context='NULL',
                        position='&position',checksum='&checksum')
            return 'example_'+name+'('+','.join(values[arg] for arg in names)+');'
        client=['#include "adapter.h"',
            'typedef int (*operator_type)(int,const double*,int,double*,int*,void*);',
            'static int solver(operator_type op,void*ctx1,operator_type pre,void*ctx2,',
            'int n,const double*rhs,double tol,int budget,int m,double*y,int*ok,void*ctx){',
            'int mode=*(int*)ctx,flag=0;double work[2];',
            'if(n!=2||m!=2||tol!=0.25||budget!=7){return 17;}',
            'if(pre(n,rhs,m,work,&flag,ctx2)||!flag){return 18;}',
            'if(op(n,work,m,y,&flag,ctx1)||!flag){return 19;}',
            'for(int i=0;i<n;i++){y[i]*=2;}*ok=mode==0?1:mode==1?0:2;',
            'return mode==3?20:0;}',
            'int main(void){void*handle=0;int mode=0,status=0,position=0;',
            'double x[2]={1,2},checksum=0;',call('counter_create'),'if(status){return 1;}',
            call('build_required_solver'),call('query'),
            'if(status||position!=6||checksum!=6){return 2;}',
            'mode=1;',call('build_required_solver'),call('query'),
            'if(status||position!=-1||checksum!=6){return 3;}',
            'for(mode=2;mode<=3;mode++){',call('build_required_solver'),'if(status!=8){return 4;}',call('query'),
            'if(status||position!=-1||checksum!=6){return 5;}}',
            call('counter_destroy'),'if(status||handle){return 6;}return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


PYTHON='''import ctypes as C,os,shutil,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(index):
 h=api.counter_create().outputs['handle'];other=api.counter_create().outputs['handle'];held=[]
 try:
  for name in ('build_optional_solver','build_required_solver'):
   method=getattr(api,name)
   def solver(op,pre,b,tol,budget):
    held.append(op);value,ok=pre(b);assert ok
    value,ok=op(value);return value*2,ok
   assert method([1.,2.],inner=solver,destination=h).status==0
   assert api.query(h).outputs['position']==6
   for operator in held:
    try:operator([1.,2.])
    except RuntimeError as error:assert 'expired' in str(error)
    else:raise AssertionError('retained operator remained live')
   def numerical_false(op,pre,b,tol,budget):return b*3,False
   assert method([1.,2.],inner=numerical_false,destination=h).status==0
   assert api.query(h).outputs['position']==-1 and api.query(h).outputs['checksum']==9
   error=KeyboardInterrupt('exact nested owned-result failure')
   def foreign_objective(x):raise error
   def catches_operator_error(op,pre,b,tol,budget):
    try:op(b)
    except KeyboardInterrupt as caught:assert caught is error
    else:raise AssertionError('operator did not report its nested foreign exception')
    return np.zeros_like(b),True
   try:method([1.,2.],inner=catches_operator_error,objective=foreign_objective,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('caught inner error was lost at the outer callback boundary')
   assert api.query(h).outputs['position']==-1 and api.query(h).outputs['checksum']==9
   def fail(*args):raise error
   try:method([1.,2.],inner=fail,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('nested exception lost')
   assert api.query(h).outputs['position']==-1 and api.query(h).outputs['checksum']==9
  def nested(op,pre,b,tol,budget):
   assert api.build_optional_solver(b+1,inner=None,destination=other).status==0
   return op(b)
  assert api.build_required_solver([1.,2.],inner=nested,destination=h).status==0
  assert api.query(h).outputs['checksum']==6 and api.query(other).outputs['checksum']==5
  assert api.build_optional_solver([],inner=None,destination=h).status==0
  assert api.query(h).outputs['checksum']==0
 finally:h.close();other.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
