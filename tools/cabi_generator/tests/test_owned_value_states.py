# SPDX-License-Identifier: MIT
"""Explicitly reviewed state values and owned results commit together."""
import copy,os,re,shutil,unittest
import forward_bridges,generate
import test_forward_owned_results as fixture
from test_state_codecs import SOURCE as STATE_SOURCE
from test_generator import run

EXTRA='''
recursive function next_value(state,delta,mode,samples,status) result(out)
 type(counter_state),intent(inout)::state !! explicit value state
 integer,intent(in)::delta !! increment
 integer,intent(in)::mode !! failure selector
 real(c_double),allocatable,intent(out)::samples(:) !! numeric side output
 integer,intent(out)::status !! native completion
 type(counter)::out
 state%value=state%value+delta
 out%position=int(state%value)
 out%storage%data=[real(out%position,c_double)]
 out%result_status=0
 status=0
 samples=[real(state%value,c_double),real(state%value+1,c_double)]
 if(mode==1)status=1
 if(mode==2)out%result_status=1
end function
'''

class OwnedValueStateTests(unittest.TestCase):
 setup_fixture=fixture.OwnedResultTests.setup_fixture
 emit=fixture.OwnedResultTests.emit
 python_outputs=fixture.OwnedResultTests.python_outputs
 def setUp(self):
  fixture.OwnedResultTests.setUp(self)
  codec=STATE_SOURCE[:STATE_SOURCE.index('module example_samples')]
  codec=codec.replace('implicit none\ntype :: counter_state',
   'implicit none\nprivate\npublic::counter_state,decode,encode\ntype :: counter_state')
  text=self.text.replace('use iso_c_binding,only:c_double',
   'use iso_c_binding,only:c_double\nuse example_codec,only:counter_state')
  text=text.replace('public :: counter,initialize,push,query,combine,build,shifted',
   'public :: counter,initialize,push,query,combine,build,shifted,next_value')
  self.text=codec+text.rsplit('end module',1)[0]+EXTRA+'end module\n'
  self.native.write_text(self.text,encoding='ascii')
  docs=dict(state='transactional value state',delta='increment',mode='failure selector',samples='native numeric side output',
   status='completion',used_samples='required sample extent',destination='distinct owning destination')
  self.entry=dict(name='next_value',target='next_value',description='Commit a native value state and owned result.',
   shapes=dict(samples=['cap']),argument_docs=docs,
   output_capacity=dict(samples=dict(sizes=['used_samples'],allow_unallocated=False)),
   value_arguments=dict(state=dict(source=self.native.name,module='example_codec',type='counter_state',
    copy_policy='allocatable_value',component_types=[],allocation_status=8)),
   owned_result=dict(argument='destination',type='counter',completion=dict(component='result_status'),commit_inputs=True))
  self.bridge['entries'].append(self.entry)
  self.config['subroutines']['next_value']=dict(symbol='example_next_value',dimensions=[dict(name='cap',minimum=0)],
   shapes=self.entry['shapes'],status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
   description=self.entry['description'],argument_docs=docs,
   opaque_handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy')),
   state_codecs=dict(state=dict(module='example_codec',type_module='example_codec',type='counter_state',load='decode',store='encode',length=2,invalid_status=3)))
  self.config['argument_docs']['cap']='side-output capacity'
  self.policy['array_groups']['optional']['output_dimensions']['next_value']=dict(cap=0)
  self.emit()
 def test_explicit_copy_and_commit_reviews_required(self):
  baseline=copy.deepcopy(self.bridge)
  for kind in ('commit','policy','allocation','components'):
   b=copy.deepcopy(baseline);e=b['entries'][-1]
   if kind=='commit':e['owned_result'].pop('commit_inputs')
   if kind=='policy':e['value_arguments']['state'].pop('copy_policy')
   if kind=='allocation':e['value_arguments']['state']['allocation_status']=0
   if kind=='components':e['value_arguments']['state']['component_types']=[dict(source=self.native.name,module='original',type='counter')]
   with self.subTest(kind=kind),self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
  self.native.write_text(self.text.replace('integer(c_int64_t) :: value=0','integer(c_int64_t),pointer :: value=>null()'),encoding='ascii')
  with self.assertRaises(ValueError):self.emit()
 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
 def test_optional_copied_state_and_absence(self):
  self.optional_state=True
  text=self.text.replace('type(counter_state),intent(inout)::state',
   'type(counter_state),intent(inout),optional::state')
  text=text.replace(' state%value=state%value+delta',
   ' status=1\n if(.not.present(state))return\n state%value=state%value+delta')
  self.native.write_text(text,encoding='ascii')
  self.config['subroutines']['next_value']['state_codecs']['state']['promote_optional']=True
  self.emit()
  self.test_checked_optimized_c_cpp_python_fortran()
 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
 def test_checked_optimized_c_cpp_python_fortran(self):
  outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
  for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
  (self.root/'check.py').write_text('''import ctypes as C,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
from example._runtime import StateBuffer
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
lib=C.CDLL(sys.argv[2]);api=Optional(lib)
def work(i):
 h=api.counter_create().outputs['handle'];s=StateBuffer(lib,[10,11])
 try:
  assert api.next_value(s,2,0,destination=h,cap=2).status==0
  assert list(s.state)==[12,13] and api.query(h).outputs['position']==12
  for mode,cap,status in ((1,2,1),(2,2,1),(0,1,9),(0,0,9)):
   r=api.next_value(s,2,mode,destination=h,cap=cap)
   assert r.status==status
   assert list(s.state)==[12,13] and api.query(h).outputs['position']==12
  assert api.next_value(s,3,0,destination=h,cap=2).status==0
  assert list(s.state)==[15,16] and api.query(h).outputs['position']==15
 finally:h.close()
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
''',encoding='ascii')
  (self.root/'direct.f90').write_text('''program direct
use iso_c_binding,only:c_ptr,c_double
use example_codec,only:counter_state
use example_bridge,only:counter_create,counter_destroy,next_value
implicit none
type(counter_state)::state
type(c_ptr)::h
integer::status,used
real(c_double)::x(2)
state%value=10
call counter_create(h,status)
call next_value(state=state,delta=2,mode=1,samples=x,status=status,used_samples=used,destination=h)
if(status/=1.or.state%value/=10)error stop 1
call next_value(state=state,delta=2,mode=0,samples=x(:1),status=status,used_samples=used,destination=h)
if(status/=9.or.state%value/=10)error stop 2
call next_value(state=state,delta=2,mode=0,samples=x,status=status,used_samples=used,destination=h)
if(status/=0.or.state%value/=12)error stop 3
call next_value(state=state,delta=2,mode=2,samples=x,status=status,used_samples=used,destination=h)
if(status/=1.or.state%value/=12)error stop 4
call counter_destroy(h,status)
end program
''',encoding='ascii')
  # Fixture module name is configured, independent of its output file path.
  direct=self.root/'direct.f90';direct.write_text(direct.read_text().replace('use example_bridge,','use '+self.bridge['module']+','),encoding='ascii')
  if getattr(self,'optional_state',False):
   direct.write_text(direct.read_text().replace('call counter_create(h,status)',
    'call counter_create(h,status)\ncall next_value(delta=2,mode=0,samples=x,status=status,used_samples=used,destination=h)\nif(status/=1)error stop 5'),encoding='ascii')
  header=(self.root/'adapter.h').read_text()
  def call(name,**changes):
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
   args=dict(handle='&h',destination='h',state='state',status='&status',delta='2',mode='0',cap='2',samples='x',used_samples='&used');args.update(changes)
   return 'example_'+name+'('+','.join(args[n] for n in names)+');'
  client=self.root/'client.c';client.write_text('\n'.join(['#include "adapter.h"',
   'int main(void){void *h=0;int status,used;int64_t state[2]={10,11};double x[2];',
   call('counter_create'),call('next_value'),'if(status||state[0]!=12)return 1;',
   call('next_value',mode='1'),'if(status!=1||state[0]!=12)return 2;',
   call('next_value',mode='2'),'if(status!=1||state[0]!=12)return 3;',
   call('next_value',cap='1'),'if(status!=9||state[0]!=12||used!=2)return 4;',
   call('counter_destroy'),'return 0;}'])+'\n',encoding='ascii')
  for profile,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
   folder=self.root/profile;folder.mkdir();lib=folder/('sample.dll' if os.name=='nt' else 'sample.so')
   run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
   run(['python',self.root/'check.py',self.root/'python',lib],folder)
   exe=folder/'direct.exe';run(['gfortran',*flags,direct,lib,'-o',exe],folder);run([exe],folder)
   for compiler,standard in (('gcc','c11'),('g++','c++11')):
    if shutil.which(compiler):
     exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
