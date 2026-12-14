# SPDX-License-Identifier: MIT
"""Subroutine object outputs commit jointly after native, predicate and buffer checks."""
import copy
import os
import re
import shutil
import unittest
import forward_bridges
import generate
import test_forward_objects as fixture
from test_generator import run


NATIVE='''
recursive pure logical function valid_counter(value) result(ok)
 type(counter),intent(in)::value !! immutable candidate
 ok=.false.
 if(.not.allocated(value%storage%data))return
 if(size(value%storage%data)/=1)return
 ok=value%position>=0.and.all(value%storage%data==real(value%position,c_double))
end function
recursive subroutine export_without_status(left,delta,right)
 type(counter),intent(in)::left !! immutable source
 integer,intent(in)::delta !! signed increment
 type(counter),intent(out)::right !! fresh output
 right%position=left%position+delta
 right%storage%data=[real(right%position,c_double)]
end subroutine
recursive subroutine export_pair(left,state,delta,mode,right,other,side,total,status)
 type(counter),intent(in)::left !! read-only source
 type(counter),intent(inout)::state !! separate transactional input
 integer,intent(in)::delta,mode !! increment and failure selector
 type(counter),intent(out)::right,other !! fresh staged output values
 real(c_double),allocatable,intent(out)::side(:) !! numeric side result
 integer(c_int64_t),intent(out)::total !! exact wide scalar side result
 integer,intent(out)::status !! native completion
 state%position=state%position+delta
 state%storage%data=[real(state%position,c_double)]
 right%position=left%position+delta
 right%storage%data=[real(right%position,c_double)]
 other%position=right%position+1
 other%storage%data=[real(other%position,c_double)]
 side=[real(right%position,c_double),real(other%position,c_double)]
 total=1152921504606846989_c_int64_t+right%position
 status=0
 if(mode==1)status=2
 if(mode==2)other%position=-1
 if(mode==3)right%position=-1
end subroutine
'''


class OwnedOutputTests(unittest.TestCase):
 setup_fixture=fixture.ForwardObjectTests.setup_fixture
 emit=fixture.ForwardObjectTests.emit
 python_outputs=fixture.ForwardObjectTests.python_outputs

 def setUp(self):
  fixture.ForwardObjectTests.setUp(self)
  self.text=fixture.SOURCE.replace('only:c_double','only:c_double,c_int64_t').replace(
   'public :: counter,initialize,push,query,combine',
   'public :: counter,initialize,push,query,combine,export_pair,export_without_status,valid_counter').replace(
   'end module',NATIVE+'end module')
  self.native.write_text(self.text,encoding='ascii')
  completion=dict(function=dict(source='native.f90',module='original',procedure='valid_counter'),
   success=True,failure_status=7)
  docs=dict(left='immutable source',state='transactional state',delta='increment',mode='failure mode',
   right='distinct live destination',other='second distinct live destination',
   side='shape (cap); numeric side result',total='exact scalar result',status='completion',used='required extent')
  self.entry=dict(name='export_pair',target='export_pair',shapes=dict(side=['cap']),
   description='Produce independently owned values and numeric side results.',argument_docs=docs,
   owned_arguments=dict(left=dict(type='counter',access='read'),state=dict(type='counter',access='transactional'),
    **{n:dict(type='counter',access='output',completion=copy.deepcopy(completion)) for n in ('right','other')}),
   output_capacity=dict(side=dict(sizes=['used'],allow_unallocated=False)),
   integer_kinds=dict(total=dict(module='iso_c_binding',kind='c_int64_t',bits=64)))
  self.bridge['entries'].append(self.entry)
  handle=dict(type='counter',release_symbol='example_counter_destroy')
  self.config['subroutines']['export_pair']=dict(symbol='example_export_pair',
   dimensions=[dict(name='cap',minimum=0)],shapes=self.entry['shapes'],status_argument='status',
   invalid_status=9,shape_contract=True,recursive_adapter=True,description=self.entry['description'],
   argument_docs=docs,opaque_handles={n:dict(handle) for n in ('left','state','right','other')},
   integer_kinds=self.entry['integer_kinds'])
  self.config['argument_docs']['cap']='numeric side-result capacity'
  self.policy['array_groups']['optional']['output_dimensions']['export_pair']=dict(cap=0)
  no_status=dict(name='export_without_status',target='export_without_status',shapes={},
   description='Validate a native object output without a native status argument.',
   argument_docs=dict(left='immutable source',delta='increment',right='distinct destination',status='completion'),
   owned_arguments={n:copy.deepcopy(self.entry['owned_arguments'][n]) for n in ('left','right')})
  self.bridge['entries'].append(no_status)
  self.config['subroutines']['export_without_status']=dict(symbol='example_export_without_status',
   dimensions=[],shapes={},status_argument='status',invalid_status=9,scalar_only=True,shape_contract=True,
   recursive_adapter=True,description=no_status['description'],argument_docs=no_status['argument_docs'],
   opaque_handles={n:dict(handle) for n in ('left','right')})
  self.emit()

 def test_strict_output_reviews(self):
  baseline=copy.deepcopy(self.bridge)
  for change in ('missing','null','read','intent','optional','promoted','pointer',
   'predicate','precondition','function','result'):
   b=copy.deepcopy(baseline);e=b['entries'][-2];text=self.text
   if change=='missing':e['owned_arguments']['right'].pop('completion')
   elif change=='null':e['owned_arguments']['right']['completion']=None
   elif change=='read':e['owned_arguments']['left']['completion']=e['owned_arguments']['right']['completion']
   elif change=='intent':e['owned_arguments']['state']=copy.deepcopy(e['owned_arguments']['right'])
   elif change=='optional':text=text.replace('intent(out)::right,other','intent(out),optional::right,other')
   elif change=='promoted':e['owned_arguments']['right']['promote_optional']=True
   elif change=='pointer':text=text.replace('intent(out)::right,other','intent(out),pointer::right,other')
   elif change=='predicate':e['owned_arguments']['right']['completion']['function']['procedure']='query'
   elif change=='precondition':e['object_preconditions']=dict(right=e['owned_arguments']['right']['completion'])
   elif change=='function':
    text=text.replace('recursive subroutine export_pair(', 'recursive function export_pair(').replace(
     'side,total,status)\n type(counter)', 'side,total,status) result(answer)\n integer::answer\n type(counter)').replace(
     'end subroutine\nend module','end function\nend module')
   else:e['result_argument']='extra'
   self.native.write_text(text,encoding='ascii')
   with self.subTest(change=change),self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
  self.native.write_text(self.text,encoding='ascii')
  self.emit()
  bridge=self.source.read_text().split('    recursive subroutine export_pair(',1)[1]
  for n in ('right','other'):
   self.assertIn('allocate(fb_work_'+n+',stat=',bridge)
   self.assertNotIn('allocate(fb_work_'+n+',source=',bridge)

 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
 def test_checked_optimized_c_cpp_python(self):
  outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
  for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
  (self.root/'check.py').write_text(PYTHON,encoding='ascii')
  header=(self.root/'adapter.h').read_text()
  def call(name,**changes):
   symbol='example_'+name
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1])
   args=dict(handle='&left',state='left',left='left',right='right',other='other',start='3',
    status='&status',position='&position',checksum='&checksum',delta='8',mode='0',
    cap='2',side='side',total='&total',used='&used')
   args.update(changes);return symbol+'('+','.join(args[n] for n in names)+');'
  lines=['#include "adapter.h"','int main(void){void *left=0,*state=0,*right=0,*other=0;',
   'int status,position,used;double checksum,side[2];int64_t total;',
   call('counter_create'),call('counter_create',handle='&state'),
   call('counter_create',handle='&right'),call('counter_create',handle='&other'),
   call('initialize'),call('initialize',state='state',start='5'),
   call('initialize',state='right',start='20'),call('initialize',state='other',start='30'),
   call('export_pair',state='state',cap='1'),'if(status!=9||used!=2)return 1;',
   call('query',state='state'),'if(status||position!=5||checksum!=5)return 2;',
   call('export_pair',state='state',mode='1'),'if(status!=2)return 3;',
   call('export_pair',state='state',mode='2'),'if(status!=7)return 4;',
   call('query',state='right'),'if(status||position!=20||checksum!=20)return 5;',
   call('query',state='other'),'if(status||position!=30||checksum!=30)return 6;',
   call('export_pair',state='state',other='0'),'if(status!=9)return 7;',
   call('export_pair',state='state',right='left'),'if(status!=9)return 8;',
   call('export_pair',state='state',delta='2'),
   'if(status||side[0]!=5||side[1]!=6||total!=INT64_C(1152921504606846994))return 9;',
   call('query',state='state'),'if(status||position!=7||checksum!=7)return 10;',
   call('query',state='right'),'if(status||position!=5||checksum!=5)return 11;',
   call('query',state='other'),'if(status||position!=6||checksum!=6)return 12;',
   call('export_without_status',delta='4'),'if(status)return 14;',
   call('query',state='right'),'if(status||position!=7||checksum!=7)return 15;',
   call('export_without_status',delta='-100'),'if(status!=7)return 16;',
   call('query',state='right'),'if(status||position!=7||checksum!=7)return 17;',
   call('counter_destroy',handle='&other'),call('counter_destroy',handle='&right'),
   call('counter_destroy',handle='&state'),call('counter_destroy'),
   'if(status||left||state||right||other)return 13;','return 0;}']
  (self.root/'client.c').write_text('\n'.join(lines)+'\n',encoding='ascii')
  for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
   folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
   run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
    self.native,self.source,self.root/'adapter.f90','-o',library],folder)
   run(['python',self.root/'check.py',self.root/'python',library],folder)
   for compiler,standard in (('gcc','c11'),('g++','c++11')):
    if shutil.which(compiler):
     exe=folder/(compiler+'.exe')
     run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
      '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
     run([exe],folder)


PYTHON='''import os,sys,ctypes as C
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def query(h):
 r=api.query(h);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
def work(offset):
 with ExitStack() as stack:
  handles=[api.counter_create().outputs['handle'] for _ in range(4)]
  for h in handles:stack.callback(h.close)
  left,state,right,other=handles
  for h,n in zip((left,state,right,other),(3+offset,5,20,30)):
   assert api.initialize(h,n).status==0
  before=[query(h) for h in (left,state,right,other)]
  for mode,cap,status in ((0,0,9),(0,1,9),(1,2,2),(2,2,7),(3,2,7)):
   r=api.export_pair(left,state,8,mode,right,other,cap=cap)
   assert r.status==status,(r.status,status)
   assert [query(h) for h in (left,state,right,other)]==before
   if status==9:assert r.outputs['used']==2
  r=api.export_pair(left,state,2,0,right,other,cap=3)
  assert r.status==0
  assert r.outputs['total']==2**60+13+5+offset
  assert r.outputs['side'].tolist()==[5+offset,6+offset,0]
  assert query(state)==(7,7)
  assert query(right)==(5+offset,5+offset)
  assert query(other)==(6+offset,6+offset)
  assert query(left)==before[0]
  assert api.export_pair(left,state,2,0,left,other,cap=2).status==9
  assert api.export_without_status(left,4,right).status==0
  assert query(right)==(7+offset,7+offset)
  assert api.export_without_status(left,-100,right).status==7
  assert query(right)==(7+offset,7+offset)
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
