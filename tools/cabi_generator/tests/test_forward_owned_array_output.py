# SPDX-License-Identifier: MIT
"""Allocated native values publish atomically into distinct caller-owned slots."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_results as fixture
from test_generator import run
import generate

EXTRA='''
recursive subroutine path(state,source_values,steps,values,mode,status)
 type(counter),intent(inout)::state !! transactional state
 type(counter),intent(in)::source_values(:) !! shape (m); immutable source counters
 real(c_double),intent(in)::steps(:) !! shape (n); requested offsets
 type(counter),allocatable,intent(out)::values(:) !! shape (n); returned values
 integer,intent(in)::mode !! one native failure, two missing allocation
 integer,intent(out)::status !! call status
 integer::i,n
 n=size(steps)
 allocate(values(n))
 state%position=state%position+n
 state%storage%data=[real(state%position,c_double)]
 status=5
 if(size(source_values)==0.and.n>0)return
 do i=1,n
  values(i)=source_values(1)
  values(i)%position=values(i)%position+int(steps(i))
  values(i)%storage%data=[real(values(i)%position,c_double)]
 end do
 if(mode==1)return
 if(mode==2)deallocate(values)
 status=0
end subroutine
'''


class OwnedArrayOutputTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,path')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        docs=dict(state='trial state',source_values='borrowed immutable source values',steps='offsets',
                  values='distinct live result slots; unchanged on failure',mode='failure selector',
                  status='native/transport status',used='returned result count')
        shapes=dict(source_values=['m'],steps=['n'],values=['p'])
        self.bridge['entries'].append(dict(name='path',target='path',description='Publish a native value array.',
            shapes=shapes,argument_docs=docs,owned_arguments=dict(state=dict(type='counter',access='transactional')),
            owned_array_arguments=dict(source_values=dict(type='counter',access='snapshot')),
            owned_array_output=dict(argument='values',type='counter',size='used')))
        handle=dict(type='counter',release_symbol='example_counter_destroy')
        self.config['argument_docs'].update(m='input value count',n='query count',p='live output-slot capacity')
        self.config['subroutines']['path']=dict(symbol='example_path',dimensions=[dict(name=d,minimum=0) for d in ('m','n','p')],
            shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
            description='Publish a native value array.',argument_docs=docs,opaque_handles=dict(state=handle),
            borrowed_handle_arrays=dict(source_values=handle,values=handle))
        self.emit()

    def test_policy_provider_and_native_output_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        for policy in (None,{},dict(argument='values',type='unknown',size='used'),
                       dict(argument='values',type='counter',size='state'),
                       dict(argument='values',type='counter',size='fb_used')):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][-1]['owned_array_output']=policy
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('type(counter),allocatable,intent(out)::values(:)',
                                      'type(counter),allocatable,intent(out),optional::values(:)'),
                     self.text.replace('type(counter),allocatable,intent(out)::values(:)',
                                      'type(counter),pointer,intent(out)::values(:)'),
                     self.text.replace('type(counter),allocatable,intent(out)::values(:)',
                                      'type(payload),allocatable,intent(out)::values(:)'),
                     self.text.replace('type(counter),allocatable,intent(out)::values(:)',
                                      'type(counter),allocatable,intent(out)::values(:,:)')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii')
        self.assertEqual(self.emit(),self.emit())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_atomic_arrays(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&state',state='state',start='10',status='&status',position='&position',checksum='&checksum',
                source_values='inputs',steps='steps',values='slots',mode='0',used='&used',m='1',n='2',p='2')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        text='\n'.join(['#include "adapter.h"','int main(void){',
            'void *state=0,*input=0,*one=0,*two=0;void *inputs[1],*slots[2];',
            'double steps[2]={1,2},checksum;int status,used,position;',call('counter_create'),call('initialize'),
            call('counter_create',handle='&input'),call('initialize',state='input',start='3'),
            call('counter_create',handle='&one'),call('counter_create',handle='&two'),
            'inputs[0]=input;slots[0]=one;slots[1]=two;',call('path'),'if(status||used!=2)return 1;',
            call('query',state='one'),'if(status||position!=4)return 2;',
            call('path',p='1'),'if(status!=9||used!=2)return 3;',call('query'),
            'if(status||position!=12)return 4;',call('path',mode='1'),'if(status!=5||used!=0)return 5;',
            'slots[1]=one;',call('path'),'if(status!=9||used!=0)return 6;',
            'slots[1]=0;',call('path'),'if(status!=9)return 7;',
            'slots[1]=two;',call('path',mode='2'),'if(status!=9||used!=0)return 8;',
            call('counter_destroy',handle='&one'),call('counter_destroy',handle='&two'),
            call('counter_destroy',handle='&input'),call('counter_destroy'),'return 0;}'])
        source=self.root/'client.c';source.write_text(text,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,source,library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def position(h):return api.query(h).outputs['position']
def work(i):
 hs=[api.counter_create().outputs['handle'] for _ in range(5)]
 state,source,a,b,extra=hs
 try:
  for h,v in zip(hs,[10,3,70,80,90]):assert api.initialize(h,v).status==0
  r=api.path(state,[source],[1,2],[a,b,extra],0)
  assert r.status==0 and r.outputs['used']==2
  assert [position(h) for h in hs]==[12,3,4,5,90]
  r=api.path(state,[source],[1,2],[a],0)
  assert r.status==9 and r.outputs['used']==2 and position(state)==12 and position(a)==4
  for mode,status in [(1,5),(2,9)]:
   r=api.path(state,[source],[1,2],[a,b],mode)
   assert r.status==status and r.outputs['used']==0 and position(state)==12
   assert position(a)==4 and position(b)==5
  for outputs in ([a,a],[state,b],[source,b]):
   r=api.path(state,[source],[1,2],outputs,0);assert r.status==9 and r.outputs['used']==0
  r=api.path(state,[],[],[],0);assert r.status==0 and r.outputs['used']==0 and position(state)==12
  r=api.path(state,[source],[],[a,b],0);assert r.status==0 and position(a)==4 and position(b)==5
  foreign=api.other_create().outputs['handle']
  try:
   try:api.path(state,[source],[1],[foreign],0)
   except (ValueError,TypeError):pass
   else:raise AssertionError('wrong output type accepted')
  finally:foreign.close()
  a.close()
  try:api.path(state,[source],[1],[a],0)
  except ValueError:pass
  else:raise AssertionError('closed output slot accepted')
 finally:
  for h in hs:h.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
