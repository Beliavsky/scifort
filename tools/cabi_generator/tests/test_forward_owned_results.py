# SPDX-License-Identifier: MIT
"""Native constructor/method results commit to stable opaque boxes on success."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import generate


EXTRA='''
recursive function build(x,mode,offset,bias) result(out)
 real(c_double),intent(in)::x(:) !! input values
 integer,intent(in)::mode !! one requests native failure
 real(c_double),intent(in),optional::offset !! scalar offset
 real(c_double),intent(in),optional::bias(:) !! paired input values
 type(counter)::out
 out%result_status=1
 out%position=999
 out%storage%data=[999.0_c_double]
 if(mode==1)return
 if(present(bias))then
  if(size(bias)/=size(x))return
 end if
 out%position=int(sum(x))
 if(present(offset))out%position=out%position+int(offset)
 if(present(bias))out%position=out%position+int(sum(bias))
 out%storage%data=[real(out%position,c_double)]
 out%result_status=0
end function
recursive function shifted(source,delta) result(out)
 type(counter),intent(in)::source !! original immutable value
 integer,intent(in)::delta !! nonnegative increment
 type(counter)::out
 out%result_status=1
 if(delta<0)return
 out=source
 out%position=source%position+delta
 out%storage%data=[real(out%position,c_double)]
 out%result_status=0
end function
recursive function spawn(self,delta) result(out)
 class(counter),intent(in)::self !! original immutable value
 integer,intent(in)::delta !! nonnegative increment
 type(counter)::out
 out=shifted(self,delta)
end function
recursive integer function code(self) result(value)
 class(counter),intent(in)::self !! immutable value
 value=self%result_status
end function
'''


class OwnedResultTests(unittest.TestCase):
    setup_fixture=fixture.ForwardObjectTests.setup_fixture
    emit=fixture.ForwardObjectTests.emit
    python_outputs=fixture.ForwardObjectTests.python_outputs

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        self.config['argument_docs']['q']='optional paired input extent'
        self.policy['array_groups']['optional'].setdefault('input_names',{})['spawn']=dict(self='source')
        self.text=fixture.SOURCE.replace('public :: counter,initialize,push,query,combine',
            'public :: counter,initialize,push,query,combine,build,shifted')
        self.text=self.text.replace('integer :: position=0\nend type',
            'integer :: position=0\ninteger,public::result_status=1\ncontains\n'
            'procedure,public::code,spawn\nend type')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        for name,target,completion,inputs in (
                ('make_component','build',dict(component='result_status'),{}),
                ('make_method','build',dict(method='code'),{}),
                ('shift','shifted',dict(method='code'),dict(source=dict(type='counter',access='read'))),
                ('spawn','spawn',dict(component='result_status'),dict(self=dict(type='counter',access='read')))):
            shapes=dict(x=['n'],bias=['q']) if target=='build' else {}
            docs=dict(x='input values',mode='failure selector',offset='optional offset',bias='optional paired values') if shapes else dict(delta='increment',**{n:'read-only value' for n in inputs})
            docs.update(destination='live destination box; unchanged on failure',status='native completion or bridge failure')
            entry=dict(name=name,target=target,description='Assign a native function result.',
                shapes=shapes,argument_docs=docs,
                owned_result=dict(argument='destination',type='counter',completion=completion))
            if inputs:entry['owned_arguments']=inputs
            if name=='spawn':entry['method_receiver']='self'
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in ('n','q')] if shapes else [],
                shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=dict(docs),opaque_handles={
                    n:dict(type='counter',release_symbol='example_counter_destroy') for n in (*inputs,'destination')})
            if shapes:
                policy['optional_scalars']=dict(offset='has_offset');policy['optional_arrays']=dict(bias='has_bias')
                policy['argument_docs'].update(has_offset='offset presence',has_bias='bias presence')
                self.policy['array_groups']['optional'].setdefault('dimension_defaults',{})[name]=dict(q=0)
            else:policy['scalar_only']=True
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
        self.emit()

    def test_metadata_and_rejections(self):
        baseline=copy.deepcopy(self.bridge);self.assertEqual(self.emit(),self.emit())
        for rule in (None,{},dict(argument='destination',type='unknown',completion=dict(component='result_status')),
                dict(argument='x',type='counter',completion=dict(component='result_status')),
                dict(argument='destination',type='counter',completion=dict(component='position')),
                dict(argument='destination',type='counter',completion=dict(method='spawn')),
                dict(argument='destination',type='counter',completion=dict(method='missing')),
                dict(argument='destination',type='counter',completion={})):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][-4]['owned_result']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for change in (dict(result_argument='values'),dict(character_result={}),
                       dict(object_status={}),dict(result_record={})):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][-4].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('integer,public::result_status=1','logical,public::result_status=.true.'),
                self.text.replace('integer,public::result_status=1','integer,public::result_status(2)=1'),
                self.text.replace('procedure,public::code,spawn','procedure,private::code\nprocedure,public::spawn'),
                self.text.replace('recursive integer function code','recursive real(c_double) function code'),
                self.text.replace('type(counter)::out','type(counter),pointer::out'),
                self.text.replace('type(counter)::out','type(counter),allocatable::out'),
                self.text.replace('class(counter),intent(in)::self !! immutable value',
                    'class(counter),intent(inout)::self !! immutable value')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text();lines=['#include "adapter.h"','int main(void){',
            'void *first=0,*second=0;int status,position;double checksum,x[2]={1,2},bias[2]={3,4};']
        def call(name,**changes):
            params=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&first',state='first',source='first',destination='second',
                n='2',q='2',x='x',mode='0',has_offset='1',offset='5',has_bias='1',bias='bias',
                status='&status',position='&position',checksum='&checksum',delta='2')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        lines += [call('counter_create'),call('counter_create',handle='&second'),
            call('make_component',destination='first'),'if(status)return 1;',
            call('query'),'if(status||position!=15||checksum!=15)return 2;',
            call('shift'),'if(status)return 3;',call('query',state='second'),
            'if(status||position!=17||checksum!=17)return 4;',
            call('make_method',mode='1',destination='first'),'if(status!=1)return 5;',
            call('query'),'if(status||position!=15)return 6;',
            call('shift',destination='first'),'if(status!=9)return 7;',
            call('make_component',destination='0'),'if(status!=9)return 8;',
            call('counter_destroy'),call('counter_destroy',handle='&second'),'return 0;}']
        client=self.root/'client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,client,library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def query(h):
 r=api.query(h);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
def work(i,gate=None):
 first=api.counter_create().outputs['handle'];second=api.counter_create().outputs['handle']
 other=api.other_create().outputs['handle']
 try:
  for name in ('make_component','make_method'):
   method=getattr(api,name)
   for kw,expected in [({},3),({'offset':5},8),({'bias':[3,4]},10),({'offset':5,'bias':[3,4]},15)]:
    if gate:gate.wait()
    assert method([1,2],0,destination=first,**kw).status==0
    assert query(first)==(expected,expected)
    assert method([1,2],1,destination=first).status==1
    assert query(first)==(expected,expected)
   assert method([],0,destination=first,bias=[]).status==0
   assert query(first)==(0,0)
   assert method([1,2],0,destination=first,bias=[1]).status==1
   assert query(first)==(0,0)
  assert api.make_method([i,2],0,destination=first).status==0
  assert api.shift(first,3,second).status==0
  assert query(first)==(i+2,i+2) and query(second)==(i+5,i+5)
  assert api.spawn(first,4,second).status==0
  assert query(second)==(i+6,i+6)
  assert api.shift(first,-1,second).status==1 and query(second)==(i+6,i+6)
  assert api.shift(first,2,first).status==9 and query(first)==(i+2,i+2)
  try:api.make_method([1],0,destination=other)
  except (ValueError,TypeError):pass
  else:raise AssertionError('wrong destination type')
 finally:first.close();second.close();other.close()
 try:api.make_method([1],0,destination=first)
 except (ValueError,RuntimeError):pass
 else:raise AssertionError('closed destination')
work(0)
gate=Barrier(4,timeout=120)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda i:work(i,gate),range(4)))
'''
