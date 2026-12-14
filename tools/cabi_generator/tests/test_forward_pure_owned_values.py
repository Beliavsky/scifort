# SPDX-License-Identifier: MIT
"""Explicit status-free pure constructor results retain owned value transport."""
import copy,os,re,shutil,unittest
import forward_bridges,generate
import test_forward_objects as fixture
from test_generator import run

SOURCE='''
recursive pure function construct(x,offset,order) result(value)
 real(c_double),intent(in)::x(:) !! copied samples
 integer,intent(in),optional::offset !! optional adjustment
 character(len=1),intent(in),optional::order !! native single-character order
 type(counter)::value
 value%position=size(x)
 if(present(offset))value%position=value%position+offset
 if(present(order))then
  if(order=='F')value%position=value%position+10
 end if
 value%storage%data=x
end function
recursive pure function clone(source) result(value)
 type(counter),intent(in)::source !! copied owner
 type(counter)::value
 value=source
end function
'''

class PureOwnedValueTests(unittest.TestCase):
 setup_fixture=fixture.ForwardObjectTests.setup_fixture
 emit=fixture.ForwardObjectTests.emit
 python_outputs=fixture.ForwardObjectTests.python_outputs
 def setUp(self):
  fixture.ForwardObjectTests.setUp(self)
  text=fixture.SOURCE.replace('public :: counter,initialize,push,query,combine',
   'public :: counter,initialize,push,query,combine,construct,clone')
  self.text=text.rsplit('end module',1)[0]+SOURCE+'end module\n'
  self.native.write_text(self.text,encoding='ascii')
  for name in ('construct','clone'):
   shapes=dict(x=['n']) if name=='construct' else {}
   docs=dict(x='copied samples',offset='optional adjustment',order='native C/F order') if shapes else dict(source='read-only native value')
   docs.update(destination='distinct owning destination',status='zero success; invalid owner 9; allocation 8')
   e=dict(name=name,target=name,description='Copy a pure constructor value.',shapes=shapes,
    argument_docs=docs,owned_result=dict(argument='destination',type='counter',completion=None))
   handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy'))
   if name=='clone':
    e['owned_arguments']=dict(source=dict(type='counter',access='read'))
    handles['source']=handles['destination']
   p=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)] if shapes else [],
    shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
    description=e['description'],argument_docs=dict(docs),opaque_handles=handles)
   if shapes:
    p.update(optional_scalars=dict(offset='has_offset',order='has_order'),character_inputs=dict(order=dict(C=0,F=1)))
    p['argument_docs'].update(has_offset='presence flag',has_order='order presence')
   else:p['scalar_only']=True
   self.bridge['entries'].append(e);self.config['subroutines'][name]=p
  self.emit()

 def test_metadata_rejects_impure_or_output_constructors(self):
  for replacement in ('recursive function construct', 'impure elemental function construct'):
   self.native.write_text(self.text.replace('recursive pure function construct',replacement),encoding='ascii')
   with self.assertRaisesRegex(ValueError,'unconditional owned values'):self.emit()
  self.native.write_text(self.text.replace('integer,intent(in),optional::offset',
   'integer,intent(out),optional::offset'),encoding='ascii')
  with self.assertRaises(ValueError):self.emit()
  self.native.write_text(self.text,encoding='ascii')
  for change in (dict(side_outputs={}),dict(commit_inputs=True)):
   c=copy.deepcopy(self.bridge);c['entries'][-2]['owned_result'].update(change)
   with self.assertRaises(ValueError):forward_bridges.artifacts(c,self.root)

 def test_fixed_character_length_is_preserved(self):
  self.native.write_text(self.text.replace('character(len=1)','character(len=2)'),encoding='ascii')
  self.emit()
  with self.assertRaisesRegex(ValueError,'exact fixed native length'):
   generate.generate(self.config,self.root)

 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
 def test_checked_optimized_c_cpp_python(self):
  outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
  for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
  (self.root/'check.py').write_text('''import ctypes as C,sys,os,shutil,copy
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(i):
 a=api.counter_create().outputs['handle'];b=api.counter_create().outputs['handle']
 try:
  for x,kwargs,expected in (([1.,2.],{},2),([],{'offset':-3},-3),([3.],{'offset':0},1),([3.],{'order':'F'},11)):
   assert api.construct(x,destination=a,**kwargs).status==0
   assert api.query(a).outputs['position']==expected
   assert api.clone(a,destination=b).status==0
   assert api.query(b).outputs==api.query(a).outputs
   assert api.clone(a,destination=a).status==9
  assert api.construct([i],destination=a).status==0
  assert api.query(b).outputs['checksum']==3
 finally:a.close();b.close()
 try:api.construct([],destination=a)
 except (ValueError,RuntimeError):pass
 else:raise AssertionError('closed destination accepted')
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
''',encoding='ascii')
  header=(self.root/'adapter.h').read_text()
  def call(name,**changes):
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
   args=dict(handle='&a',destination='a',source='a',state='b',status='&status',x='x',n='2',
    has_offset='0',offset='0',has_order='0',order='0',position='&position',checksum='&checksum');args.update(changes)
   return 'example_'+name+'('+','.join(args[n] for n in names)+');'
  lines=['#include "adapter.h"','int main(void){void *a=0,*b=0;int status,position;double checksum,x[2]={1,2};',
   call('counter_create'),call('counter_create',handle='&b'),call('construct'),'if(status)return 1;',
   call('clone',destination='b'),'if(status)return 2;',call('query'),
   'if(status||position!=2||checksum!=3)return 3;',call('clone'),
   'if(status!=9)return 4;',call('construct',destination='0'),'if(status!=9)return 5;',
   call('counter_destroy'),call('counter_destroy',handle='&b'),'return 0;}']
  client=self.root/'client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
  for profile,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
   folder=self.root/profile;folder.mkdir();lib=folder/('sample.dll' if os.name=='nt' else 'sample.so')
   run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
   run(['python',self.root/'check.py',self.root/'python',lib],folder)
   for compiler,standard in (('gcc','c11'),('g++','c++11')):
    if shutil.which(compiler):
     exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
