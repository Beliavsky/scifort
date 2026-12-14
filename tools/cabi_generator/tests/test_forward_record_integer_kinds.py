# SPDX-License-Identifier: MIT
"""Reviewed record integer widths and logical scalars retain exact copied values."""
import copy,os,re,shutil,unittest
import forward_bridges,generate
import test_forward_value_constructors as fixture
from test_generator import run

class RecordKindTests(unittest.TestCase):
 setup_fixture=fixture.ValueConstructorTests.setup_fixture
 emit=fixture.ValueConstructorTests.emit
 python_outputs=fixture.ValueConstructorTests.python_outputs
 def setUp(self):
  fixture.ValueConstructorTests.setUp(self)
  self.text=self.text.replace('use iso_c_binding,only:c_double',
   'use iso_c_binding,only:c_double\nuse iso_fortran_env,only:int32,int64')
  self.text=self.text.replace(' integer :: count=0',
   ' integer :: count=0\n integer(int32)::low=0\n integer(int64)::high=0\n integer(int64),allocatable::counts(:)\n logical::enabled=.false.')
  self.native.write_text(self.text,encoding='ascii')
  self.rule32=dict(module='iso_fortran_env',kind='int32',bits=32)
  self.rule64=dict(module='iso_fortran_env',kind='int64',bits=64)
  kinds=dict(low=self.rule32,high=self.rule64,counts=self.rule64)
  entry=self.bridge['value_constructors'][0]
  entry['components'].update(low=[],high=[],counts=['r'],enabled=[])
  entry['integer_kinds']=kinds
  entry['argument_docs'].update(low='exact signed32 scalar',high='exact signed64 scalar',counts='exact count vector',enabled='logical flag')
  c=self.config['subroutines']['from_values']
  c['dimensions'].append(dict(name='r',minimum=0));c['shapes']['counts']=['r']
  c['integer_kinds']=kinds;c['logical_inputs']=dict(enabled=dict(false=0,true=1))
  self.config['argument_docs'].update(r='input integer-vector extent',cap64='integer-vector output capacity')
  for name,rank in (('low',0),('high',0),('counts',1),('enabled',0)):
   getter=dict(name='get_'+name,type='record',component=name,argument='state',output='values',
    shape=['cap64'] if rank else [],sizes=['used64'] if rank else [],allow_unallocated=bool(rank),
    description='Copy an exact record component.',argument_docs=dict(state='live record',values='copied component',status='completion',**({'used64':'required extent'} if rank else {})))
   if name!='enabled':getter['integer_kind']=kinds[name]
   self.bridge['properties'].append(getter)
   policy=dict(symbol='example_get_'+name,dimensions=[dict(name='cap64',minimum=0)] if rank else [],
    shapes=dict(values=['cap64']) if rank else {},status_argument='status',invalid_status=9,
    shape_contract=True,recursive_adapter=True,description=getter['description'],argument_docs=getter['argument_docs'],
    opaque_handles=dict(state=dict(type='record',release_symbol='example_record_destroy')))
   if name!='enabled':policy['integer_kinds']=dict(values=kinds[name])
   else:policy['logical_outputs']=dict(values=dict(false=0,true=1))
   if rank:self.policy['array_groups']['optional']['output_dimensions']['get_'+name]=dict(cap64=0)
   else:policy['scalar_only']=True
   self.config['subroutines']['get_'+name]=policy
  self.emit()
 def test_rejections_and_shared_imports(self):
  baseline=copy.deepcopy(self.bridge)
  source=self.source.read_text()
  self.assertEqual(source.count('use iso_fortran_env, only: int64'),1)
  self.assertEqual(source.count('use iso_fortran_env, only: int32'),1)
  for change in ('missing','module','kind','extra','logical'):
   b=copy.deepcopy(baseline);e=b['value_constructors'][0]
   if change=='missing':e['integer_kinds'].pop('high')
   if change=='module':e['integer_kinds']['high']['module']='unrelated'
   if change=='kind':e['integer_kinds']['high']['kind']='int32'
   if change=='extra':e['integer_kinds']['unknown']=self.rule64
   if change=='logical':e['integer_kinds']['enabled']=self.rule64
   with self.subTest(change=change),self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
  for rule in ({},dict(module='unrelated',kind='int64',bits=64),self.rule32):
   b=copy.deepcopy(baseline);b['properties'][-3]['integer_kind']=rule
   with self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
  b=copy.deepcopy(baseline);b['properties'][-1]['integer_kind']=self.rule64
  with self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
  self.native.write_text(self.text.replace('logical::enabled=.false.','logical,allocatable::enabled(:)'),encoding='ascii')
  with self.assertRaises(ValueError):self.emit()
 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
 def test_checked_optimized_c_cpp_python(self):
  outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
  for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
  (self.root/'check.py').write_text('''import ctypes as C,os,sys,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(i):
 h=api.record_create().outputs['handle']
 try:
  values=np.array([-2**63,2**63-1,2**53+1],dtype='>i8')
  def assign(count=2,**kw):
   args=dict(samples=[[1.,2.]],weights=[1j],count=count,low=-2**31,high=2**63-1,counts=values,enabled=True,destination=h);args.update(kw)
   return api.from_values(**args)
  assert assign().status==0
  values[:]=0
  assert api.get_low(h).outputs['values']==-2**31
  assert api.get_high(h).outputs['values']==2**63-1
  assert api.get_enabled(h).outputs['values']
  p=api.get_counts(h);assert p.status==9 and p.outputs['used64']==3
  np.testing.assert_array_equal(api.get_counts(h,cap64=3).outputs['values'],[-2**63,2**63-1,2**53+1])
  assert assign(count=3,high=0,enabled=False).status==6
  assert api.get_high(h).outputs['values']==2**63-1 and api.get_enabled(h).outputs['values']
  assert assign(high=-2**63,enabled=False,counts=np.empty(0,dtype=np.int64)).status==0
  assert api.get_high(h).outputs['values']==-2**63 and not api.get_enabled(h).outputs['values']
  assert api.get_counts(h).outputs['used64']==0
 finally:h.close()
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
''',encoding='ascii')
  header=(self.root/'adapter.h').read_text()
  def call(name,**changes):
   names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
   args=dict(handle='&h',state='h',destination='h',status='&status',n='1',m='2',r='3',samples='samples',weights='weights',count='2',low='INT32_MIN',high='INT64_MAX',counts='counts',enabled='1',values='out',cap64='3',used64='&used');args.update(changes)
   return 'example_'+name+'('+','.join(args[n] for n in names)+');'
  client=self.root/'client.c'
  client.write_text('\n'.join(['#include "adapter.h"','#include <stdint.h>',
   'int main(void){void *h=0;int status,used,flag;int64_t high,counts[3]={INT64_MIN,INT64_MAX,INT64_C(9007199254740993)},out[3];',
   'double samples[2]={1,2},weights[2]={0,1};',call('record_create'),call('from_values'),'if(status)return 1;',
   call('get_high',values='&high'),'if(status||high!=INT64_MAX)return 2;',call('get_enabled',values='&flag'),
   'if(status||flag!=1)return 3;',call('get_counts'),'if(status||used!=3||out[0]!=INT64_MIN||out[2]!=counts[2])return 4;',
   'out[0]=1234;',call('get_counts',cap64='0'),'if(status!=9||used!=3||out[0]!=1234)return 5;',
   call('get_counts',cap64='1'),'if(status!=9||used!=3)return 8;',
   call('from_values',enabled='2'),'if(status!=9)return 6;',call('get_high',values='&high'),
   'if(status||high!=INT64_MAX)return 7;',call('record_destroy'),'return 0;}'])+'\n',encoding='ascii')
  for profile,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
   folder=self.root/profile;folder.mkdir();lib=folder/('sample.dll' if os.name=='nt' else 'sample.so')
   run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
   run(['python',self.root/'check.py',self.root/'python',lib],folder)
   for compiler,standard in (('gcc','c11'),('g++','c++11')):
    if shutil.which(compiler):
     exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
