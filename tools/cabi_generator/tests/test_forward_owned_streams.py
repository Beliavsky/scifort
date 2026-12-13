# SPDX-License-Identifier: MIT
"""Full-width scalar seeds and transactional inputs with owned function values."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_results as fixture
from test_generator import run
import generate

EXTRA='''
recursive function seeded(seed) result(out)
 integer(int64),intent(in)::seed !! exact signed seed
 type(counter)::out
 out%position=int(mod(seed,1000_int64))
 out%storage%data=[real(out%position,c_double)]
 out%result_status=0
end function
recursive subroutine echo_seed(seed,returned,status)
 integer(int64),intent(in)::seed !! exact signed input
 integer(int64),intent(out)::returned !! unchanged signed result
 integer,intent(out)::status !! call status
 returned=seed
 status=0
end subroutine
recursive function advance(state,delta,mode,status) result(out)
 type(counter),intent(inout),optional::state !! explicit stream; fallback when absent
 integer(int64),intent(in)::delta !! exact signed increment selector
 integer,intent(in)::mode !! one native failure, two invalid returned value
 integer,intent(out),optional::status !! native completion
 type(counter)::out
 out%result_status=8
 if(present(status))status=8
 if(.not.present(state))return
 state%position=state%position+1
 state%storage%data=[real(state%position,c_double)]
 state%result_status=0
 out=state
 out%position=out%position+int(mod(delta,1000_int64))
 out%storage%data=[real(out%position,c_double)]
 if(mode==2)out%result_status=9
 if(present(status))then
  status=0
  if(mode==1)status=5
 end if
end function
'''


class OwnedStreamTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('use iso_c_binding,only:c_double',
            'use iso_c_binding,only:c_double\nuse iso_fortran_env,only:int64')
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted\npublic::seeded,advance,echo_seed')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        for name in ('seeded','advance','echo_seed'):
            docs=dict(status='native/transport status')
            integers=dict(delta=dict(module='iso_fortran_env',kind='int64',bits=64)) if name=='advance' else dict(seed=dict(module='iso_fortran_env',kind='int64',bits=64))
            docs.update({n:'exact signed scalar' for n in integers})
            entry=dict(name=name,target=name,description='Forward explicit state and exact signed scalars.',
                shapes={},argument_docs=docs,integer_kinds=integers)
            handles={}
            if name=='echo_seed':
                integers['returned']=dict(module='iso_fortran_env',kind='int64',bits=64)
                docs['returned']='exact signed output'
            else:
                docs['destination']='distinct owning result slot'
                handles['destination']=dict(type='counter',release_symbol='example_counter_destroy')
                entry['owned_result']=dict(argument='destination',type='counter',completion=dict(component='result_status'))
            if name=='advance':
                docs.update(state='required stream handle',mode='failure selector')
                entry['owned_arguments']=dict(state=dict(type='counter',access='transactional',promote_optional=True))
                entry['owned_result']['commit_inputs']=True
                handles['state']=dict(type='counter',release_symbol='example_counter_destroy')
            self.bridge['entries'].append(entry)
            policy=dict(symbol='example_'+name,dimensions=[],shapes={},scalar_only=True,status_argument='status',
                invalid_status=9,shape_contract=True,recursive_adapter=True,description=entry['description'],
                argument_docs=dict(docs),integer_kinds=integers)
            if handles:policy['opaque_handles']=handles
            self.config['subroutines'][name]=policy
        self.emit()

    def test_policy_and_import_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        index=next(i for i,e in enumerate(self.bridge['entries']) if e['name']=='advance')
        for change in ('missing_commit','false_commit','missing_promotion','false_promotion','wrong_module','wrong_kind','wrong_bits'):
            self.bridge=copy.deepcopy(baseline);entry=self.bridge['entries'][index]
            if change=='missing_commit':entry['owned_result'].pop('commit_inputs')
            if change=='false_commit':entry['owned_result']['commit_inputs']=False
            if change=='missing_promotion':entry['owned_arguments']['state'].pop('promote_optional')
            if change=='false_promotion':entry['owned_arguments']['state']['promote_optional']=False
            if change=='wrong_module':entry['integer_kinds']['delta']['module']='other'
            if change=='wrong_kind':entry['integer_kinds']['delta']['kind']='int32'
            if change=='wrong_bits':entry['integer_kinds']['delta']['bits']=128
            with self.subTest(change=change),self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        entry=next(e for e in self.bridge['entries'] if e['name']=='seeded')
        entry['owned_result']['commit_inputs']=True
        with self.assertRaises(ValueError):self.emit()
        entry['owned_result'].pop('commit_inputs')
        self.emit()
        text=self.source.read_text()
        self.assertEqual(text.count('use iso_fortran_env, only: int64'),1)
        self.assertNotIn('optional :: state',text)

    @unittest.skipUnless(shutil.which('gfortran'),'compiler required')
    def test_wrong_forward_width_fails_compilation(self):
        for entry in self.bridge['entries']:
            for rule in entry.get('integer_kinds',{}).values():rule['bits']=32
        self.emit()
        folder=self.root/'wrong_width';folder.mkdir()
        with self.assertRaises(AssertionError):
            run(['gfortran','-std=f2018','-c',self.native,self.source],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_atomic_results(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&state',state='state',destination='out',start='10',status='&status',mode='0',
                delta='INT64_MAX',seed='INT64_MIN',returned='&returned',position='&position',checksum='&checksum')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        text='\n'.join(['#include "adapter.h"','#include <stdint.h>','int main(void){',
            'void *state=0,*out=0;int status,position;double checksum;int64_t returned;',
            call('counter_create'),call('counter_create',handle='&out'),call('initialize'),call('seeded'),
            'if(status)return 1;',call('query',state='out'),'if(status||position!=-808)return 2;',
            call('echo_seed'),'if(status||returned!=INT64_MIN)return 3;',
            call('advance',mode='1'),'if(status!=5)return 4;',call('query'),
            'if(status||position!=10)return 5;',call('advance',mode='2'),'if(status!=9)return 6;',
            call('query'),'if(status||position!=10)return 7;',call('advance'),
            'if(status)return 8;',call('query'),'if(status||position!=11)return 9;',call('query',state='out'),
            'if(status||position!=818)return 10;',call('advance',destination='state'),'if(status!=9)return 11;',
            call('counter_destroy',handle='&out'),call('counter_destroy'),'return 0;}'])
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
 state=api.counter_create().outputs['handle'];out=api.counter_create().outputs['handle']
 try:
  assert api.initialize(state,10).status==0
  for seed in (-(2**63),2**63-1,-1,0,2**53+1):
   assert api.echo_seed(seed).outputs['returned']==seed
   remainder=seed%1000 if seed>=0 else -((-seed)%1000)
   assert api.seeded(seed,destination=out).status==0 and position(out)==remainder
  old=position(out)
  assert api.advance(state,2**63-1,1,out).status==5 and position(state)==10 and position(out)==old
  assert api.advance(state,2**63-1,2,out).status==9 and position(state)==10 and position(out)==old
  assert api.advance(state,2**63-1,0,out).status==0 and position(state)==11 and position(out)==818
  assert api.advance(state,0,0,state).status==9 and position(state)==11
  for value in (2**63,-2**63-1,1.5,True):
   try:api.seeded(value,destination=out)
   except (ValueError,TypeError,OverflowError):pass
   else:raise AssertionError('inexact seed accepted')
  try:api.advance(None,0,0,out)
  except (ValueError,TypeError):pass
  else:raise AssertionError('missing state accepted')
 finally:state.close();out.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
