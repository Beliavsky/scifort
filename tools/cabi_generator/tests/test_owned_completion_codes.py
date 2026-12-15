# SPDX-License-Identifier: MIT
"""Owned usable results with separately reported reviewed native completion codes."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_owned_result_capacities as fixture
from test_generator import run


class OwnedCompletionCodeTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultCapacityTests.setup_fixture
    emit=fixture.OwnedResultCapacityTests.emit
    python_outputs=fixture.OwnedResultCapacityTests.python_outputs

    def setUp(self):
        fixture.OwnedResultCapacityTests.setUp(self)
        self.text=self.text.replace('if(mode==3)out%result_status=7',
            'if(mode==3)out%result_status=7\nif(mode==4.or.mode==5)status=3\nif(mode==5)out%result_status=7')
        self.native.write_text(self.text,encoding='ascii')
        entry=copy.deepcopy(next(e for e in self.bridge['entries'] if e['name']=='with_indices'))
        entry['name']='with_completion'
        entry['native_status_output']=dict(argument='native_code',completed=[0,3])
        entry['argument_docs']['native_code']='native completion, including accepted warning three'
        policy=copy.deepcopy(self.config['subroutines']['with_indices'])
        policy.update(symbol='example_with_completion',argument_docs=entry['argument_docs'])
        self.bridge['entries'].append(entry)
        self.config['subroutines']['with_completion']=policy
        self.policy['array_groups']['optional']['output_dimensions']['with_completion']=dict(p=0)
        self.emit()

    def test_policy_validation_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit())
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},dict(argument='native_code',completed=[3]),
                     dict(argument='native_code',completed=[0,0]),
                     dict(argument='native_code',completed=[0,True]),
                     dict(argument='x',completed=[0,3])):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['native_status_output']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_warning_commit_and_rollback(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&h',status='&status',n='2',p='2',x='x',mode='4',
                indices='indices',native_code='&native_code',used='&used',destination='h',
                state='h',position='&position',checksum='&checksum')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client='\n'.join(['#include "adapter.h"','int main(void){',
            'void *h=0;int status,native_code,used,position,indices[2];double x[2]={2,3},checksum;',
            call('counter_create'),call('with_completion'),
            'if(status||native_code!=3||used!=2)return 1;',
            'x[0]=9;',call('with_completion',p='1'),
            'if(status!=9||native_code!=3)return 2;',call('query'),
            'if(status||position!=5)return 3;',call('with_completion',mode='5'),
            'if(status!=7||native_code!=3)return 4;',call('query'),
            'if(status||position!=5)return 5;',call('with_completion',mode='1',p='0'),
            'if(status!=5||native_code!=5)return 6;',call('counter_destroy'),'return status;}'])
        (self.root/'client.c').write_text(client,encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


PYTHON='''import ctypes as C,sys,os,shutil
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
if os.name=='nt':
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
h=api.counter_create().outputs['handle']
try:
 def position():
  result=api.query(h)
  assert result.status==0
  return result.outputs['position']
 result=api.with_completion([2.,3.],4,p=2,destination=h)
 assert result.status==0 and result.outputs['native_code']==3 and position()==5
 for mode,capacity,status,code in ((4,1,9,3),(5,2,7,3),(1,0,5,5),(2,2,9,0)):
  result=api.with_completion([9.,10.],mode,p=capacity,destination=h)
  assert result.status==status and result.outputs['native_code']==code,(mode,result)
  assert position()==5
 result=api.with_completion([9.,10.],0,p=2,destination=h)
 assert result.status==0 and result.outputs['native_code']==0 and position()==19
finally:h.close()
'''
