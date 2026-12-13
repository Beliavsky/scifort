# SPDX-License-Identifier: MIT
"""Owned values with explicitly opted-in assumed-shape numeric side outputs."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_side_outputs as fixture
from test_generator import run
import generate


class OwnedArraySideOutputTests(fixture.OwnedSideOutputTests):
    test_schema_and_native_output_rejections = None
    test_checked_optimized_c_cpp_python = None

    def setUp(self):
        super().setUp()
        extra=fixture.EXTRA.replace('summarize','dynamic_summary').replace('matrix(2,2)','matrix(:,:)')
        extra=extra.replace('if(present(matrix))matrix=reshape([1d0,2d0,3d0,4d0],[2,2])*sum(x)',
            '''if(present(matrix))then
 if(size(matrix,1)/=size(x).or.size(matrix,2)/=2)then
  if(present(status))status=5
  return
 end if
 matrix(:,1)=x
 matrix(:,2)=2*x
end if''')
        self.text=self.text.replace('public :: counter,', 'public :: dynamic_summary,counter,',1)
        self.text=self.text.rsplit('end module',1)[0]+extra+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        entry=copy.deepcopy(self.bridge['entries'][-1])
        entry.update(name='dynamic_summary',target='dynamic_summary',shapes=dict(x=['n'],matrix=['n','two']))
        entry['owned_result']['side_outputs']['matrix']='required_array'
        self.bridge['entries'].append(entry)
        policy=copy.deepcopy(self.config['subroutines']['summary_matrix'])
        policy.update(symbol='example_dynamic_summary',dimensions=[dict(name=d,minimum=0) for d in ('n','two')],
                      shapes=entry['shapes'])
        self.config['subroutines']['dynamic_summary']=policy
        self.config['argument_docs']['two']='output column count, two for a valid native request'
        self.policy['array_groups']['optional']['output_dimensions']['dynamic_summary']=dict(two=2)
        self.emit()

    def test_explicit_opt_in_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for action in ('required','omit',None):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['owned_result']['side_outputs']['matrix']=action
            # Omission is allowed for an optional output, but it also needs its
            # removed shape policy. A retained assumed-shape output needs opt-in.
            with self.assertRaises(ValueError):self.emit()
        for shape in (None,[],['n'],['n',1]):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['shapes']['matrix']=shape
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('optional::matrix(:,:)','optional,pointer::matrix(:,:)'),
                     self.text.replace('optional::matrix(:,:)','optional,allocatable::matrix(:,:)'),
                     self.text.replace('optional::matrix(:,:)','optional::matrix(0:,:)')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_compiled_dynamic_outputs_and_owner_rollback(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(fixture.fixture.PYTHON+'''
h=api.counter_create().outputs['handle']
try:
 for x in ([],[2.],[2.,3.,5.]):
  result=api.dynamic_summary(x,0,destination=h)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['matrix'],np.column_stack((x,np.asarray(x)*2)))
  assert result.outputs['checksum']==sum(x)
  assert query(h)==(int(sum(x)),int(sum(x)))
 before=query(h)
 for mode,code in ((1,5),(2,7)):
  assert api.dynamic_summary([9,10],mode,destination=h).status==code
  assert query(h)==before
 assert api.dynamic_summary([2,3],0,two=1,destination=h).status==5
 assert query(h)==before
finally:h.close()
''',encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&h',destination='h',state='h',n='3',two='2',mode='0',x='x',
                        checksum='&checksum',matrix='matrix',status='&status',position='&position')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client='\n'.join(['#include "adapter.h"','int main(void){',
            'void*h=0;int status,position;double checksum,matrix[6],x[3]={2,3,5};',
            call('counter_create'),'if(status)return 1;',call('dynamic_summary'),
            'if(status||checksum!=10||matrix[2]!=5||matrix[5]!=10)return 2;',
            call('dynamic_summary',two='1'),'if(status!=5)return 3;',call('query'),
            'if(status||position!=10)return 4;',call('dynamic_summary',n='-1'),
            'if(status!=9)return 5;',call('query'),'if(status||position!=10)return 6;',
            call('counter_destroy'),'return status;}'])+'\n'
        (self.root/'client.c').write_text(client,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


if __name__=='__main__':
    unittest.main()
