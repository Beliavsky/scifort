# SPDX-License-Identifier: MIT
"""Allocated side outputs gate owned native result publication."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_results as fixture
from test_generator import run

EXTRA='''
recursive function build_indices(x,mode,indices,status) result(out)
 real(c_double),intent(in)::x(:) !! input values
 integer,intent(in)::mode !! failure selector
 integer,allocatable,intent(out),optional::indices(:) !! one-based positions
 integer,intent(out)::status !! completion
 type(counter)::out
 integer::i
 out=build(x,0)
 if(present(indices).and.mode/=2)indices=[(i,i=1,size(x))]
 status=0
 if(mode==1)status=5
 if(mode==3)out%result_status=7
end function
'''

class OwnedResultCapacityTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,build_indices')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        for name,indices in (('with_indices',True),('without_indices',False)):
            shapes=dict(x=['n'])
            docs=dict(x='input values',mode='failure selector',status='completion',destination='live output slot')
            entry=dict(name=name,target='build_indices',shapes=shapes,argument_docs=docs,
                description='Forward an owned result with optional allocated indices.',
                owned_result=dict(argument='destination',type='counter',completion=dict(method='code')))
            if indices:
                shapes['indices']=['p'];docs.update(indices='one-based indices; unreadable on error',used='returned index count')
                entry['output_capacity']=dict(indices=dict(sizes=['used'],allow_unallocated=False))
                self.policy['array_groups']['optional']['output_dimensions'][name]=dict(p=0)
            else:entry['omit_optional']=dict(indices='Indices are not requested.')
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for dims in shapes.values() for d in dims],
                shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=docs,opaque_handles=dict(
                    destination=dict(type='counter',release_symbol='example_counter_destroy')))
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
        self.config['argument_docs'].update(p='index capacity')
        self.emit()

    def test_output_review_rejections(self):
        original=self.text
        self.native.write_text(original.replace('allocatable,intent(out),optional::indices','allocatable,intent(out)::indices'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(original,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script=fixture.PYTHON+'''
h=api.counter_create().outputs['handle']
try:
 r=api.with_indices([2,3],0,destination=h,p=2)
 assert r.status==0 and r.outputs['used']==2
 np.testing.assert_array_equal(r.outputs['indices'],[1,2])
 for mode,p,status in ((0,1,9),(1,2,5),(2,2,9),(3,0,7)):
  assert api.with_indices([8,9],mode,destination=h,p=p).status==status
  assert query(h)==(5,5)
 assert api.without_indices([8,9],0,destination=h).status==0
 assert query(h)==(17,17)
finally:h.close()
'''
        (self.root/'check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&h',destination='h',state='h',x='x',n='2',p='2',indices='indices',used='&used',mode='0',
                        status='&status',position='&position',checksum='&checksum')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=self.root/'client.c';client.write_text('\n'.join(['#include "adapter.h"','int main(void){',
            'void *h=0;int status,used,position,indices[2];double x[2]={2,3},checksum;',call('counter_create'),
            call('with_indices'),'if(status||used!=2||indices[1]!=2)return 1;',call('with_indices',p='1'),
            'if(status!=9)return 2;',call('query'),'if(status||position!=5)return 3;',call('without_indices'),
            'if(status)return 4;',call('counter_destroy'),'return 0;}'])+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',executable],folder)
                run([executable],folder)
