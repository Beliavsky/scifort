# SPDX-License-Identifier: MIT
"""Explicit ASCII byte buffers preserve native scalar string semantics."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_results as fixture
from test_generator import run

EXTRA='''
recursive function build_text(text,mode,status) result(out)
 character(len=*),intent(in)::text !! printable ASCII input
 integer,intent(in)::mode !! failure selector
 integer,intent(out)::status !! native completion
 type(counter)::out
 integer::i
 out%position=len(text)
 out%storage%data=[real(sum([(iachar(text(i:i)),i=1,len(text))]),c_double)]
 out%result_status=0
 status=0
 if(mode==1)status=5
 if(mode==2)out%result_status=7
end function
'''


class TextInputTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,build_text')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        rule=dict(encoding='ascii',minimum_length=0,maximum_length=32,allocation_status=8)
        docs=dict(text='printable ASCII bytes; length is explicit',mode='failure selector',status='native or transport completion',destination='live result owner')
        entry=dict(name='build_text',target='build_text',description='Forward an ASCII scalar string.',
            shapes=dict(text=['n_text']),argument_docs=docs,text_inputs=dict(text=rule),
            owned_result=dict(argument='destination',type='counter',completion=dict(method='code')))
        self.bridge['entries'].append(entry)
        self.config['argument_docs']['n_text']='text length, excluding any NUL terminator'
        self.config['subroutines']['build_text']=dict(symbol='example_build_text',dimensions=[dict(name='n_text',minimum=0)],
            shapes=entry['shapes'],status_argument='status',invalid_status=9,recursive_adapter=True,shape_contract=True,
            description=entry['description'],argument_docs=docs,opaque_handles=dict(
                destination=dict(type='counter',release_symbol='example_counter_destroy')),
            text_inputs=dict(text=dict(encoding='ascii',kind='fb_text_c_char',minimum_length=0,maximum_length=32)))
        self.emit()

    def test_metadata_and_rejections(self):
        header = '\n'.join(text for path, text in generate.generate(self.config,self.root).items()
                           if path.suffix=='.h')
        self.assertIn('printable ASCII bytes with explicit lengths', header)
        self.assertIn('exclude the NUL terminator', header)
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},dict(encoding='utf8',minimum_length=0,maximum_length=32,allocation_status=8),
                     dict(encoding='ascii',minimum_length=-1,maximum_length=32,allocation_status=8),
                     dict(encoding='ascii',minimum_length=1,maximum_length=0,allocation_status=8)):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][-1]['text_inputs']['text']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('intent(in)::text','intent(in),optional::text'),
                     self.text.replace('character(len=*)','character(len=3)')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script=fixture.PYTHON+'''
h=api.counter_create().outputs['handle']
try:
 for text in ('','C12',"O'Brien",' leading and trailing ',b'XYZ',bytearray(b'ABC')):
  payload=text.encode('ascii') if isinstance(text,str) else bytes(text)
  assert api.build_text(text,0,destination=h).status==0
  assert query(h)==(len(payload),sum(payload))
 before=query(h)
 for mode,status in ((1,5),(2,7)):
  assert api.build_text('changed',mode,destination=h).status==status
  assert query(h)==before
 for bad in ('x'*33,'\\0','cafe'+chr(233),b'\\xff',123,[65,66]):
  try:api.build_text(bad,0,destination=h)
  except (ValueError,TypeError):pass
  else:raise AssertionError('invalid text accepted')
  assert query(h)==before
finally:h.close()
'''
        (self.root/'check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&h',destination='h',state='h',text='text',n_text='3',mode='0',status='&status',position='&position',checksum='&checksum')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=self.root/'client.c'
        client.write_text('\n'.join(['#include "adapter.h"','int main(void){void *h=0;int status,position;double checksum;',
            'char text[3]={67,49,50};',call('counter_create'),call('build_text'),'if(status)return 1;',
            call('query'),'if(status||position!=3||checksum!=166)return 2;',
            'text[1]=0;',call('build_text'),'if(status!=9)return 3;',call('query'),
            'if(status||position!=3||checksum!=166)return 4;',call('counter_destroy'),'return 0;}'])+'\n',encoding='ascii')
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
