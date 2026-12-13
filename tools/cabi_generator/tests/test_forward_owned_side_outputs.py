# SPDX-License-Identifier: MIT
"""Reviewed numeric side outputs do not weaken owned result completion."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_results as fixture
from test_generator import run


EXTRA = '''
recursive function summarize(x,mode,checksum,matrix,status) result(out)
 real(c_double),intent(in)::x(:) !! input values
 integer,intent(in)::mode !! failure selector
 real(c_double),intent(out),optional::checksum !! sum of input values
 real(c_double),intent(out),optional::matrix(2,2) !! fixed summary matrix
 integer,intent(out),optional::status !! native completion
 type(counter)::out
 out=build(x,0)
 if(present(checksum))checksum=sum(x)
 if(present(matrix))matrix=reshape([1d0,2d0,3d0,4d0],[2,2])*sum(x)
 if(present(status))status=0
 if(mode==1)then
  if(present(status))status=5
 else if(mode==2)then
  out%result_status=7
 end if
end function
'''


class OwnedSideOutputTests(unittest.TestCase):
    setup_fixture = fixture.OwnedResultTests.setup_fixture
    emit = fixture.OwnedResultTests.emit
    python_outputs = fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text = self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
                                     'public :: counter,initialize,push,query,combine,build,shifted,summarize')
        self.text = self.text.rsplit('end module', 1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text, encoding='ascii')
        for name, matrix in (('summary', False), ('summary_matrix', True)):
            shapes = dict(x=['n'])
            docs = dict(x='input values', mode='failure selector', checksum='sum; unreadable on error',
                        status='completion status', destination='live owned result')
            if matrix:
                shapes['matrix'] = ['nr', 'nc']
                docs['matrix'] = 'summary; unreadable on error'
            entry = dict(name=name, target='summarize', description='Summarize into an owned value.',
                shapes=shapes, argument_docs=docs, owned_result=dict(argument='destination', type='counter',
                    completion=dict(method='code'), side_outputs=dict(checksum='required',
                        matrix='required' if matrix else 'omit')))
            policy = dict(symbol='example_'+name, dimensions=[dict(name=d, minimum=0)
                for dims in shapes.values() for d in dims], shapes=shapes, status_argument='status',
                invalid_status=9, shape_contract=True, recursive_adapter=True,
                description=entry['description'], argument_docs=dict(docs),
                opaque_handles=dict(destination=dict(type='counter', release_symbol='example_counter_destroy')))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name] = policy
            if matrix:
                self.policy['array_groups']['optional']['output_dimensions'][name] = dict(nr=2, nc=2)
        self.config['argument_docs'].update(nr='row capacity', nc='column capacity')
        self.emit()

    def test_schema_and_native_output_rejections(self):
        baseline = copy.deepcopy(self.bridge)
        for rules in (None, {}, [], dict(checksum='maybe'), dict(x='required'),
                      dict(status='required'), dict(missing='omit')):
            self.bridge = copy.deepcopy(baseline)
            self.bridge['entries'][-1]['owned_result']['side_outputs'] = rules
            with self.assertRaises(ValueError):
                self.emit()
        self.bridge = baseline
        for text in (self.text.replace('optional::matrix(2,2)', 'optional::matrix(:,:)'),
                     self.text.replace('intent(out),optional::checksum', 'intent(inout),optional::checksum'),
                     self.text.replace('intent(out),optional::matrix', 'intent(out),optional,pointer::matrix'),
                     self.text.replace('intent(out),optional::matrix', 'intent(out)::matrix')):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        script = fixture.PYTHON + '''
h=api.counter_create().outputs['handle']
try:
 for name in ('summary','summary_matrix'):
  result=getattr(api,name)([2,3],0,destination=h)
  assert result.status==0 and result.outputs['checksum']==5
  if name.endswith('matrix'):np.testing.assert_array_equal(result.outputs['matrix'],[[5,15],[10,20]])
  assert query(h)==(5,5)
  for mode,code in ((1,5),(2,7)):
   assert getattr(api,name)([8,9],mode,destination=h).status==code
   assert query(h)==(5,5)
finally:h.close()
'''
        (self.root/'check.py').write_text(script, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            params = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            values = dict(handle='&h', destination='h', state='h', n='2', mode='0', x='x',
                          checksum='&checksum', matrix='matrix', nr='2', nc='2', status='&status',
                          position='&position')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client = self.root/'client.c'
        client.write_text('\n'.join(['#include "adapter.h"', 'int main(void){',
            'void *h=0; int status,position; double checksum,matrix[4],x[2]={2,3};',
            call('counter_create'), 'if(status)return 1;', call('summary_matrix'),
            'if(status||checksum!=5||matrix[2]!=15)return 2;',
            call('summary_matrix', mode='1'), 'if(status!=5)return 3;',
            call('query'), 'if(status||position!=5)return 4;',
            call('summary_matrix', nr='1'), 'if(status!=9)return 5;',
            call('query'), 'if(status||position!=5)return 6;',
            call('counter_destroy'), 'return 0;}'])+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90', '-o', library], folder)
            run(['python', self.root/'check.py', self.root/'python', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if not shutil.which(compiler):
                    continue
                exe = folder/(compiler+'.exe')
                run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                     '-I', self.root, client, library, '-o', exe], folder)
                run([exe], folder)
