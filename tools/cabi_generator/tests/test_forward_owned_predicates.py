# SPDX-License-Identifier: MIT
"""Explicit logical completion mapping, without exposing native logical layout."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_results as fixture
from test_generator import run
import generate


PREDICATES = '''
recursive logical function valid(self) result(ok)
 class(counter),intent(in)::self !! immutable value
 ok=self%result_status==0
end function
recursive function invalid(self) result(ok)
 class(counter),intent(in)::self !! immutable value
 logical::ok
 ok=self%result_status/=0
end function
recursive function build_reported(x,mode,offset,bias,status) result(out)
 real(c_double),intent(in)::x(:) !! input values
 integer,intent(in)::mode !! failure selector
 real(c_double),intent(in),optional::offset !! scalar offset
 real(c_double),intent(in),optional::bias(:) !! paired input values
 integer,intent(out),optional::status !! native completion
 type(counter)::out
 out=build(x,0,offset,bias)
 if(present(status))then
  status=0
  if(mode==1)status=5
 end if
end function
'''


class OwnedPredicateTests(unittest.TestCase):
    setup_fixture = fixture.OwnedResultTests.setup_fixture
    emit = fixture.OwnedResultTests.emit
    python_outputs = fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text = self.text.replace('procedure,public::code,spawn',
                                     'procedure,public::code,spawn,valid,invalid')
        self.text = self.text.rsplit('end module', 1)[0]+PREDICATES+'end module\n'
        self.text = self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,build_reported')
        self.native.write_text(self.text, encoding='ascii')
        for name, method, success in (('make_valid', 'valid', True),
                                      ('make_not_invalid', 'invalid', False)):
            entry = copy.deepcopy(self.bridge['entries'][-4])
            entry['name'] = name
            entry['owned_result']['completion'] = dict(method=method, success=success, failure_status=7)
            policy = copy.deepcopy(self.config['subroutines']['make_component'])
            policy['symbol'] = 'example_'+name
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name] = policy
            self.policy['array_groups']['optional']['dimension_defaults'][name] = dict(q=0)
        entry = copy.deepcopy(next(e for e in self.bridge['entries'] if e['name']=='make_valid'))
        entry.update(name='make_reported', target='build_reported')
        policy = copy.deepcopy(self.config['subroutines']['make_valid'])
        policy['symbol'] = 'example_make_reported'
        self.bridge['entries'].append(entry)
        self.config['subroutines']['make_reported'] = policy
        self.policy['array_groups']['optional']['dimension_defaults']['make_reported'] = dict(q=0)
        entry = copy.deepcopy(next(e for e in self.bridge['entries'] if e['name']=='query'))
        entry.update(name='query_valid', object_preconditions=dict(
            state=dict(method='valid', success=True, failure_status=6)))
        policy = copy.deepcopy(self.config['subroutines']['query'])
        policy['symbol'] = 'example_query_valid'
        self.bridge['entries'].append(entry)
        self.config['subroutines']['query_valid'] = policy
        self.emit()

    def test_validation_and_integer_compatibility(self):
        baseline = copy.deepcopy(self.bridge)
        entry = next(e for e in self.bridge['entries'] if e['name']=='make_valid')
        index = self.bridge['entries'].index(entry)
        for rule in (dict(method='valid'),
                     dict(method='code', success=True, failure_status=1),
                     dict(method='valid', success=1, failure_status=1),
                     dict(method='valid', success=True, failure_status=True),
                     dict(method='valid', success=True, failure_status=0),
                     dict(method='valid', success=True, failure_status=2**31),
                     dict(method='valid', success=True),
                     dict(component='result_status', success=True, failure_status=1)):
            with self.subTest(rule=rule):
                self.bridge = copy.deepcopy(baseline)
                self.bridge['entries'][index]['owned_result']['completion'] = rule
                with self.assertRaises(ValueError):
                    self.emit()
        self.bridge = baseline
        for text in (self.text.replace('logical::ok', 'logical,allocatable::ok'),
                     self.text.replace('logical::ok', 'logical::ok(2)'),
                     self.text.replace('logical::ok', 'logical(kind=1)::ok'),
                     self.text.replace('procedure,public::code,spawn,valid,invalid',
                         'procedure,public::code,spawn,valid\nprocedure,private::invalid')):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        output = self.emit()
        self.assertEqual(output, self.emit())
        self.assertIn('status=fb_result%code()', self.source.read_text())
        self.assertIn('status=merge(0,7,fb_result%valid() .eqv. .true.)', self.source.read_text())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        python = fixture.PYTHON.replace("('make_component','make_method')",
            "('make_component','make_method','make_valid','make_not_invalid')")
        python = python.replace('assert method([1,2],1,destination=first).status==1',
            "assert method([1,2],1,destination=first).status==(7 if name.startswith('make_v') or name=='make_not_invalid' else 1)")
        python = python.replace('assert method([1,2],0,destination=first,bias=[1]).status==1',
            "assert method([1,2],0,destination=first,bias=[1]).status==(7 if name.startswith('make_v') or name=='make_not_invalid' else 1)")
        python += '''
h=api.counter_create().outputs['handle']
try:
 assert api.query_valid(h).status==6
 assert api.make_valid([2,3],0,destination=h).status==0
 assert api.query_valid(h).outputs['position']==5
 assert api.make_reported([8,9],1,destination=h).status==5
 assert api.query_valid(h).outputs['position']==5
 assert api.make_reported([8,9],0,destination=h).status==0
 assert api.query_valid(h).outputs['position']==17
finally:h.close()
'''
        (self.root/'check.py').write_text(python, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            params = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            values = dict(handle='&h', state='h', destination='h', n='2', q='0', x='x', mode='0',
                          has_offset='0', offset='0', has_bias='0', bias='x', status='&status',
                          position='&position', checksum='&checksum')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        lines = ['#include "adapter.h"', 'int main(void){',
                 'void *h=0; int status,position; double checksum,x[2]={2,3};',
                 call('counter_create'), call('query_valid'), 'if(status!=6)return 1;']
        for name in ('make_valid', 'make_not_invalid'):
            lines += [call(name), 'if(status)return 2;', call('query_valid'),
                      'if(status||position!=5||checksum!=5)return 3;', call(name, mode='1'),
                      'if(status!=7)return 4;', call('query_valid'),
                      'if(status||position!=5)return 5;']
        lines += [call('make_reported', mode='1'), 'if(status!=5)return 6;',
                  call('query_valid'), 'if(status||position!=5)return 7;',
                  call('make_reported', has_offset='1', offset='4'), 'if(status)return 8;',
                  call('query_valid'), 'if(status||position!=9)return 9;',
                  call('counter_destroy'), 'return 0;}']
        client = self.root/'client.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library], folder)
            run(['python',self.root/'check.py',self.root/'python',library], folder)
            for compiler, standard in (('gcc','c11'), ('g++','c++11')):
                if not shutil.which(compiler):
                    continue
                exe = folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,client,library,'-o',exe], folder)
                run([exe], folder)
