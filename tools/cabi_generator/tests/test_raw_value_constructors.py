# SPDX-License-Identifier: MIT
"""Explicit data-only public record copies without numerical completion methods."""
import os
import re
import shutil
import unittest
import generate
import test_forward_value_constructors as fixture
from test_generator import run


class RawValueConstructorTests(unittest.TestCase):
    setup_fixture = fixture.ValueConstructorTests.setup_fixture
    emit = fixture.ValueConstructorTests.emit
    python_outputs = fixture.ValueConstructorTests.python_outputs

    def setUp(self):
        fixture.ValueConstructorTests.setUp(self)
        self.text = self.text.replace('contains\n procedure :: code => record_code\nend type',
                                      'end type').replace(fixture.CODE, '')
        self.native.write_text(self.text, encoding='ascii')
        self.constructor['completion'] = None
        self.emit()

    def test_explicit_null_and_existing_schema_guards(self):
        self.assertEqual(self.emit(), self.emit())
        for value in (False, True, 0, [], {}, dict(unchecked=True)):
            self.constructor['completion'] = value
            with self.assertRaises(ValueError):
                self.emit()
        self.constructor['completion'] = None
        del self.constructor['completion']
        with self.assertRaises(ValueError):
            self.emit()
        self.constructor['completion'] = None
        for text in (self.text.replace('type,public :: record', 'type,public :: record\nprivate'),
                     self.text.replace('allocatable :: samples', 'pointer :: samples')):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'compilers required')
    def test_checked_optimized_data_copies_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        (self.root/'check-raw-record.py').write_text(PYTHON, encoding='ascii')
        header = (self.root/'adapter.h').read_text()

        def call(name, **changes):
            parameters = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', parameters)
            values = dict(handle='&h', destination='h', state='h', n='2', m='2',
                          samples='samples', weights='weights', count='999', status='&status',
                          values='&count', p='2', q='2', used_0='&rows', used_1='&columns')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'

        lines = ['#include "adapter.h"', 'int main(void){', 'void *h=0;',
            'int status,count,rows,columns;', 'double samples[4]={1,2,3,4},weights[4]={1,2,3,4},copied[4];',
            call('record_create'), call('from_values'), 'if(status)return 1;',
            call('get_count'), 'if(status||count!=999)return 2;',
            call('get_samples', values='copied'),
            'if(status||rows!=2||columns!=2||copied[3]!=4)return 3;',
            'samples[3]=99;', call('get_samples', values='copied'),
            'if(status||copied[3]!=4)return 4;',
            call('get_samples', p='1', values='copied'),
            'if(status!=9||rows!=2||columns!=2)return 5;',
            call('from_values', n='0', m='0', count='-7'), 'if(status)return 6;',
            call('get_count'), 'if(status||count!=-7)return 7;',
            call('record_destroy'), 'return 0;}']
        client = self.root/'raw-record.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90',
                 '-o', library], folder)
            run(['python', self.root/'check-raw-record.py', self.root/'python', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', self.root, client, library, '-o', exe], folder)
                    run([exe], folder)


PYTHON = '''import ctypes as C,os,shutil,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(k):
 h=api.record_create().outputs['handle']
 try:
  values=np.array([[k,np.nan],[np.inf,-np.inf]])
  assert api.from_values(values,[1+2j,3-4j],999,destination=h).status==0
  assert api.get_count(h).outputs['values']==999
  expected=values.copy();values[:]=88
  r=api.get_samples(h,p=2,q=2)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],expected)
  copied=r.outputs['values'];copied[:]=33
  np.testing.assert_array_equal(api.get_samples(h,p=2,q=2).outputs['values'],expected)
  r=api.get_samples(h,p=1,q=2)
  assert r.status==9 and r.outputs['used_0']==2 and r.outputs['used_1']==2
  assert api.from_values(np.empty((0,0)),[],-7,destination=h).status==0
  assert api.get_count(h).outputs['values']==-7
  assert api.get_samples(h).outputs['values'].shape==(0,0)
  try:api.from_values(np.ones((2,2)),[1j],4,destination=h)
  except ValueError:pass
  else:raise AssertionError('mismatched shared dimension accepted')
  assert api.get_count(h).outputs['values']==-7
 finally:h.close()
 try:api.from_values(np.empty((0,0)),[],0,destination=h)
 except ValueError:pass
 else:raise AssertionError('closed destination accepted')
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
'''
