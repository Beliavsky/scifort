# SPDX-License-Identifier: MIT
"""Generated numeric record construction commits only after completion."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import generate

RECORD = '''
type,public :: record
 real(c_double),allocatable :: samples(:,:)
 complex(c_double),allocatable :: weights(:)
 integer :: count=0
contains
 procedure :: code => record_code
end type
'''
CODE = '''
recursive integer function record_code(self) result(value)
 class(record),intent(in)::self !! immutable numeric record
 value=6
 if(.not.allocated(self%samples).or..not.allocated(self%weights))return
 if(self%count/=size(self%samples,2))return
 if(size(self%weights)/=size(self%samples,1))return
 value=0
end function
'''


class ValueConstructorTests(unittest.TestCase):
    setup_fixture = fixture.ForwardObjectTests.setup_fixture
    emit = fixture.ForwardObjectTests.emit
    python_outputs = fixture.ForwardObjectTests.python_outputs

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        self.text = fixture.SOURCE.replace('\ncontains\nrecursive subroutine initialize',
            '\n'+RECORD+'\ncontains\n'+CODE+'\nrecursive subroutine initialize', 1)
        self.native.write_text(self.text, encoding='ascii')
        self.bridge['owned_types']['record'] = dict(source='native.f90', module='original', type='record',
            create='record_create', destroy='record_destroy', copy_policy='allocatable_value',
            allocation_status=8, component_types=[])
        for action in ('create', 'destroy'):
            self.config['subroutines']['record_'+action] = copy.deepcopy(
                self.config['subroutines']['counter_'+action])
            self.config['subroutines']['record_'+action]['symbol'] = 'example_record_'+action
            self.config['subroutines']['record_'+action]['opaque_handles']['handle'] = dict(
                type='record', release_symbol='example_record_destroy')
        docs = dict(samples='observation matrix', weights='paired complex values', count='column count',
                    destination='live record; preserved on error', status='completion code')
        self.constructor = dict(name='from_values', type='record', destination='destination',
            components=dict(samples=['n', 'm'], weights=['n'], count=[]), completion=dict(method='code'),
            description='Copy a public numeric record.', argument_docs=docs)
        self.bridge['value_constructors'] = [self.constructor]
        self.config['subroutines']['from_values'] = dict(symbol='example_from_values',
            dimensions=[dict(name=d, minimum=0) for d in ('n', 'm')],
            shapes=dict(samples=['n', 'm'], weights=['n']), status_argument='status', invalid_status=9,
            shape_contract=True, recursive_adapter=True, description=self.constructor['description'],
            argument_docs=docs, opaque_handles=dict(destination=dict(type='record',
            release_symbol='example_record_destroy')))
        self.config['argument_docs'].update(n='row count', m='column count', p='getter row capacity',
                                          q='getter column capacity')
        self.bridge['properties'] = []
        for component, dimensions in (('count', []), ('samples', ['p', 'q']), ('weights', ['p'])):
            name = 'get_'+component
            sizes = ['used_'+str(i) for i in range(len(dimensions))]
            docs = dict(state='live record', values='copied field', status='call status',
                        **{s:'required extent' for s in sizes})
            self.bridge['properties'].append(dict(name=name, type='record', component=component,
                argument='state', output='values', shape=dimensions, sizes=sizes,
                allow_unallocated=bool(dimensions), description='Read a copied numeric field.', argument_docs=docs))
            policy = dict(symbol='example_'+name, dimensions=[dict(name=d, minimum=0) for d in dimensions],
                shapes=dict(values=dimensions) if dimensions else {}, status_argument='status',
                invalid_status=9, shape_contract=True, recursive_adapter=True, description='Read a numeric field.',
                argument_docs=docs, opaque_handles=dict(state=dict(type='record', release_symbol='example_record_destroy')))
            if not dimensions: policy['scalar_only'] = True
            else: self.policy['array_groups']['optional']['output_dimensions'][name] = {d:0 for d in dimensions}
            self.config['subroutines'][name] = policy
        self.emit()

    def test_policy_and_component_rejections(self):
        self.assertEqual(self.emit(), self.emit())
        baseline = copy.deepcopy(self.bridge)
        for mutation in (dict(components={}), dict(components=dict(samples=['n'], weights=['n'], count=[])),
                         dict(components=dict(samples=['n', 'm'], count=[])), dict(type='missing'),
                         dict(destination='count'), dict(completion=dict(method='absent'))):
            self.bridge = copy.deepcopy(baseline)
            self.bridge['value_constructors'][0].update(mutation)
            with self.assertRaises(ValueError): self.emit()
        self.bridge = baseline
        for text in (self.text.replace('type,public :: record', 'type,public :: record\nprivate'),
                     self.text.replace('integer :: count=0', 'integer,private :: count=0'),
                     self.text.replace('weights(:)', 'weights(2)'),
                     self.text.replace('integer :: count=0', 'integer :: count=0\ninteger :: unreviewed=0')):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError): self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.bridge = copy.deepcopy(baseline)
        self.bridge['entries'] = []; self.bridge.pop('properties')
        self.bridge['owned_types'] = {'record': self.bridge['owned_types']['record']}
        self.emit()  # Constructors alone are a valid forwarding consumer.
        self.bridge = baseline
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs(); outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True); path.write_text(text, encoding='ascii')
        script = '''import sys,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
api=_generated.Optional(C.CDLL(sys.argv[2]))
def work(i):
 h=api.record_create().outputs['handle']
 try:
  for n,m in ((0,0),(0,2),(2,0),(3,2)):
   a=np.arange(n*m,dtype=float).reshape(n,m)+i
   w=(np.arange(n)+1j*i).astype('>c16')
   assert api.from_values(a.astype('>f8'),w,m,destination=h).status==0
   assert api.get_count(h).outputs['values']==m
   np.testing.assert_array_equal(api.get_samples(h,p=n,q=m).outputs['values'],a)
   np.testing.assert_array_equal(api.get_weights(h,p=n).outputs['values'],w)
  assert api.from_values([[99]], [3j], 2, destination=h).status==6
  assert api.get_count(h).outputs['values']==2
  np.testing.assert_array_equal(api.get_samples(h,p=3,q=2).outputs['values'],a)
 finally:h.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
'''
        (self.root/'check-record.py').write_text(script, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            args = re.findall(r'\barg_(\w+)\b', re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1])
            values = dict(handle='&h', destination='h', state='h', n='2', m='2', samples='samples',
                          weights='weights', count='2', status='&status', values='&count')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in args)+');'
        client = '\n'.join(['#include "adapter.h"', 'int main(void){',
            'void*h=0;int status,count;double samples[4]={1,2,3,4},weights[4]={1,2,3,4};',
            call('record_create'), 'if(status)return 1;', call('from_values'), 'if(status)return 2;',
            call('from_values', count='3'), 'if(status!=6)return 3;', call('get_count'),
            'if(status||count!=2)return 4;', call('from_values', n='-1'), 'if(status!=9)return 5;',
            call('record_destroy'), 'return status;}'])+'\n'
        (self.root/'record-client.c').write_text(client, encoding='ascii')
        (self.root/'record-native.f90').write_text('''program check_record
 use iso_c_binding,only:c_ptr,c_double
 use example_optional,only:record_create,from_values,get_count,record_destroy
 implicit none
 type(c_ptr)::h
 integer::status,count
 call record_create(h,status)
 if(status/=0)error stop 1
 call from_values(reshape([1d0,2d0],[2,1]),[cmplx(1,0,c_double)],1,h,status)
 if(status/=9)error stop 2
 call from_values(reshape([1d0,2d0],[2,1]),[cmplx(1,0,c_double),cmplx(2,0,c_double)],1,h,status)
 if(status/=0)error stop 3
 call from_values(reshape([1d0,2d0],[2,1]),[cmplx(1,0,c_double)],2,h,status)
 if(status/=9)error stop 4
 call get_count(h,count,status)
 if(status/=0.or.count/=1)error stop 5
 call record_destroy(h,status)
 if(status/=0)error stop 6
end program
''', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label; folder.mkdir()
            library = folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90', '-o', library], folder)
            exe = folder/'record-native.exe'
            run(['gfortran', *flags, '-I', folder, self.root/'record-native.f90', library, '-o', exe], folder)
            run([exe], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', self.root, self.root/'record-client.c', library, '-o', exe], folder)
                    run([exe], folder)
            run(['python', self.root/'check-record.py', self.root/'python', library], folder)


if __name__ == '__main__': unittest.main()
