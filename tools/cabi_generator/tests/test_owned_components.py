# SPDX-License-Identifier: MIT
"""Persistent allocated array components use owned transactions, never C descriptors."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import generate

EXTRA = '''
recursive subroutine accumulate(history,x,mode,values,status)
 !! n = size(x), n >= 0. An allocated history may have any extents on entry.
 real(c_double),allocatable,intent(inout),optional::history(:,:) !! persistent array, updated to shape (n,2)
 real(c_double),intent(in)::x(:) !! unrestricted sample vector
 integer,intent(in)::mode !! native completion code to return
 real(c_double),allocatable,intent(out)::values(:) !! shape (n); shifted samples
 integer,intent(out)::status !! completion after changing history
 real(c_double)::before
 before=0.0_c_double
 if(present(history))then
  if(allocated(history))before=sum(history)
  history=spread(x+before,dim=2,ncopies=2)
 else
  before=-1.0_c_double
 end if
 values=x+before
 status=mode
end subroutine
recursive subroutine accumulate_required(history,x,mode,values,status)
 real(c_double),allocatable,intent(inout)::history(:,:) !! persistent array of any entry extents
 real(c_double),intent(in)::x(:) !! unrestricted sample vector
 integer,intent(in)::mode !! completion code
 real(c_double),allocatable,intent(out)::values(:) !! shape (size(x)); shifted samples
 integer,intent(out)::status !! native completion
 call accumulate(history,x,mode,values,status)
end subroutine
recursive subroutine history_total(history,total,status)
 real(c_double),allocatable,intent(in),optional::history(:,:) !! any extents, or unallocated
 real(c_double),intent(out)::total !! sum, zero if unallocated, -1 if absent
 integer,intent(out)::status !! zero on success
 total=-1.0_c_double
 if(present(history))then
  total=0.0_c_double
  if(allocated(history))total=sum(history)
 end if
 status=0
end subroutine
'''


class OwnedComponentTests(unittest.TestCase):
    setup_fixture = fixture.ForwardObjectTests.setup_fixture
    python_outputs = fixture.ForwardObjectTests.python_outputs
    emit = fixture.ForwardObjectTests.emit

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        self.text = fixture.SOURCE.replace('public :: counter,initialize,push,query,combine',
            'public :: counter,initialize,push,query,combine,accumulate,accumulate_required,history_total')
        self.text = self.text.replace(' integer :: position=0',
            ' real(c_double),allocatable,public :: history(:,:)\n integer :: position=0')
        self.text = self.text.rsplit('end module', 1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text, encoding='ascii')
        self.entries = {}
        for name, target, access in [('accumulate', 'accumulate', 'transactional'),
                                     ('accumulate_required', 'accumulate_required', 'transactional'),
                                     ('accumulate_default', 'accumulate', None),
                                     ('history_total', 'history_total', 'read'),
                                     ('history_snapshot', 'history_total', 'snapshot')]:
            shapes = {} if target == 'history_total' else dict(x=['n'], values=['p'])
            docs = dict(status='call status')
            if target != 'history_total':
                docs.update(x='samples', mode='completion code', values='shifted samples',
                            used='required sample count', native_status='exact native completion')
            else:
                docs['total'] = 'sum; zero for an unallocated present field'
            entry = dict(name=name, target=target, shapes=shapes, argument_docs=docs,
                         description='Use an owned allocated component as a native array.')
            if access:
                docs['history'] = 'live counter owner with public allocated history'
                entry['owned_arguments'] = dict(history=dict(type='counter', access=access,
                    component='history'))
                if target != 'accumulate_required':
                    entry['owned_arguments']['history']['promote_optional'] = True
            else:
                entry['omit_optional'] = dict(history=dict(type='counter', component='history',
                    reason='This variant selects absent native history.'))
            if target != 'history_total':
                entry['output_capacity'] = dict(values=dict(sizes=['used'], allow_unallocated=False))
                entry['native_status_output'] = dict(argument='native_status', completed='nonnegative')
                self.policy['array_groups']['optional']['output_dimensions'][name] = dict(p=0)
            policy = dict(symbol='example_'+name, dimensions=[dict(name=d, minimum=0)
                for d in dict.fromkeys(d for s in shapes.values() for d in s)], shapes=shapes,
                status_argument='status', invalid_status=9, recursive_adapter=True,
                shape_contract=True, description=entry['description'], argument_docs=docs)
            if access:
                policy['opaque_handles'] = dict(history=dict(type='counter', release_symbol='example_counter_destroy'))
            if not shapes:
                policy['scalar_only'] = True
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name] = policy
            self.entries[name] = entry
        self.emit()

    def test_source_review_and_reproducibility(self):
        first = self.emit()
        self.assertEqual(first, self.emit())
        text = self.source.read_text()
        self.assertIn('history=fb_work_history%history', text)
        self.assertIn('history=fb_object_history%value%history', text)
        self.assertIn('call move_alloc(fb_work_history,fb_object_history%value)', text)
        baseline = copy.deepcopy(self.bridge)
        for change in (dict(component='storage'), dict(component='missing'), dict(component=None),
                       dict(component='storage%data'), dict(access='read'), dict(access='output'),
                       dict(promote_optional=False)):
            self.bridge = copy.deepcopy(baseline)
            entry = next(e for e in self.bridge['entries'] if e['name'] == 'accumulate')
            entry['owned_arguments']['history'].update(change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.emit()
        self.bridge = baseline
        for old, new in [('allocatable,public :: history(:,:)', 'allocatable :: history(:,:)'),
                         ('allocatable,public :: history(:,:)', 'allocatable,public :: history(:)'),
                         ('allocatable,public :: history(:,:)', 'public :: history(2,2)'),
                         ('real(c_double),allocatable,public :: history(:,:)',
                          'integer,allocatable,public :: history(:,:)'),
                         ('allocatable,intent(inout),optional::history', 'pointer,intent(inout),optional::history')]:
            self.native.write_text(self.text.replace(old, new), encoding='ascii')
            with self.subTest(new=new), self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.emit()
        bad_kind = self.text.replace('only:c_double', 'only:c_double,field_kind=>c_float').replace(
            'real(c_double),allocatable,public :: history', 'real(field_kind),allocatable,public :: history')
        local_kind = self.text.replace('recursive subroutine accumulate(history,x,mode,values,status)\n',
            'recursive subroutine accumulate(history,x,mode,values,status)\n integer,parameter::c_double=kind(1.0)\n')
        for text in (bad_kind, local_kind):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        alias = self.text.replace('only:c_double', 'only:c_double,field_kind=>c_double').replace(
            'real(c_double),allocatable,public :: history', 'real(field_kind),allocatable,public :: history')
        extra_sources = []
        if getattr(self, 'cross_provider', False):
            start = alias.index('type :: payload')
            end = alias.index('contains\n', start)
            definitions = alias[start:end].replace(' private\n', '')
            state = self.root/'state.f90'
            state.write_text('module state_types\nuse iso_c_binding,only:c_double,field_kind=>c_double\n'
                'implicit none\nprivate\npublic::payload,counter\n'+definitions+'end module\n', encoding='ascii')
            alias = alias[:start]+alias[end:]
            alias = alias.replace('implicit none', 'use state_types,only:counter,payload\nimplicit none', 1)
            for policy in self.bridge['owned_types'].values():
                policy.update(source='state.f90', module='state_types')
                for component in policy['component_types']:
                    component.update(source='state.f90', module='state_types')
            extra_sources.append(state)
        self.native.write_text(alias, encoding='ascii')
        self.emit()
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        (self.root/'check.py').write_text(PYTHON, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            params = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            args = dict(handle='&h', history='h', state='h', start='5', status='&status',
                n='2', p='2', x='x', mode='17', values='values', used='&used',
                native_status='&native_status', total='&total', position='&position', checksum='&checksum')
            args.update(changes)
            return 'example_'+name+'('+','.join(args[n] for n in names)+');'
        client = ['#include "adapter.h"', 'int main(void){void *h=NULL;',
            'int status,used,native_status,position;double x[2]={1,2},values[2],total,checksum;',
            call('counter_create'), 'if(status||!h)return 1;', call('initialize'),
            call('history_total'), 'if(status||total!=0.0)return 2;',
            call('accumulate'), 'if(status||native_status!=17||values[1]!=2.0)return 3;',
            call('history_total'), 'if(status||total!=6.0)return 4;',
            call('history_snapshot'), 'if(status||total!=6.0)return 13;',
            call('accumulate', mode='-2'), 'if(status!=-2)return 5;',
            call('history_total'), 'if(status||total!=6.0)return 6;',
            call('accumulate', p='1'), 'if(status!=9||used!=2)return 7;',
            call('history_total'), 'if(status||total!=6.0)return 8;',
            call('query'), 'if(status||position!=5||checksum!=5.0)return 9;',
            call('accumulate_default'), 'if(status||values[0]!=0.0||values[1]!=1.0)return 10;',
            call('history_total', history='NULL'), 'if(status!=9)return 11;',
            call('counter_destroy'), 'if(status||h)return 12;', 'return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label; folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', *extra_sources, self.native, self.source,
                 self.root/'adapter.f90', '-o', library], folder)
            run(['python', self.root/'check.py', self.root/'python', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if not shutil.which(compiler):continue
                exe = folder/(compiler+'.exe')
                run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                     '-I', self.root, self.root/'client.c', library, '-o', exe], folder)
                run([exe], folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_cross_module_component_provider(self):
        self.cross_provider = True
        self.test_checked_optimized_c_cpp_python()


PYTHON = '''import ctypes as C,sys,os
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
def work(start):
 h=api.counter_create().outputs['handle']
 def total():
  r=api.history_total(h);assert r.status==0
  return r.outputs['total']
 try:
  assert api.initialize(h,start).status==0
  assert total()==0
  assert api.history_snapshot(h).outputs['total']==0
  r=api.accumulate(h,[1.,2.],17,p=2)
  assert r.status==0 and r.outputs['native_status']==17 and total()==6
  np.testing.assert_array_equal(r.outputs['values'],[1,2])
  for mode,capacity,status in ((-2,2,-2),(17,1,9)):
   r=api.accumulate(h,[1.,2.],mode,p=capacity)
   assert r.status==status and total()==6
  r=api.accumulate(h,[3.],0,p=1)
  assert r.status==0 and total()==18
  np.testing.assert_array_equal(r.outputs['values'],[9])
  r=api.accumulate_default([3.],0,p=1)
  assert r.status==0 and total()==18 and r.outputs['values'][0]==2
  q=api.query(h);assert q.status==0 and q.outputs['position']==start and q.outputs['checksum']==start
  r=api.accumulate(h,np.empty(0),0,p=0)
  assert r.status==0 and r.outputs['values'].size==0 and total()==0
  r=api.accumulate_required(h,[2.,3.],111,p=2)
  assert r.status==0 and r.outputs['native_status']==111 and total()==10
 finally:h.close()
work(5)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
