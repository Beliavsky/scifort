# SPDX-License-Identifier: MIT
"""Owned native values, private nested storage and transactional output retries."""
import copy
import os
import re
import shutil
import unittest
from unittest.mock import patch
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate
import audit_parser
import forward_objects

SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public :: counter,initialize,push,query,combine
type :: payload
 private
 real(c_double),allocatable :: data(:)
end type
type :: counter
 private
 type(payload) :: storage
 integer :: position=0
end type
contains
recursive subroutine initialize(state,start,status)
 type(counter),intent(inout)::state !! owned value
 integer,intent(in)::start !! initial position
 integer,intent(out)::status !! call status
 status=1
 if(start<0)return
 state%position=start
 state%storage%data=[real(start,c_double)]
 status=0
end subroutine
recursive subroutine push(state,x,mode,values,times,status)
 type(counter),intent(inout)::state !! mutable value
 real(c_double),intent(in)::x(:) !! input samples
 integer,intent(in)::mode !! completed warning when one; native failure when two
 real(c_double),allocatable,intent(out)::values(:),times(:) !! native results
 integer,intent(out)::status !! call status
 integer::i
 state%storage%data=[-999.0_c_double]
 status=1
 if(mode==2)then
  state%position=999
  return
 end if
 values=x+state%position
 times=[(real(i-1+state%position,c_double),i=1,size(x))]
 state%position=state%position+size(x)
 state%storage%data=[real(state%position,c_double)]
 status=0
 if(mode==1)status=2
end subroutine
recursive subroutine query(state,position,checksum,status)
 type(counter),intent(in)::state !! borrowed read-only value
 integer,intent(out)::position !! current position
 real(c_double),intent(out)::checksum !! nested-storage summary
 integer,intent(out)::status !! call status
 position=state%position
 checksum=0
 if(allocated(state%storage%data))checksum=sum(state%storage%data)
 status=0
end subroutine
recursive subroutine combine(left,right,status)
 type(counter),intent(inout)::left,right !! independently owned mutable values
 integer,intent(out)::status !! call status
 left%position=left%position+1
 right%position=right%position+2
 status=0
end subroutine
end module
'''


class ForwardObjectTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def test_shared_provider_review_reuses_parse_without_stale_validation(self):
        policies=self.bridge['owned_types']
        with patch.object(audit_parser,'parse',wraps=audit_parser.parse) as parser:
            first=forward_objects.prepare(policies,self.bridge,self.root)
        self.assertEqual(parser.call_count,1)
        self.assertEqual(set(first),{'counter','other'})
        self.assertEqual(first,forward_objects.prepare(copy.deepcopy(policies),self.bridge,self.root))
        # A fresh call must inspect changed source, including private storage.
        self.native.write_text(SOURCE.replace('real(c_double),allocatable :: data(:)',
                                              'real(c_double),pointer :: data(:)'),encoding='ascii')
        with self.assertRaisesRegex(ValueError,'pointer'):
            forward_objects.prepare(policies,self.bridge,self.root)

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[],owned_types={})
        self.config['subroutines']={};self.config['argument_docs']={n:'extent' for n in ('n','p','t')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        for label in ('counter','other'):
            create=label+'_create';destroy=label+'_destroy';release='example_'+destroy
            self.bridge['owned_types'][label]=dict(source='native.f90',module='original',type='counter',
                create=create,destroy=destroy,copy_policy='allocatable_value',allocation_status=8,
                component_types=[dict(source='native.f90',module='original',type='payload')])
            for name in (create,destroy):
                self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[],shapes={},
                    status_argument='status',invalid_status=9,shape_contract=True,scalar_only=True,
                    recursive_adapter=True,description='Own a native value.',
                    opaque_handles=dict(handle=dict(type=label,release_symbol=release)),
                    argument_docs=dict(handle='owning object slot',status='call status'))
        cases=[('initialize','initialize',dict(state='transactional'),dict(state='object',start='initial position',status='status'),{}),
               ('push','push',dict(state='transactional'),dict(state='object',x='samples',mode='fixture mode',
                    values='output samples',times='coordinate grid',status='status',used_values='used samples',
                    used_times='used coordinates',native_status='native completion'),dict(x=['n'],values=['p'],times=['t'])),
               ('query','query',dict(state='read'),dict(state='object',position='position',checksum='nested values',status='status'),{}),
               ('other_query','query',dict(state='read'),dict(state='object',position='position',checksum='nested values',status='status'),{}),
               ('combine','combine',dict(left='transactional',right='transactional'),dict(left='first object',right='second object',status='status'),{})]
        for name,target,objects,docs,shapes in cases:
            label='other' if name=='other_query' else 'counter'
            entry=dict(name=name,target=target,description='Forward a reviewed native object.',shapes=shapes,
                argument_docs=docs,owned_arguments={arg:dict(type=label,access=access) for arg,access in objects.items()})
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in
                dict.fromkeys(d for dims in shapes.values() for d in dims)],shapes=shapes,
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=docs,
                opaque_handles={arg:dict(type=label,release_symbol='example_'+label+'_destroy') for arg in objects})
            if not shapes:policy['scalar_only']=True
            if name=='push':
                entry.update(output_capacity={field:dict(sizes=['used_'+field],allow_unallocated=False)
                    for field in ('values','times')},native_status_output=dict(argument='native_status',completed=[0,2]))
                self.policy['array_groups']['optional']['output_dimensions'][name]=dict(p=0,t=0)
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_metadata_rejects_unsafe_copying(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for change in (dict(component_types=[]),dict(copy_policy='pointer'),dict(allocation_status=True),
                       dict(create='query'),dict(type='payload')):
            self.bridge=copy.deepcopy(baseline);self.bridge['owned_types']['counter'].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        finalizer=SOURCE.replace('integer :: position=0\nend type',
            'integer :: position=0\ncontains\nfinal :: finalize_counter\nend type')
        finalizer=finalizer.replace('recursive subroutine initialize',
            'subroutine finalize_counter(state)\ntype(counter),intent(inout)::state\nend subroutine\n'
            'recursive subroutine initialize',1)
        assignment=SOURCE.replace('integer :: position=0\nend type',
            'integer :: position=0\ncontains\nprocedure :: assign_counter\n'
            'generic :: assignment(=) => assign_counter\nend type')
        assignment=assignment.replace('recursive subroutine initialize',
            'subroutine assign_counter(lhs,rhs)\nclass(counter),intent(out)::lhs\n'
            'class(counter),intent(in)::rhs\nend subroutine\nrecursive subroutine initialize',1)
        for text in (SOURCE.replace('real(c_double),allocatable :: data(:)','real(c_double),pointer :: data(:)'),
                     SOURCE.replace('public :: counter,initialize','public :: initialize'),finalizer,assignment,
                     SOURCE.replace('real(c_double),allocatable :: data(:)','real(c_double),allocatable :: data(:)[:]'),
                     SOURCE.replace('real(c_double),allocatable :: data(:)',
                         'procedure(),pointer,nopass :: hook=>null()\nreal(c_double),allocatable :: data(:)')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii')
        for access in ('write','read'):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['owned_arguments']['state']['access']=access
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        lines=['#include "adapter.h"','int main(void){void *handle=NULL;',
            'double x[3]={1,2,3},values[4],times[4],checksum;int status,position,used_values,used_times,native_status;']
        header=(self.root/'adapter.h').read_text()
        def call(name,**overrides):
            symbol='example_'+name;params=re.search(r'void '+symbol+r'\(([^;]+)\);',header).group(1)
            names=re.findall(r'\barg_(\w+)\b',params)
            args=dict(handle='&handle' if name.endswith(('create','destroy')) else 'handle',state='handle',
                start='0',status='&status',position='&position',checksum='&checksum',n='3',p='3',t='3',
                x='x',values='values',times='times',mode='0',used_values='&used_values',used_times='&used_times',native_status='&native_status')
            args.update(overrides);return symbol+'('+','.join(args[n] for n in names)+');'
        lines+=[call('counter_create'),'if(status||!handle)return 1;',call('initialize'),'if(status)return 2;',
            call('push',p='2'),'if(status!=9||used_values!=3||used_times!=3)return 3;',
            call('query'),'if(status||position||checksum!=0)return 4;',call('push'),
            'if(status||native_status||values[0]!=1||values[2]!=3)return 5;',call('query'),
            'if(status||position!=3||checksum!=3)return 6;',call('push',mode='2'),
            'if(status!=1)return 7;',call('query'),'if(status||position!=3||checksum!=3)return 8;',
            call('push',mode='1'),'if(status||native_status!=2)return 9;',call('query'),
            'if(status||position!=6||checksum!=6)return 10;',call('counter_destroy'),
            'if(status||handle)return 11;',call('counter_destroy'),'if(status)return 12;',
            call('query'),'if(status!=9)return 13;','return 0;}']
        (self.root/'client.c').write_text('\n'.join(lines)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON='''import os,sys,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
def query(h):
 r=api.query(h);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
def work(start):
 r=api.counter_create();assert r.status==0
 h=r.outputs['handle']
 try:
  assert api.initialize(h,start).status==0
  before=query(h)
  r=api.push(h,[1,2,3],0,p=2,t=3)
  assert r.status==9 and r.outputs['used_values']==3
  assert query(h)==before
  r=api.push(h,[1,2,3],0,p=3,t=3)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],np.arange(1,4)+start)
  assert query(h)==(start+3,start+3)
  assert api.push(h,[1,2,3],2,p=3,t=3).status==1
  assert query(h)==(start+3,start+3)
  r=api.push(h,[1,2,3],1,p=3,t=3)
  assert r.status==0 and r.outputs['native_status']==2
  assert query(h)==(start+6,start+6)
  assert api.combine(h,h).status==9
  assert query(h)==(start+6,start+6)
  assert api.initialize(h,-1).status==1
  assert query(h)==(start+6,start+6)
  try:api.other_query(h)
  except (TypeError,ValueError):pass
  else:raise AssertionError('wrong handle type')
 finally:h.close()
 try:api.query(h)
 except (RuntimeError,ValueError):pass
 else:raise AssertionError('closed handle')
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))
'''
