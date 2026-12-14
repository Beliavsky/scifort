# SPDX-License-Identifier: MIT
"""Snapshot owned record arrays beside runtime-rank numerical inputs."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_rank_functions as fixture
from test_generator import run


class OwnedArrayRankTests(unittest.TestCase):
    setup_fixture = fixture.RankFunctionTests.setup_fixture
    emit = fixture.RankFunctionTests.emit
    python_outputs = fixture.RankFunctionTests.python_outputs

    def setUp(self):
        fixture.RankFunctionTests.setUp(self)
        for name in ('build_nd', 'map_nd'):
            self.text = self.text.replace('function '+name+'(data,',
                                          'function '+name+'(data,items,')
        self.text = self.text.replace('real(c_double),intent(in)::data(..)',
            'type(counter),intent(in)::items(:) !! copied immutable values\n'
            ' integer::i\n real(c_double),intent(in)::data(..)')
        self.text = self.text.replace('out%position=int(total)',
            'out%position=int(total)+sum([(items(i)%position,i=1,size(items))])')
        self.text = self.text.replace('values=2*flat',
            'values=2*flat+sum([(items(i)%position,i=1,size(items))])')
        self.text = self.text.replace('implicit none', 'implicit none\npublic :: sum_nd', 1)
        extra = '''
recursive subroutine sum_nd(data,items,total,status)
 real(c_double),intent(in)::data(..) !! rank-selected numeric input
 type(counter),intent(in)::items(:) !! immutable copied values
 real(c_double),intent(out)::total !! combined sum
 integer,intent(out)::status !! completion status
 integer::i
 status=0
 select rank(data)
'''+''.join(' rank('+str(r)+')\n total=sum(data)\n' for r in range(1,16))+'''
 rank default
  status=5
  return
 end select
 total=total+sum([(items(i)%position,i=1,size(items))])
end subroutine
'''
        self.text = self.text.rsplit('end module', 1)[0]+extra+'end module\n'
        self.native.write_text(self.text, encoding='ascii')
        for entry in self.bridge['entries'][-2:]:
            name = entry['name']
            entry['owned_array_arguments'] = dict(items=dict(type='counter', access='snapshot'))
            entry['shapes']['items'] = ['ni']
            entry['argument_docs']['items'] = 'immutable borrowed values; copied before native execution'
            policy = self.config['subroutines'][name]
            policy['shapes']['items'] = ['ni']
            policy['dimensions'].append(dict(name='ni', minimum=0))
            policy['argument_docs']['items'] = entry['argument_docs']['items']
            policy['borrowed_handle_arrays'] = dict(items=dict(type='counter',
                                                    release_symbol='example_counter_destroy'))
        self.config['argument_docs']['ni'] = 'borrowed handle count'
        docs = dict(data='column-major flat numeric input', data_shape='native extents',
                    items='copied immutable values', total='combined sum', status='completion status')
        shapes = dict(data=['n'], data_shape=['nd'], items=['ni'])
        self.bridge['entries'].append(dict(name='sum_nd', target='sum_nd',
            description='Combine rank-selected input with immutable values.', shapes=shapes,
            argument_docs=docs, rank_dispatch=dict(arrays=dict(data='data_shape'),
            minimum_rank=1, maximum_rank=15),
            owned_array_arguments=dict(items=dict(type='counter', access='snapshot'))))
        self.config['subroutines']['sum_nd'] = dict(symbol='example_sum_nd',
            dimensions=[dict(name=n, minimum=0) for n in ('n','nd','ni')], shapes=shapes,
            argument_docs=docs, status_argument='status', invalid_status=9,
            shape_contract=True, recursive_adapter=True,
            description='Combine rank-selected input with immutable values.',
            native_array_attributes=dict(data=['contiguous','target']),
            borrowed_handle_arrays=dict(items=dict(type='counter',
                                                   release_symbol='example_counter_destroy')))
        self.emit()

    def test_identity_and_dispatch_reviews_remain_enforced(self):
        baseline = copy.deepcopy(self.bridge)
        for change in (dict(items=dict(type='counter', access='read')),
                       dict(items=dict(type='missing', access='snapshot')),
                       dict(data=dict(type='counter', access='snapshot'))):
            self.bridge = copy.deepcopy(baseline)
            self.bridge['entries'][-3]['owned_array_arguments'] = change
            with self.assertRaises(ValueError):
                self.emit()
        self.bridge = baseline
        for text in (self.text.replace('::items(:)', '::items(:,:)'),
                     self.text.replace('type(counter),intent(in)::items',
                                       'type(payload),intent(in)::items'),
                     self.text.replace('type(counter),intent(in)::items',
                                       'type(counter),intent(in),optional::items'),
                     self.text.replace('type(counter),intent(in)::items',
                                       'type(counter),pointer,intent(in)::items')):
            self.native.write_text(text, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(self.text, encoding='ascii')
        self.assertEqual(self.emit(), self.emit())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        (self.root/'check-owned-ranks.py').write_text(PYTHON, encoding='ascii')
        header = (self.root/'adapter.h').read_text()

        def call(name, **changes):
            parameters = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', parameters)
            values = dict(handle='&h', state='h', destination='out', start='3', data='data',
                data_shape='shape', items='items', ni='2', n='2', nd='2', mode='0',
                has_offset='1', offset='4', status='&status', position='&position',
                checksum='&checksum', total='&checksum', ns='2', nv='2', result_shape='returned', values='values',
                used_shape='&used_shape', used_values='&used_values')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'

        lines = ['#include "adapter.h"', 'int main(void){',
            'void *h=0,*out=0,*items[2];',
            'int status,position,used_shape,used_values,shape[2]={2,1},returned[2];',
            'double checksum,data[2]={2,3},values[2];', call('counter_create'),
            call('counter_create', handle='&out'), call('initialize'),
            'items[0]=h;items[1]=h;', call('build_nd'), 'if(status)return 1;',
            call('query', state='out'), 'if(status||position!=15)return 2;',
            call('build_nd', destination='h'), 'if(status!=9)return 3;',
            call('query'), 'if(status||position!=3)return 4;',
            call('map_nd'), 'if(status||used_shape!=2||used_values!=2||values[1]!=12)return 5;',
            call('map_nd', ns='1'), 'if(status!=9||used_shape!=2||used_values!=2)return 6;',
            call('sum_nd'), 'if(status||checksum!=11)return 11;',
            'items[1]=0;', call('build_nd'), 'if(status!=9)return 7;',
            'items[1]=h;', call('build_nd', ni='0'), 'if(status)return 8;',
            call('query', state='out'), 'if(status||position!=9)return 9;',
            'shape[0]=-2;', call('build_nd'), 'if(status!=9)return 10;',
            call('counter_destroy'), call('counter_destroy', handle='&out'), 'return 0;}']
        client = self.root/'owned-ranks.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90',
                 '-o', library], folder)
            run(['python', self.root/'check-owned-ranks.py', self.root/'python', library], folder)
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
 a=api.counter_create().outputs['handle'];out=api.counter_create().outputs['handle']
 foreign=api.other_create().outputs['handle']
 try:
  assert api.initialize(a,k+3).status==0
  for rank in range(1,16):
   shape=[2]+[1]*(rank-1)
   r=api.sum_nd(data=[2,3],items=[a,a],data_shape=shape)
   assert r.status==0 and r.outputs['total']==5+2*(k+3)
   r=api.sum_nd(data=[],items=[a],data_shape=[0]*rank)
   assert r.status==0 and r.outputs['total']==k+3
   assert api.build_nd(data=[2,3],items=[a,a],mode=0,data_shape=shape,destination=out,offset=4).status==0
   assert api.query(out).outputs['position']==9+2*(k+3)
   assert api.build_nd(data=[2,3],items=[a,a],mode=0,data_shape=shape,destination=a).status==9
   assert api.query(a).outputs['position']==k+3
   result=api.map_nd(data=[2,3],items=[a,a],mode=0,data_shape=shape,ns=rank,nv=2)
   assert result.status==0
   np.testing.assert_array_equal(result.outputs['values'],[4+2*(k+3),6+2*(k+3)])
   np.testing.assert_array_equal(result.outputs['result_shape'],shape)
   assert api.map_nd(data=[2,3],items=[a],mode=0,data_shape=shape,ns=rank-1,nv=2).status==9
   assert api.build_nd(data=[2,3],items=[],mode=0,data_shape=shape,destination=out).status==0
   assert api.query(out).outputs['position']==5
   assert api.build_nd(data=[2,3],items=[a],mode=1,data_shape=shape,destination=out).status==5
   assert api.query(out).outputs['position']==5
  for shape in ([],[1]*16,[-2],[3],[2**30,2**30]):
   assert api.build_nd(data=[2,3],items=[a],mode=0,data_shape=np.asarray(shape,dtype=np.intc),destination=out).status==9
  for handles in ([foreign],[None]):
   try:api.build_nd(data=[2,3],items=handles,mode=0,data_shape=[2],destination=out)
   except (TypeError,ValueError):pass
   else:raise AssertionError('invalid handle accepted')
  a.close()
  try:api.build_nd(data=[2,3],items=[a],mode=0,data_shape=[2],destination=out)
  except ValueError:pass
  else:raise AssertionError('closed handle accepted')
 finally:a.close();out.close();foreign.close()
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
'''
