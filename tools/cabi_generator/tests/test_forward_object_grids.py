# SPDX-License-Identifier: MIT
"""Flat borrowed pointer lists reconstruct native arrays in column-major order."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_object_arrays as fixture
from test_generator import run


class ObjectGridTests(unittest.TestCase):
    setup_fixture = fixture.ObjectArrayTests.setup_fixture
    emit = fixture.ObjectArrayTests.emit
    python_outputs = fixture.ObjectArrayTests.python_outputs

    def setUp(self):
        fixture.ObjectArrayTests.setUp(self)
        self.text = self.text.replace('public :: combine_values,collect_values,add_selected',
                                     'public :: combine_values,collect_values,add_selected,grid_values,hyper_values')
        extra = '''
recursive function grid_values(items) result(values)
 type(counter),intent(in)::items(:,:) !! shape (n,m); immutable counters
 real(c_double),allocatable::values(:,:)
 integer::i,j
 allocate(values(size(items,1),size(items,2)))
 do j=1,size(items,2)
  do i=1,size(items,1)
   values(i,j)=real(items(i,j)%position+100*i+10*j,c_double)
  end do
 end do
end function
recursive function hyper_values(items) result(values)
 type(counter),intent(in)::items('''+','.join(':' for _ in range(15))+''') !! rank-fifteen input
 real(c_double),allocatable::values(:)
 values=reshape(real(items%position,c_double),[size(items)])
end function
'''
        self.text = self.text.rsplit('end module', 1)[0]+extra+'end module\n'
        self.native.write_text(self.text, encoding='ascii')
        for name, rank in (('grid_values', 2), ('hyper_values', 15)):
            result_rank = 2 if rank==2 else 1
            shapes = dict(items=['n'], grid_shape=['nd'],
                          values=['nv'+str(i+1) for i in range(result_rank)])
            used = ['used'+str(i+1) for i in range(result_rank)]
            docs = dict(items='flat borrowed counters; column-major order', grid_shape='native dimensions',
                        values='positions by native index', status='completion status',
                        **{n:'returned extent' for n in used})
            entry = dict(name=name, target=name, description='Snapshot multidimensional values.',
                shapes=shapes, argument_docs=docs, result_argument='values',
                result_capacity=dict(sizes=used, allow_unallocated=False),
                owned_array_arguments=dict(items=dict(type='counter', access='snapshot', shape_argument='grid_shape')))
            policy = dict(symbol='example_'+name, dimensions=[dict(name=d, minimum=0)
                for dims in shapes.values() for d in dims], shapes=shapes, status_argument='status',
                invalid_status=9, shape_contract=True, recursive_adapter=True,
                description=entry['description'], argument_docs=dict(docs),
                borrowed_handle_arrays=dict(items=dict(type='counter', release_symbol='example_counter_destroy')))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name] = policy
            self.policy['array_groups']['optional']['output_dimensions'][name] = {
                d:0 for d in shapes['values']}
        self.config['argument_docs'].update(nd='native rank', nv1='first capacity', nv2='second capacity')
        self.emit()

    def test_shape_policy_rejections(self):
        baseline = copy.deepcopy(self.bridge)
        rule = baseline['entries'][-2]['owned_array_arguments']['items']
        for shape in (None, 'items', 'status', 'fb_reserved', 'bad name'):
            self.bridge = copy.deepcopy(baseline)
            modified = self.bridge['entries'][-2]['owned_array_arguments']['items']
            if shape is None:
                modified.pop('shape_argument')
            else:
                modified['shape_argument'] = shape
            with self.assertRaises(ValueError):
                self.emit()
        self.bridge = baseline
        self.assertEqual(rule['shape_argument'], 'grid_shape')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='ascii')
        script = fixture.fixture.PYTHON+'''
a=api.counter_create().outputs['handle'];b=api.counter_create().outputs['handle']
try:
 assert api.make_component([2,3],0,destination=a).status==0
 assert api.make_component([7],0,destination=b).status==0
 result=api.grid_values([a,b,b,a],[2,2],nv1=2,nv2=2)
 assert result.status==0
 np.testing.assert_array_equal(result.outputs['values'],[[115,127],[217,225]])
 for shape in ([1,4],[4,1]):
  result=api.grid_values([a,b,b,a],shape,nv1=shape[0],nv2=shape[1])
  assert result.status==0
 for shape in ([-1,4],[2,3],[2**30,2**30],[2],[2,2,1]):
  assert api.grid_values([a,b,b,a],shape,nv1=2,nv2=2).status==9
 for shape in ([0,2],[2**30,0]):
  result=api.grid_values([],shape,nv1=0,nv2=0)
  assert result.status==9
  if shape==[0,2]:assert result.outputs['used1']==0 and result.outputs['used2']==2
 result=api.hyper_values([a,b],[2]+[1]*14,nv1=2)
 assert result.status==0
 np.testing.assert_array_equal(result.outputs['values'],[5,7])
 assert api.hyper_values([a],[1]*14,nv1=1).status==9
finally:a.close();b.close()
'''
        (self.root/'check.py').write_text(script, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            params = re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            values = dict(handle='&h', state='h', start='5', status='&status', n='4', nd='2',
                          items='items', grid_shape='shape', nv1='2', nv2='2',
                          values='values', used1='&used1', used2='&used2')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client = self.root/'client.c'
        client.write_text('\n'.join(['#include "adapter.h"', 'int main(void){',
            'void *h=0;int status,used1,used2,shape[2]={2,2};double values[4];',
            call('counter_create'),call('initialize'), 'if(status)return 1;',
            'void *items[4]={h,h,h,h};',call('grid_values'),
            'if(status||used1!=2||used2!=2||values[0]!=115||values[2]!=125)return 2;',
            'shape[0]=3;',call('grid_values'), 'if(status!=9)return 3;',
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
