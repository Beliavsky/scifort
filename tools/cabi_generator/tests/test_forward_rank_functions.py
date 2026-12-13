# SPDX-License-Identifier: MIT
"""Stable flat-buffer dispatch into owned and allocated native function results."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_results as fixture
from test_generator import run

CASES_SUM = '\n'.join('rank('+str(r)+')\n total=sum(data)' for r in range(1,16))
CASES_FLAT = '\n'.join('rank('+str(r)+')\n flat=reshape(data,[size(data)])\n dims=shape(data)' for r in range(1,16))
EXTRA = '''
recursive function build_nd(data,offset,mode,status) result(out)
 real(c_double),intent(in)::data(..) !! native rank-one through fifteen input
 real(c_double),intent(in),optional::offset !! optional offset
 integer,intent(in)::mode !! failure selector
 integer,intent(out)::status !! native completion
 type(counter)::out
 real(c_double)::total
 out%result_status=7
 status=5
 select rank(data)
'''+CASES_SUM+'''
 rank default
  return
 end select
 out%position=int(total)
 if(present(offset))out%position=out%position+int(offset)
 out%storage%data=[real(out%position,c_double)]
 if(mode==1)return
 out%result_status=0
 if(mode==2)out%result_status=7
 status=0
end function
recursive function map_nd(data,result_shape,mode,status) result(values)
 real(c_double),intent(in)::data(..) !! arbitrary-rank input
 integer,allocatable,intent(out),optional::result_shape(:) !! input extents
 integer,intent(in)::mode !! failure selector
 integer,intent(out)::status !! native completion
 real(c_double),allocatable::values(:),flat(:)
 integer,allocatable::dims(:)
 allocate(values(0))
 status=5
 select rank(data)
'''+CASES_FLAT+'''
 rank default
  return
 end select
 if(mode==1)return
 values=2*flat
 if(present(result_shape))result_shape=dims
 status=0
end function
'''


class RankFunctionTests(unittest.TestCase):
    setup_fixture = fixture.OwnedResultTests.setup_fixture
    emit = fixture.OwnedResultTests.emit
    python_outputs = fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,build_nd,map_nd')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        for name in ('build_nd','map_nd'):
            shapes=dict(data=['n'],data_shape=['nd'])
            docs=dict(data='flat column-major values',data_shape='native input shape',
                      mode='failure selector',status='completion status')
            entry=dict(name=name,target=name,description='Dispatch a native function by input rank.',
                shapes=shapes,argument_docs=docs,
                rank_dispatch=dict(arrays=dict(data='data_shape'),minimum_rank=1,maximum_rank=15))
            policy=dict(symbol='example_'+name,dimensions=[],shapes=shapes,status_argument='status',invalid_status=9,
                shape_contract=True,recursive_adapter=True,description=entry['description'],argument_docs={},
                native_array_attributes=dict(data=['contiguous','target']))
            group=self.policy['array_groups']['optional']
            if name=='build_nd':
                docs.update(offset='optional offset',destination='owned result slot')
                entry['owned_result']=dict(argument='destination',type='counter',completion=dict(method='code'))
                policy.update(optional_scalars=dict(offset='has_offset'),opaque_handles=dict(
                    destination=dict(type='counter',release_symbol='example_counter_destroy')))
            else:
                shapes.update(result_shape=['ns'],values=['nv'])
                docs.update(result_shape='native result dimensions',values='doubled flat values',
                            used_shape='returned rank',used_values='returned length')
                entry.update(result_argument='values',result_capacity=dict(sizes=['used_values'],allow_unallocated=False),
                    output_capacity=dict(result_shape=dict(sizes=['used_shape'],allow_unallocated=False)))
                group['output_dimensions'][name]=dict(ns=0,nv=0)
            policy['argument_docs']=dict(docs)
            if name=='build_nd':policy['argument_docs']['has_offset']='offset presence'
            policy['dimensions']=[dict(name=d,minimum=0) for dims in shapes.values() for d in dims]
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
        self.config['argument_docs'].update(n='input count',nd='input rank',ns='shape capacity',nv='value capacity')
        self.emit()

    def test_function_dispatch_policy_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        for key,value in [('rank_offsets',dict(data=0)),('independent_arrays',{}),('fixed_ranks',dict(data=1))]:
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-2]['rank_dispatch'][key]=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script=fixture.PYTHON+'''
h=api.counter_create().outputs['handle']
try:
 for rank in range(1,16):
  shape=[2]+[1]*(rank-1)
  assert api.build_nd(data=[2,3],data_shape=shape,mode=0,destination=h,offset=4).status==0
  assert query(h)==(9,9)
  for mode,code in ((1,5),(2,7)):
   assert api.build_nd(data=[8,9],data_shape=shape,mode=mode,destination=h).status==code
   assert query(h)==(9,9)
  result=api.map_nd(data=[2,3],data_shape=shape,mode=0,ns=rank,nv=2)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['values'],[4,6])
  np.testing.assert_array_equal(result.outputs['result_shape'],shape)
  assert api.map_nd(data=[2,3],data_shape=shape,mode=0,ns=rank-1,nv=2).status==9
  assert api.map_nd(data=[2,3],data_shape=shape,mode=1,ns=rank,nv=2).status==5
 for shape in ([],[1]*16,[-2],[3],[2**30,2**30]):
  shape=np.asarray(shape,dtype=np.intc)
  assert api.build_nd(data=[2,3],data_shape=shape,mode=0,destination=h).status==9
 assert query(h)==(9,9)
finally:h.close()
'''
        (self.root/'check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            params=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&h',destination='h',state='h',data='data',data_shape='shape',n='2',nd='2',
                mode='0',has_offset='1',offset='4',status='&status',position='&position',checksum='&checksum',
                ns='2',nv='2',result_shape='returned',values='values',used_shape='&used_shape',used_values='&used_values')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=self.root/'client.c'
        client.write_text('\n'.join(['#include "adapter.h"','int main(void){','void *h=0;',
            'int status,position,used_shape,used_values,shape[2]={2,1},returned[2];double data[2]={2,3},values[2],checksum;',
            call('counter_create'),call('build_nd'),'if(status)return 1;',call('query'),
            'if(status||position!=9)return 2;',call('map_nd'),
            'if(status||used_shape!=2||used_values!=2||values[1]!=6||returned[0]!=2)return 3;',
            call('map_nd',ns='1'),'if(status!=9)return 4;',call('counter_destroy'),'return 0;}'])+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     client,library,'-o',executable],folder);run([executable],folder)
