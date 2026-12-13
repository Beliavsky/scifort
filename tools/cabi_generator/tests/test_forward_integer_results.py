# SPDX-License-Identifier: MIT
"""Exact-width forwarding through scalar functions and allocated capacities."""
import copy
import os
import re
import shutil
import unittest
import forward_bridges
import generate
import test_forward_result_capacity as fixture
from test_generator import run


class ForwardIntegerResultTests(unittest.TestCase):
    setup_fixture=fixture.ForwardResultCapacityTests.setup_fixture
    python_outputs=fixture.ForwardResultCapacityTests.python_outputs
    emit=fixture.ForwardResultCapacityTests.emit

    def setUp(self):
        fixture.ForwardResultCapacityTests.setUp(self)
        self.bridge['entries']=[]
        self.config['subroutines']={}
        self.config['argument_docs']={}
        dimensions={}
        lines=['module original','use iso_fortran_env,only:int32,int64',
               'implicit none','private']
        bodies=[];names=[]
        for bits in (32,64):
            kind='int'+str(bits)
            rule=dict(module='iso_fortran_env',kind=kind,bits=bits)
            for style in ('prefix','declared'):
                name=style+str(bits);names.append(name)
                prefix='integer('+kind+') ' if style=='prefix' else ''
                bodies+=['recursive '+prefix+'function '+name+'(x,status) result(y)',
                         'integer('+kind+'),intent(in)::x','integer,intent(out)::status']
                if not prefix:bodies+=['integer('+kind+')::y']
                bodies+=['y=x','status=0','end function']
                docs=dict(x='exact signed input',y='exact signed result',status='completion')
                entry=dict(name=name,target=name,description='Forward an exact integer result.',
                    shapes={},argument_docs=docs,result_argument='y',
                    result_integer_kind=rule,integer_kinds=dict(x=rule))
                self.bridge['entries'].append(entry)
                self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[],
                    shapes={},scalar_only=True,shape_contract=True,status_argument='status',
                    invalid_status=9,recursive_adapter=True,
                    description=entry['description'],argument_docs=docs,
                    integer_kinds=dict(x=rule,y=rule))
            for rank in (1,2,15):
                name='array'+str(bits)+'r'+str(rank);names.append(name)
                shape=','.join(':' for _ in range(rank))
                extent=','.join(['n']+['1']*(rank-1))
                empty=','.join('0' for _ in range(rank))
                first=','.join('1' for _ in range(rank))
                bodies+=['recursive function '+name+'(n,status) result(y)',
                    'integer,intent(in)::n','integer,intent(out)::status',
                    'integer('+kind+'),allocatable::y('+shape+')',
                    'allocate(y('+empty+'))','status=5','if(n<0)return','deallocate(y)',
                    'allocate(y('+extent+'))','y=huge(0_'+kind+')',
                    'if(n>0)y('+first+')=-huge(0_'+kind+')-1_'+kind,'status=0','end function']
                dims=['cap'+str(i) for i in range(1,rank+1)]
                sizes=['used'+str(i) for i in range(1,rank+1)]
                docs=dict(n='result leading extent',y='exact integer values',status='completion')
                docs.update({n:'required result extent' for n in sizes})
                entry=dict(name=name,target=name,description='Return an exact integer array.',
                    shapes=dict(y=dims),argument_docs=docs,result_argument='y',
                    result_capacity=dict(sizes=sizes,allow_unallocated=False),result_integer_kind=rule)
                self.bridge['entries'].append(entry)
                self.config['subroutines'][name]=dict(symbol='example_'+name,
                    dimensions=[dict(name=d,minimum=0) for d in dims],shapes=entry['shapes'],
                    status_argument='status',invalid_status=9,shape_contract=True,
                    recursive_adapter=True,description=entry['description'],argument_docs=docs,
                    integer_kinds=dict(y=rule))
                self.config['argument_docs'].update({d:'result capacity extent' for d in dims})
                dimensions[name]={d:0 for d in dims}
        names.append('copy_array')
        bodies+=['recursive subroutine copy_array(x,y,status,unused)',
            'integer(int64),intent(in)::x(:,:)',
            'integer(int64),allocatable,intent(out)::y(:,:)',
            'integer(int64),allocatable,intent(out),optional::unused(:)',
            'integer,intent(out)::status','y=x','status=0',
            'if(present(unused))status=7','end subroutine']
        rule=dict(module='iso_fortran_env',kind='int64',bits=64)
        docs=dict(x='exact signed input matrix',y='copied exact signed matrix',
                  used1='required rows',used2='required columns',status='completion')
        shapes=dict(x=['n','m'],y=['cap1','cap2'])
        self.bridge['entries'].append(dict(name='copy_array',target='copy_array',
            description='Copy an exact integer matrix.',argument_docs=docs,shapes=shapes,
            integer_kinds=dict(x=rule,y=rule),
            omit_optional=dict(unused='This allocated side result is not requested.'),
            output_capacity=dict(y=dict(sizes=['used1','used2'],allow_unallocated=False))))
        self.config['subroutines']['copy_array']=dict(symbol='example_copy_array',
            dimensions=[dict(name=d,minimum=0) for d in ('n','m','cap1','cap2')],
            shapes=shapes,argument_docs=docs,description='Copy an exact integer matrix.',
            status_argument='status',invalid_status=9,recursive_adapter=True,shape_contract=True,
            integer_kinds=dict(x=rule,y=rule))
        self.config['argument_docs'].update(n='input rows',m='input columns')
        dimensions['copy_array']=dict(cap1=0,cap2=0)
        self.policy['array_groups']['optional']['output_dimensions']=dimensions
        self.native.write_text('\n'.join(lines+['public :: '+','.join(names),'contains']+bodies+['end module','']),encoding='ascii')
        self.emit()

    def test_metadata_rejections_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit())
        outputs=generate.generate(self.config,self.root)
        self.assertIn('int64_t * arg_y',outputs[self.root/'adapter.h'])
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},dict(module='iso_fortran_env',kind='int64',bits=16),
                     dict(module='wrong',kind='int32',bits=32),
                     dict(module='iso_fortran_env',kind='int64',bits=64)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['result_integer_kind']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][-1]['result_integer_kind']=dict(module='iso_fortran_env',kind='int64',bits=64)
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][-1]['omit_optional']=dict(y='Required outputs cannot be omitted.')
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_extremes(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        def call(name,**changes):
            symbol='example_'+name
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1])
            args=dict(x='INT64_MIN',y='&value',status='&status',n='2',cap1='3',used1='&used')
            args.update(changes)
            return symbol+'('+','.join(args[p] for p in params)+');'
        client='\n'.join(['#include "adapter.h"','#include <stdint.h>',
            'int main(void){int status,used;int64_t value,buffer[3];',
            call('prefix64'),'if(status||value!=INT64_MIN)return 1;',
            call('array64r1',y='buffer'),
            'if(status||used!=2||buffer[0]!=INT64_MIN||buffer[1]!=INT64_MAX||buffer[2]!=0)return 2;',
            call('array64r1',y='buffer',cap1='1'),
            'if(status!=9||used!=2)return 3;', 'return 0;}'])
        (self.root/'client.c').write_text(client,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)


PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for bits in (32,64):
 dtype=np.dtype('int'+str(bits));lim=np.iinfo(dtype)
 for style in ('prefix','declared'):
  for value in (lim.min,lim.max,0):
   result=getattr(api,style+str(bits))(int(value))
   assert result.status==0 and result.outputs['y']==value
 for rank in (1,2,15):
  method=getattr(api,'array'+str(bits)+'r'+str(rank))
  dims={'cap'+str(i+1):v for i,v in enumerate((3,)+(1,)*(rank-1))}
  result=method(2,**dims);assert result.status==0
  y=result.outputs['y'];assert y.dtype==dtype
  flat=y.ravel(order='F');assert list(flat)==[lim.min,lim.max,0]
  for i in range(rank):assert result.outputs['used'+str(i+1)]==(2 if i==0 else 1)
  dims['cap1']=1;assert method(2,**dims).status==9
  dims['cap1']=0;assert method(0,**dims).status==0
  assert method(-1,**dims).status==5
for x in (np.array([[-2**63,2**63-1],[2**53+1,-1]],dtype=np.int64),
          np.arange(24,dtype=np.int64).reshape(4,6)[::2,::2],
          np.array([[2**53+1,-2**63]],dtype='>i8')):
 result=api.copy_array(x,cap1=x.shape[0],cap2=x.shape[1]);assert result.status==0
 np.testing.assert_array_equal(result.outputs['y'],x)
try:api.prefix64(2**63)
except (OverflowError,ValueError):pass
else:raise AssertionError('wide scalar overflow')
try:api.copy_array(np.array([[2**63]],dtype=np.uint64),cap1=1,cap2=1)
except ValueError:pass
else:raise AssertionError('unsigned narrowing')
'''
