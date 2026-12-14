# SPDX-License-Identifier: MIT
"""Public component getters share existing owners and validate all capacities."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import generate

class PropertyTests(fixture.ForwardObjectTests):
    test_metadata_rejects_unsafe_copying=None
    test_checked_optimized_c_cpp_python=None

    def setUp(self):
        super().setUp()
        text=fixture.SOURCE.replace('integer :: position=0',"""integer,public :: position=0
 real(c_double),public :: scale=3.5_c_double
 complex(c_double),public :: offset=(1.25_c_double,-3.5_c_double)
 logical,public :: enabled=.true.
 character(8),public :: mode='first'
 integer,public :: fixed(2)=[3,4]
 complex(c_double),allocatable,public :: samples(:,:)""")
        text=text.replace(' status=0\nend subroutine\nrecursive subroutine push',""" state%samples=reshape([cmplx(1,-1,c_double),cmplx(2,-2,c_double), &
  cmplx(3,-3,c_double),cmplx(4,-4,c_double)],[2,2])
 if(start==1)state%mode="a'b"
 if(start==2)state%mode='min'
 if(start==3)state%mode='max'
 status=0
end subroutine
recursive subroutine push""")
        self.native.write_text(text,encoding='ascii');self.text=text
        self.bridge['properties']=[]
        for field,rank in (('position',0),('scale',0),('offset',0),('enabled',0),('mode',0),('fixed',1),('samples',2)):
            name='get_'+field;sizes=[field+'_used'+str(i) for i in range(1,rank+1)]
            shape=[field+'_capacity'+str(i) for i in range(1,rank+1)]
            docs=dict(state='live owner',value='component data',status='call status',**{s:'used extent' for s in sizes})
            prop=dict(name=name,type='counter',component=field,argument='state',output='value',shape=shape,
                sizes=sizes,allow_unallocated=field=='samples',description='Read a public native value.',argument_docs=docs)
            if field=='mode':prop['choices']={'first':0,"a'b":1,'min':-(2**31),'max':2**31-1}
            self.bridge['properties'].append(prop)
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in shape],
                shapes=dict(value=shape) if rank else {},status_argument='status',invalid_status=9,
                shape_contract=True,recursive_adapter=True,description=prop['description'],argument_docs=docs,
                opaque_handles=dict(state=dict(type='counter',release_symbol='example_counter_destroy')))
            if not rank:policy['scalar_only']=True
            else:
                self.policy['array_groups']['optional']['output_dimensions'][name]={d:0 for d in shape}
                self.config['argument_docs'].update({d:'caller capacity' for d in shape})
            if field=='enabled':policy['logical_outputs']=dict(value=dict(false=0,true=1))
            self.config['subroutines'][name]=policy
        self.emit()

    def test_component_metadata_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        for mutation in (dict(component='missing'),dict(component='storage'),dict(type='missing'),
                         dict(shape=['extra']),dict(allow_unallocated=True),dict(output='state')):
            self.bridge=copy.deepcopy(baseline);self.bridge['properties'][0].update(mutation)
            with self.assertRaises(ValueError):self.emit()
        for choices in (None,{},dict(first=True),dict(first=1,second=1),{'too long a literal':0}):
            self.bridge=copy.deepcopy(baseline)
            if choices is None:self.bridge['properties'][4].pop('choices')
            else:self.bridge['properties'][4]['choices']=choices
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.native.write_text(self.text.replace('integer,public :: position','integer,private :: position'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries']=[];self.bridge['owned_types'].pop('other')
        self.emit()
        self.assertIn('subroutine get_samples',self.source.read_text())
        self.bridge=baseline;self.emit()

    def test_reject_intrinsic_shadowing_output(self):
        entry=self.bridge['properties'][-1]
        entry['output']='shape'
        entry['argument_docs']['shape']=entry['argument_docs'].pop('value')
        with self.assertRaisesRegex(ValueError,'shadow helper intrinsics'):self.emit()

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_checked_optimized_properties(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script="""import sys,os,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
def work(start):
 h=api.counter_create().outputs['handle']
 try:
  r=api.get_samples(h);assert r.status==0 and r.outputs['samples_used1']==0
  assert api.initialize(h,start).status==0
  assert api.get_position(h).outputs['value']==start
  assert api.get_scale(h).outputs['value']==3.5
  assert api.get_offset(h).outputs['value']==1.25-3.5j
  assert api.get_enabled(h).outputs['value']
  assert api.get_mode(h).outputs['value']=={1:1,2:-(2**31),3:2**31-1}.get(start,0)
  r=api.get_samples(h,samples_capacity1=1,samples_capacity2=2)
  assert r.status==9 and r.outputs['samples_used1']==2 and r.outputs['samples_used2']==2
  r=api.get_samples(h,samples_capacity1=3,samples_capacity2=4);assert r.status==0
  v=r.outputs['value'];np.testing.assert_array_equal(v[:2,:2],[[1-1j,3-3j],[2-2j,4-4j]])
  np.testing.assert_array_equal(v[2:,:],0);np.testing.assert_array_equal(v[:,2:],0)
  assert api.get_fixed(h,fixed_capacity1=1).status==9
  r=api.get_fixed(h,fixed_capacity1=3);assert r.status==0
  np.testing.assert_array_equal(r.outputs['value'],[3,4,0])
 finally:h.close()
work(1)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
"""
        (self.root/'property-check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**extra):
            symbol='example_'+name
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',header).group(1)
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&handle',state='handle',start='2',status='&status',value='&iv',
                samples_capacity1='3',samples_capacity2='4',fixed_capacity1='3',
                samples_used1='&used1',samples_used2='&used2',fixed_used1='&used1')
            values.update(extra)
            return symbol+'('+','.join(values[n] for n in names)+');'
        client=['#include "adapter.h"','int main(void){',
                'void *handle=0;int status=0,iv=0,used1=0,used2=0,fixed[3];double rv=0,values[24],z[2];',
                call('counter_create'),'if(status||!handle)return 1;',call('initialize'),'if(status)return 2;',
                call('get_position'),'if(status||iv!=2)return 3;',call('get_mode'),
                'if(status||iv!=(-2147483647-1))return 4;',call('get_enabled'),'if(status||iv!=1)return 5;',
                call('get_scale',value='&rv'),'if(status||rv!=3.5)return 6;',call('get_fixed',value='fixed'),
                'if(status||used1!=2||fixed[0]!=3||fixed[1]!=4||fixed[2]!=0)return 7;',
                call('get_offset',value='z'),'if(status||z[0]!=1.25||z[1]!=-3.5)return 10;',
                call('get_samples',value='values'),
                'if(status||used1!=2||used2!=2||values[0]!=1||values[1]!=-1||values[6]!=3||values[4]!=0)return 8;',
                call('counter_destroy'),'if(status||handle)return 9;','return 0;','}']
        (self.root/'property-client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'property-check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'-property.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'property-client.c',library,'-o',executable],folder)
                run([executable],folder)
