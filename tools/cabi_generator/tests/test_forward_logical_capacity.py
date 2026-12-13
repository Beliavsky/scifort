# SPDX-License-Identifier: MIT
"""Allocated logical results and joint function-result/side-output capacities."""
import os
import re
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate

SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public::summarize_flags,positive
contains
recursive function summarize_flags(x,mode,flags,status) result(values)
 real(c_double),intent(in)::x(:) !! shape (n); samples
 integer,intent(in)::mode !! one fails, two adds an extra flag
 logical,allocatable,intent(out),optional::flags(:) !! shape (n) or (n+1); signs
 integer,intent(out)::status !! native completion
 real(c_double),allocatable::values(:)
 values=x*2
 status=4
 if(mode==1)return
 if(present(flags))then
  flags=x>0
  if(mode==2)flags=[flags,.true.]
 end if
 status=0
end function
recursive function positive(x,status) result(flags)
 real(c_double),intent(in)::x(:) !! shape (n); samples
 integer,intent(out)::status !! native completion
 logical,allocatable::flags(:)
 flags=x>0
 status=0
end function
end module
'''


class LogicalCapacityTests(unittest.TestCase):
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        fixture.OptionalArrayTests.setUp(self)
        self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']=dict(n='sample count',p='value capacity',q='flag capacity')
        self.policy['array_groups']['optional']['output_dimensions']={}
        for name in ('summarize_flags','positive'):
            shapes=dict(x=['n'],values=['p']);docs=dict(x='samples',values='native result',used='result extent',status='native or capacity status')
            entry=dict(name=name,target=name,description='Copy allocated result and side output.',shapes=shapes,
                argument_docs=docs,result_argument='values',result_capacity=dict(sizes=['used'],allow_unallocated=False))
            logical='values'
            if name=='summarize_flags':
                shapes['flags']=['q'];docs.update(mode='native mode',flags='allocated flags',used_flags='flag extent')
                entry['output_capacity']=dict(flags=dict(sizes=['used_flags'],allow_unallocated=False));logical='flags'
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for dims in shapes.values() for d in dims],
                shapes=shapes,status_argument='status',invalid_status=9,output_error_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=docs,
                logical_outputs={logical:dict(false=-2,true=5,publish_on_error=False)})
            self.policy['array_groups']['optional']['output_dimensions'][name]={d:0 for a,dims in shapes.items() if a!='x' for d in dims}
        for p,t in forward_bridges.artifacts(self.bridge,self.root).items():p.write_text(t,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_joint_results(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(n='3',p='3',q='3',x='x',mode='0',flags='flags',status='&status',used='&used',used_flags='&used_flags',values='values')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        text='\n'.join(['#include "adapter.h"','int main(void){',
            'double x[3]={-1,0,2},values[3]={99,99,99};int flags[3]={77,77,77},status,used,used_flags;',
            call('summarize_flags',mode='2'),'if(status!=9||used!=3||used_flags!=4)return 1;',
            'if(values[0]!=0||flags[0]!=77)return 2;',call('summarize_flags'),
            'if(status||values[0]!=-2||flags[0]!=-2||flags[2]!=5)return 3;',
            call('positive',values='flags'),'if(status||flags[1]!=-2||flags[2]!=5)return 4;','return 0;}'])
        source=self.root/'client.c';source.write_text(text,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,source,library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
for x in ([-1.,0.,2.],[]):
 n=len(x)
 r=api.positive(x,p=n+2);assert r.status==0 and r.outputs['used']==n
 np.testing.assert_array_equal(r.outputs['values'],np.r_[np.asarray(x)>0,[False,False]])
 for mode in (0,2):
  extra=int(mode==2)
  r=api.summarize_flags(x,mode,p=n+2,q=n+extra+1)
  assert r.status==0 and r.outputs['used']==n and r.outputs['used_flags']==n+extra
  np.testing.assert_array_equal(r.outputs['values'],np.r_[2*np.asarray(x),[0,0]])
 r=api.summarize_flags(x,1,p=n,q=n);assert r.status==4 and r.outputs['used']==0 and r.outputs['used_flags']==0
r=api.summarize_flags([-1,0,2],2,p=3,q=3)
assert r.status==9 and r.outputs['used']==3 and r.outputs['used_flags']==4
np.testing.assert_array_equal(r.outputs['values'],[0,0,0])
r=api.summarize_flags([-1,0,2],0,p=2,q=3)
assert r.status==9 and r.outputs['used']==3 and r.outputs['used_flags']==3
'''
