# SPDX-License-Identifier: MIT
"""Capacity/used extents for allocated numeric function results."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


class ForwardResultCapacityTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90'
        lines=['module original','use iso_c_binding,only:c_double','implicit none','private']
        names=[cat+str(rank) for cat in ('integer','real','complex') for rank in (1,2)]
        lines+=['public :: '+','.join(names),'contains']
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={}
        output_dimensions={}
        for cat in ('integer','real','complex'):
            for rank in (1,2):
                name=cat+str(rank);typ='integer' if cat=='integer' else cat+'(c_double)'
                shape=':' if rank==1 else ':,:';extent='n' if rank==1 else 'n,2'
                empty='0' if rank==1 else '0,0'
                lines+=['recursive function '+name+'(n,status) result(y)',
                    'integer,intent(in)::n','integer,intent(out)::status',
                    typ+',allocatable::y('+shape+')','integer::i',
                    'allocate(y('+empty+'))','status=5','if(n<0)return','deallocate(y)',
                    'allocate(y('+extent+'))']
                value='[(i,i=1,n)]' if rank==1 else 'reshape([(i,i=1,2*n)],[n,2])'
                lines+=['y='+value+('*(1,1)' if cat=='complex' else ''),'status=0','end function']
                sizes=['used'+str(i+1) for i in range(rank)];dims=['cap'+str(i+1) for i in range(rank)]
                docs=dict(n='native result length',status='completion',y='result capacity')
                docs.update({n:'native result extent' for n in sizes})
                self.bridge['entries'].append(dict(name=name,target=name,
                    description='Return a bounded numeric result.',shapes={'y':dims},argument_docs=docs,
                    result_argument='y',result_capacity=dict(sizes=sizes,allow_unallocated=False)))
                self.config['subroutines'][name]=dict(symbol='example_'+name,
                    dimensions=[dict(name=d,minimum=0) for d in dims],shapes={'y':dims},
                    status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                    description='Return a bounded numeric result.',argument_docs=docs)
                self.config['argument_docs'].update({d:'result capacity extent' for d in dims})
                output_dimensions[name]={d:0 for d in dims}
        self.native.write_text('\n'.join(lines+['end module','']),encoding='ascii')
        self.policy['array_groups']['optional']['output_dimensions']=output_dimensions
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_validation_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit())
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},dict(sizes=['used1'],allow_unallocated=True),
                     dict(sizes=['used1','used2'],allow_unallocated=False),
                     dict(sizes=['n'],allow_unallocated=False),dict(sizes=['fb_x'],allow_unallocated=False)):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['result_capacity']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_checked_optimized_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_integer1\(([^;]+)\);',header)[1])
        values=dict(n='3',used1='&used',cap1='5',y='y',status='&status')
        call='example_integer1('+','.join(values[n] for n in params)+');'
        values['cap1']='2'
        short='example_integer1('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
int main(void){int y[5]={0},used=0,status=0;
'''+call+'''
if(status || used!=3 || y[0]!=1 || y[2]!=3 || y[4]!=0) return 1;
'''+short+'''
if(status!=9 || used!=3 || y[0]!=0 || y[1]!=0) return 2;
return 0;}
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface','-shared',
                 '-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)


PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for cat in ('integer','real','complex'):
 for rank in (1,2):
  method=getattr(api,cat+str(rank))
  for n in (0,1,5):
   for cap in (n,n+3):
    opts={'cap1':cap}
    if rank==2:opts['cap2']=4
    r=method(n,**opts)
    assert r.status==0,r
    assert r.outputs['used1']==n
    shape=(n,) if rank==1 else (n,2)
    expected=np.arange(1,np.prod(shape)+1).reshape(shape,order='F')
    if cat=='complex':expected=expected*(1+1j)
    actual=r.outputs['y'][:n] if rank==1 else r.outputs['y'][:n,:2]
    np.testing.assert_array_equal(actual,expected)
    if rank==2:assert r.outputs['used2']==2
  opts={'cap1':2}
  if rank==2:opts['cap2']=1
  r=method(5,**opts)
  assert r.status==9 and r.outputs['used1']==5,r
  if rank==2:assert r.outputs['used2']==2
  if cat=='complex':assert np.all(np.isnan(r.outputs['y']))
  else:np.testing.assert_array_equal(r.outputs['y'],0)
  r=method(-1,**opts)
  assert r.status==5 and r.outputs['used1']==0,r
  if cat=='complex':assert np.all(np.isnan(r.outputs['y']))
  else:np.testing.assert_array_equal(r.outputs['y'],0)
'''


if __name__=='__main__':unittest.main()
