# SPDX-License-Identifier: MIT
"""External completion and record arrays compose without C type layouts."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


class RecordArrayTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(NATIVE)
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config.update(source='optional.f90',module='example_optional',subroutines={},
            argument_docs=dict(p='first capacity',q='second capacity',r='third capacity'))
        self.policy['array_groups']['optional']['output_dimensions']={}
        for name in ('evaluate','layout'):
            array=name=='evaluate'
            shapes=dict(indices=['p'],values=['q'],waves=['r']) if array else dict(matrix=['p','q'])
            docs=dict(n='requested count',mode='failure injection',status='completion')
            fields={f:dict(argument=a,sizes=[],allow_unallocated=False) for f,a in
                [('index','indices'),('value','values'),('wave','waves')]} if array else dict(
                    matrix=dict(argument='matrix',sizes=['rows','columns'],allow_unallocated=False))
            docs.update(dict(used='record count',indices='indices',values='values',waves='waves') if array
                        else dict(matrix='record matrix',rows='returned rows',columns='returned columns'))
            record=dict(source='native.f90',module='original',type='packet' if array else 'grid',
                        status=None,fields=fields)
            if array:record['array_size']='used'
            self.bridge['entries'].append(dict(name=name,target=name,shapes=shapes,
                description='Flatten a native result.',argument_docs=docs,result_record=record))
            dimensions=[dict(name=d,minimum=0) for d in ('p','q','r')[:3 if array else 2]]
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=dimensions,
                recursive_adapter=True,
                shapes=shapes,status_argument='status',invalid_status=9,
                description='Flatten a native result.',shape_contract=True,argument_docs=docs)
            self.policy['array_groups']['optional']['output_dimensions'][name]={d['name']:0 for d in dimensions}

    def emit(self):
        result=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in result.items():p.write_text(t)
        return result

    def test_rejections(self):
        original=copy.deepcopy(self.bridge)
        for update in (dict(array_size='status'),dict(array_size='fb_size'),dict(array_size='n'),
                       dict(array_size=True),dict(status='index')):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['result_record'].update(update)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        self.native.write_text(NATIVE.replace('integer::index=0','integer,allocatable::index(:)'))
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(NATIVE)
        self.bridge['entries'][0]['result_record']['fields']['index']['sizes']=['another_count']
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        self.native.write_text(NATIVE.replace('evaluate(n,mode,status)','evaluate(n,mode)'))
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.emit();self.assertEqual(output,self.emit())
        output.update(generate.generate(self.config,self.root));output.update(self.python_outputs())
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_evaluate\(([^;]+)\);',output[self.root/'adapter.h'])[1])
        values=dict(p='3',q='3',r='3',n='3',mode='0',used='&used',status='&status',
            indices='indices',values='values',waves='waves')
        call='example_evaluate('+','.join(values[n] for n in params)+');'
        client=self.root/'client.c';client.write_text('''#include "adapter.h"
int main(void){int status,used,indices[3];double values[3],waves[6];
'''+call+'''
 if(status||used!=3)return 1;
 for(int i=0;i<3;i++)if(indices[i]!=i+1||values[i]!=2*(i+1)||waves[2*i]!=i+1||waves[2*i+1]!=-(i+1))return 2;
 return 0;}
''')
        script=self.root/'check.py';script.write_text(PYTHON)
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.root/'optional.f90',self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     client,lib,'-o',exe],folder);run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


NATIVE='''module original
use iso_c_binding,only:c_double
implicit none
private
public::packet,grid,evaluate,layout
type::packet
 integer::index=0
 real(c_double)::value=0
 complex(c_double)::wave=0
end type
type::grid
 real(c_double),allocatable::matrix(:,:)
end type
contains
recursive function evaluate(n,mode,status)result(values)
integer,intent(in)::n,mode
integer,intent(out),optional::status
type(packet),allocatable::values(:)
integer::i
allocate(values(0))
if(present(status))status=3
if(n<0)return
if(present(status))status=0
if(mode==1)return
deallocate(values)
allocate(values(-2:n-3))
do i=1,n
 values(i-3)%index=i
 values(i-3)%value=2*i
 values(i-3)%wave=cmplx(i,-i,c_double)
end do
if(mode==2.and.present(status))status=5
end function
recursive function layout(n,mode,status)result(value)
integer,intent(in)::n,mode
integer,intent(out),optional::status
type(grid)::value
if(present(status))status=3
if(n<0)return
if(present(status))status=0
if(mode==1)return
allocate(value%matrix(-2:n-3,4:5))
value%matrix=7
if(mode==2.and.present(status))status=5
end function
end module
'''
PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(n):
 r=api.evaluate(n,0,p=n+1,q=n+2,r=n+3)
 assert r.status==0 and r.outputs['used']==n
 np.testing.assert_array_equal(r.outputs['indices'][:n],np.arange(1,n+1))
 np.testing.assert_array_equal(r.outputs['values'][:n],2*np.arange(1,n+1))
 np.testing.assert_array_equal(r.outputs['waves'][:n],(1-1j)*np.arange(1,n+1))
 assert np.all(r.outputs['indices'][n:]==0) and np.all(r.outputs['values'][n:]==0)
 layout=api.layout(n,0,p=n,q=2)
 assert layout.status==0 and (layout.outputs['rows'],layout.outputs['columns'])==(n,2)
 np.testing.assert_array_equal(layout.outputs['matrix'],7.)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(check,range(10)))
for capacities in [(0,3,3),(3,0,3),(3,3,0)]:
 r=api.evaluate(3,0,p=capacities[0],q=capacities[1],r=capacities[2])
 assert r.status==9 and r.outputs['used']==3
 for name in ('indices','values'):assert not np.any(r.outputs[name])
empty=api.evaluate(1,1,p=1,q=1,r=1)
assert empty.status==0 and empty.outputs['used']==0
assert api.evaluate(-1,0,p=1,q=1,r=1).status==3
assert api.evaluate(1,2,p=1,q=1,r=1).status==5
assert api.layout(1,1,p=1,q=2).status==9
assert api.layout(-1,0,p=1,q=2).status==3
assert api.layout(1,2,p=1,q=2).status==5
'''

del _Fixture
if __name__=='__main__':unittest.main()
