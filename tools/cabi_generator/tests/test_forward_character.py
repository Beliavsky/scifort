# SPDX-License-Identifier: MIT
"""Fixed-length native character functions use reviewed integer enum transport."""
import copy
import os
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

SOURCE="""module original
implicit none
private
public :: select_label,plain_label
interface select_label
module procedure label_value
end interface
contains
recursive function label_value(n,shift,status) result(text)
integer,intent(in) :: n !! selected label index
integer,intent(in),optional :: shift !! optional index adjustment
integer,intent(out),optional :: status !! zero on success; four for negative index
character(6) :: text
integer :: k
text='unknown'
if(present(status))status=4
if(n<0)return
if(present(status))status=0
k=n
if(present(shift))k=k+shift
select case(k)
case(0)
text='alpha'
case(1)
text="can't"
case(2)
text='beta'
end select
end function
recursive character(6) function plain_label(n) result(text)
integer,intent(in) :: n !! selected label index
text=label_value(n)
end function
end module
"""


class ForwardCharacterTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90'
        self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={}
        self.config['argument_docs']={}
        for name in ('select_label','plain_label'):
            docs=dict(n='label index',value='reviewed integer label code',status='completion status')
            if name=='select_label':docs['shift']='optional index adjustment'
            entry=dict(name=name,target=name,shapes={},description='Read a native label.',
                argument_docs=docs,character_result=dict(choices={'alpha':-(2**31),"can't":17,'beta':2**31-1}))
            if name=='select_label':entry['specific']='label_value'
            self.bridge['entries'].append(entry)
            policy=dict(symbol='example_'+name,dimensions=[],shapes={},status_argument='status',
                invalid_status=9,description='Read a native label.',recursive_adapter=True,
                scalar_only=True,shape_contract=True,
                argument_docs=dict(docs))
            if name=='select_label':
                policy['optional_scalars']=dict(shift='has_shift')
                policy['argument_docs']['has_shift']='zero absent; one present'
            self.config['subroutines'][name]=policy
        self.emit()

    def emit(self):
        result=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in result.items():path.write_text(text,encoding='ascii')
        return result

    def test_validation_and_repeatability(self):
        self.assertEqual(self.emit(),self.emit())
        baseline=copy.deepcopy(self.bridge)
        for choices in ({},[],{'alpha':True},{'alpha':2**31},{'alpha':-(2**31)-1},
                        {'alpha':0,'beta':0},{'alpha ':0},{'toolong':0},{'\n':0}, {'\u00e9':0}):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['character_result']['choices']=choices
            with self.subTest(choices=choices),self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][0]['character_result']['unknown']=1
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for declaration in ('real','character(:),allocatable','character(6),pointer',
                            'character(6),dimension(2)'):
            self.native.write_text(SOURCE.replace('character(6) :: text',declaration+' :: text'),encoding='ascii')
            with self.subTest(declaration=declaration),self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='ascii')
        client=self.root/'client.c'
        client.write_text(CLIENT,encoding='ascii')
        check=self.root/'check.py'
        check.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,client,lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',check,self.root/'python',lib],folder)


CLIENT='''#include "adapter.h"
#include <limits.h>
int main(void){
 int status,value;
 for(int n=0;n<3;n++){
  int expected=n==0?INT_MIN:n==1?17:INT_MAX;
  example_select_label(n,0,999,&status,&value);
  if(status || value!=expected)return 1;
  example_plain_label(n,&value,&status);
  if(status || value!=expected)return 2;
 }
 example_select_label(0,1,2,&status,&value);
 if(status || value!=INT_MAX)return 3;
 example_select_label(9,0,0,&status,&value);
 if(status!=9 || value!=0)return 4;
 example_select_label(-1,0,0,&status,&value);
 if(status!=4 || value!=0)return 5;
 example_select_label(0,2,0,&status,&value);
 if(status!=9)return 6;
 return 0;
}
'''

PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for n,expected in enumerate((-(2**31),17,2**31-1)):
 for method in (api.select_label,api.plain_label):
  r=method(n);assert r.status==0 and r.outputs['value']==expected,r
assert api.select_label(0,shift=2).outputs['value']==2**31-1
for method in (api.select_label,api.plain_label):
 r=method(9);assert r.status==9 and r.outputs['value']==0,r
assert api.select_label(-1).status==4
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(lambda n:api.select_label(n).outputs['value'],[0,1,2]*4))==[-(2**31),17,2**31-1]*4
'''

del _Fixture
