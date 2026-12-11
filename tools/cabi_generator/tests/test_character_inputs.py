# SPDX-License-Identifier: MIT
"""Integer-enum character transport without public compiler-specific string ABI."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

CHOICE='native_method_'+'a'*49
DETAIL='diagnostic_'+'b'*52
CHOICES={'short':0,"o'brien":-(2**31),'a'*128:2**31-1,'two words':-7,'failure':4,' ':9,'tick`code':10}
SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: select_value,weights
contains
recursive subroutine select_value( &
 x, &
 choice, &
 y,status, &
 detail)
 real(c_double),intent(in) :: x !! input
 character(*),intent(in),optional :: choice !! enum
 real(c_double),intent(out) :: y !! result
 integer,intent(out) :: status !! native status
 integer,intent(out),optional :: detail !! length
 integer :: i,total
 total=0
 status=0
 if(present(choice)) then
  do i=1,len(choice)
   total=total+iachar(choice(i:i))
  end do
  if(present(detail)) then
   detail= &
    len(choice)
  end if
  if(choice=='failure') status=2
 end if
 y=x+total
end subroutine
pure function weights(x,choice) result(y)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input
 character(*),intent(in),optional :: choice !! enum
 real(c_double) :: y(size(x)) !! shape (n); native result
 integer :: length
 length=0
 if(present(choice)) then
  length=len(choice)
 end if
 y=x+length
end function
end module
'''


class CharacterInputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.config['outputs']['shape_documentation']='shapes.md'
        text=SOURCE.replace('choice',CHOICE).replace('detail',DETAIL)
        self.source.write_text(text,encoding='ascii')
        self.config['argument_docs']=dict(x='input',y='result',status='status',want_detail='selection',
                                         n='extent',value='result',**{CHOICE:'enum',DETAIL:'length'})
        self.config['subroutines']=dict(select_value=dict(symbol='example_select',dimensions=[],shapes={},
            scalar_only=True,status_argument='status',invalid_status=1,description='Select a native literal.',
            shape_contract=True,character_inputs={CHOICE:CHOICES},optional_outputs={DETAIL:'want_detail'},output_error_status=3))
        self.config['array_functions']=dict(weights=dict(symbol='example_weights',dimensions=[dict(name='n',minimum=0)],
            shapes=dict(x=['n'],value=['n']),result_argument='value',status_argument='status',invalid_status=1,
            optional_policy='required',description='Use selected native character length.',shape_contract=True,
            character_inputs={CHOICE:CHOICES}))
        self.policy['array_groups']['optional']['defaults']={
            'select_value':{CHOICE:'short','want_detail':1},'weights':{CHOICE:'short'}}

    def test_metadata_literals_and_rejected_policies(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        code=output[self.root/'adapter.f90']
        self.assertIn('character(len=:), allocatable :: cg_character_0',code)
        self.assertIn("'o''brien'",code)
        self.assertIn('(-2147483647_c_int-1_c_int)',code)
        self.assertTrue(all(len(line)<=132 for line in code.splitlines()))
        self.assertIn('``"tick`code"``',output[self.root/'shapes.md'])
        baseline=copy.deepcopy(self.config)
        bad=(None,[],{},dict(missing={'x':0}),{CHOICE:{}},{CHOICE:{'a':True}},
             {CHOICE:{'a':0,'b':0}},{CHOICE:{'a':2**31}},{CHOICE:{'a':-(2**31)-1}},
             {CHOICE:{'a\n':0}},{CHOICE:{'\u03bc':0}},{CHOICE:{'':0}},{CHOICE:{'x'*129:0}})
        for mapping in bad:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['select_value']['character_inputs']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for value in (3,'missing',True):
            self.policy['array_groups']['optional']['defaults']['select_value'][CHOICE]=value
            with self.assertRaises(ValueError):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_native_kind_argument_does_not_hide_internal_intrinsic(self):
        self.source.write_text(self.source.read_text().replace(CHOICE,'kind'),encoding='ascii')
        self.config=json.loads(json.dumps(self.config).replace(CHOICE,'kind'))
        self.policy=json.loads(json.dumps(self.policy).replace(CHOICE,'kind'))
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        self.assertIn('cg_default_integer_kind=kind(0)',output[self.root/'adapter.f90'])
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'choices.json').write_text(json.dumps(CHOICES))
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',target],folder);run([target],folder)
            run(['python',self.root/'check.py',self.root/'python',lib,self.root/'choices.json','kind',DETAIL],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_literals(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'choices.json').write_text(json.dumps(CHOICES))
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',target],folder);run([target],folder)
            run(['python',self.root/'check.py',self.root/'python',lib,self.root/'choices.json',CHOICE,DETAIL],folder)


CLIENT='''/* SPDX-License-Identifier: MIT */
#include "adapter.h"
#include <limits.h>
int main(void){
 double result=-71,x[2]={1,2},out[2];int status,length=-72;
 example_select(2,0,&result,&status,1,&length);
 if(status || result!=562 || length!=5)return 1;
 example_select(2,INT_MIN,&result,&status,1,&length);
 if(status || length!=7)return 2;
 example_select(2,INT_MAX,&result,&status,1,&length);
 if(status || length!=128 || result!=12418)return 3;
 result=-71;length=-72;example_select(2,3,&result,&status,1,&length);
 if(status!=1 || result!=-71 || length!=-72)return 4;
 example_select(2,0,&result,&status,0,&length);
 if(status || length!=-72)return 5;
 example_weights(2,x,INT_MIN,out,&status);if(status || out[0]!=8 || out[1]!=9)return 6;
 example_select(2,4,&result,&status,1,&length);if(status!=2 || length!=-72)return 7;
 return 0;
}
'''


PYTHON='''import ctypes as C,json,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]));choices=json.load(open(sys.argv[3]));name,detail=sys.argv[4:6]
for text,value in choices.items():
 for selection in (text,value):
  result=api.select_value(2,**{name:selection})
  assert result.status==(2 if text=='failure' else 0)
  assert result.outputs['y']==2+sum(map(ord,text))
  assert result.outputs[detail]==(None if text=='failure' else len(text))
  np.testing.assert_array_equal(api.weights([1,2],**{name:selection}),np.array([1,2])+len(text))
assert api.select_value(0).outputs[detail]==5
assert api.select_value(0,want_detail=0).outputs[detail] is None
for bad in ('unknown',3,True,1.0,None):
 try:api.select_value(0,**{name:bad})
 except ValueError:pass
 else:raise AssertionError('unreviewed literal accepted')
def work(i):return api.select_value(i,**{name:"o'brien"}).outputs['y']
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(12))),np.arange(12)+sum(map(ord,"o'brien")))
'''

del _Fixture
