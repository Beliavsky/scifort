# SPDX-License-Identifier: MIT
"""Fixed native character lengths use reviewed C enums without string ABI assumptions."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: apply_choice,length_value
contains
recursive subroutine apply_choice(x,y,status,mode)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input values; empty is permitted
 real(c_double),intent(out) :: y(:) !! shape (n); translated values
 integer,intent(out) :: status !! zero on success
 character(len=1),intent(in),optional :: mode !! selected operation
 y=x
 status=0
 if(.not.present(mode))then
  status=2
  return
 end if
 select case(mode)
 case('N')
  y=x+10
 case('T')
  y=x+20
 case('C')
  y=x+30
 case default
  status=3
 end select
end subroutine
recursive subroutine length_value(value,status,mode)
 integer,intent(out) :: value !! exact-length-sensitive result
 integer,intent(out) :: status !! zero on success
 character(3),intent(in) :: mode !! three-character code, including spaces
 value=100*len(mode)+iachar(mode(1:1))+iachar(mode(3:3))
 status=0
end subroutine
end module
'''


class FixedCharacterInputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='number of values',x='input values',y='translated values',
            status='call status',mode='selected native code',value='length-sensitive result')
        self.config['subroutines']=dict(
            apply_choice=dict(symbol='example_apply',dimensions=[dict(name='n',minimum=0)],
                shapes=dict(x=['n'],y=['n']),status_argument='status',invalid_status=9,
                description='Select a fixed-length native operation.',shape_contract=True,recursive_adapter=True,
                character_inputs=dict(mode={'N':0,'T':1,'C':2})),
            length_value=dict(symbol='example_length',dimensions=[],shapes={},scalar_only=True,
                status_argument='status',invalid_status=9,description='Preserve exact fixed character length.',
                shape_contract=True,recursive_adapter=True,character_inputs=dict(mode={'a b':0,'xyz':1})))
        self.policy['array_groups']['optional']['defaults']={'apply_choice':{'mode':'N'}}

    def test_fixed_length_validation(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        baseline=copy.deepcopy(self.config)
        for choices in ({'NN':0},{'':0},{'N':0,'TT':1}):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['apply_choice']['character_inputs']['mode']=choices
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for source in (SOURCE.replace('character(len=1)','character(len=2)'),
                       SOURCE.replace('character(3)','character(len=4)'),
                       SOURCE.replace('character(3)','character(len=width)'),
                       SOURCE.replace('character(3)','character(kind=4,len=3)')):
            self.source.write_text(source,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
int main(void){double x[2]={1,2},y[2];int status,value;
for(int op=0;op<3;op++){
 example_apply(2,x,y,&status,op);
 if(status || y[0]!=1+10*(op+1) || y[1]!=2+10*(op+1))return 1;
}
y[0]=-71;y[1]=-72;example_apply(2,x,y,&status,4);
if(status!=9 || y[0]!=-71 || y[1]!=-72)return 2;
example_length(&value,&status,0);
if(status || value!=495)return 3;
example_length(&value,&status,1);
return status || value!=542;}
''',encoding='ascii')
        check=self.root/'check.py'
        check.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for index,mode in enumerate(('N','T','C')):
 for option in (mode,index):
  result=api.apply_choice([1,2],option)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['y'],[1+10*(index+1),2+10*(index+1)])
assert api.length_value('a b').outputs['value']==495
assert api.length_value('xyz').outputs['value']==542
assert api.apply_choice([]).outputs['y'].shape==(0,)
def work(k):return api.apply_choice([k],k%3).outputs['y'][0]
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(24))),[k+10*(k%3+1) for k in range(24)])
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',target],folder);run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


del _Fixture
