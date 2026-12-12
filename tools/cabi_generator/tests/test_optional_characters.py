# SPDX-License-Identifier: MIT
"""Presence-controlled enum strings, including fixed-length native characters."""
import copy
import os
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import generate

SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: label_values
contains
recursive subroutine label_values(mode,fixed,value,status)
 character(*),optional,intent(in) :: mode !! left/right selection; absence is distinct
 character(1),optional,intent(in) :: fixed !! fixed-length L/R selection
 real(c_double),intent(out) :: value !! encoded presence/value result
 integer,intent(out) :: status !! zero success
 value=10
 status=3
 if(present(mode))then
  select case(mode)
  case('left')
   value=value+1
  case('right')
   value=value+2
  case default
   return
  end select
 end if
 if(present(fixed))then
  select case(fixed)
  case('L')
   value=value+100
  case('R')
   value=value+200
  case default
   return
  end select
 end if
 status=0
end subroutine
end module
'''


class OptionalCharacterTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']={}
        self.config['subroutines']=dict(label_values=dict(symbol='example_label_values',
            dimensions=[],shapes={},scalar_only=True,status_argument='status',invalid_status=9,
            description='Preserve optional string presence.',recursive_adapter=True,shape_contract=True,
            optional_scalars=dict(mode='has_mode',fixed='has_fixed'),
            character_inputs=dict(mode=dict(left=-2147483648,right=2147483647),fixed=dict(L=3,R=-4)),
            argument_docs=dict(mode='variable-length enum',fixed='fixed-length enum',
                value='encoded result',status='call status',has_mode='presence',has_fixed='presence')))

    def test_metadata_and_required_fixed_length_rejections(self):
        outputs=generate.generate(self.config,self.root)
        source=outputs[self.root/'adapter.f90']
        self.assertIn('if (has_mode == 1_c_int) then\n            select case (mode)',source)
        self.assertIn('mode=cg_character_0',source)
        self.assertNotIn('cg_optional_scalar_',source)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        baseline=copy.deepcopy(self.config)
        self.source.write_text(SOURCE.replace('character(*),optional','character(*)'),encoding='ascii')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(SOURCE,encoding='ascii')
        self.config['subroutines']['label_values']['character_inputs']['fixed']={'long':0}
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        self.policy['array_groups']['optional']['defaults']={'label_values':dict(mode='left')}
        with self.assertRaisesRegex(ValueError,'presence-controlled'):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for name,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/name;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    executable=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',library,'-o',executable],folder)
                    run([executable],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


CLIENT='''#include "adapter.h"
#include <limits.h>
int main(void){
 double value;int status;
 example_label_values(0,99,0,99,&value,&status);
 if(status||value!=10)return 1;
 example_label_values(1,INT_MIN,1,3,&value,&status);
 if(status||value!=111)return 2;
 example_label_values(1,INT_MAX,1,-4,&value,&status);
 if(status||value!=212)return 3;
 example_label_values(0,INT_MIN,1,-4,&value,&status);
 if(status||value!=210)return 4;
 example_label_values(1,99,0,99,&value,&status);
 if(status!=9)return 5;
 example_label_values(2,INT_MIN,0,0,&value,&status);
 if(status!=9)return 6;
 return 0;
}
'''
PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(pair):
 mode,fixed=pair
 r=api.label_values(mode,fixed)
 expected=10+(0 if mode is None else 1 if mode in ('left',-2147483648) else 2)
 expected+=0 if fixed is None else 100 if fixed in ('L',3) else 200
 assert r.status==0 and r.outputs['value']==expected
 return True
pairs=[(a,b) for a in (None,'left','right',-2147483648,2147483647) for b in (None,'L','R',3,-4)]
for pair in pairs:check(pair)
for bad in ('unknown',True,99):
 try:api.label_values(bad)
 except ValueError:pass
 else:raise AssertionError('invalid enum accepted')
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,pairs*4))
'''
