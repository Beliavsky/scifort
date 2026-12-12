# SPDX-License-Identifier: MIT
"""Presence-controlled arrays may define their lengths with explicit fallbacks."""
import copy
import os
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: compute
contains
recursive subroutine compute(x,y,status)
 !! @dimension n = size(x,1)
 !! @require n >= 0
 real(c_double),intent(in),optional :: x(:) !! shape (n); optional values; empty allowed
 real(c_double),intent(out) :: y !! minus one when absent; sum plus count when present
 integer,intent(out) :: status !! zero success
 y=-1
 if(present(x))y=sum(x)+size(x)
 status=0
end subroutine
end module
'''


class OptionalPresenceDimensionTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='length',x='optional values',y='presence-sensitive total',
                                          status='status',has_x='zero absent; one present')
        self.config['subroutines']=dict(compute=dict(symbol='example_compute',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),status_argument='status',
            invalid_status=9,description='Compute a presence-sensitive total.',shape_contract=True,
            recursive_adapter=True,optional_arrays=dict(x='has_x')))
        self.policy['array_groups']['optional']['dimension_defaults']={'compute':{'n':0}}

    def test_explicit_fallback_and_rejections(self):
        output=self.python_outputs()
        self.assertTrue(output)
        baseline=copy.deepcopy(self.policy)
        del self.policy['array_groups']['optional']['dimension_defaults']
        with self.assertRaises(ValueError):self.python_outputs()
        for value in (-1,True,1.5,None):
            self.policy=copy.deepcopy(baseline)
            self.policy['array_groups']['optional']['dimension_defaults']['compute']['n']=value
            with self.assertRaises(ValueError):self.python_outputs()
        self.policy=baseline

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_absence_and_empty(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c';client.write_text('''#include "adapter.h"
int main(void){double x[3]={1,2,3},y=-71;int status;
 example_compute(0,0,x,&y,&status);if(status || y!=-1)return 1;
 example_compute(0,1,x,&y,&status);if(status || y!=0)return 2;
 example_compute(3,1,x,&y,&status);if(status || y!=9)return 3;
 y=-71;example_compute(3,2,x,&y,&status);return status!=9 || y!=-71;
}
''',encoding='ascii')
        check=self.root/'check.py';check.write_text('''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for x,expected in ((None,-1),([],0),([1,2,3],9)):
 result=api.compute(x);assert result.status==0 and result.outputs['y']==expected
try:api.compute(np.zeros((2,2)))
except ValueError:pass
else:raise AssertionError('wrong rank accepted')
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',target],folder)
                    run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


del _Fixture
