# SPDX-License-Identifier: MIT
"""Explicit scalar extent aliases are validated against dimension_inputs policies."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE="""module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: columns
contains
recursive subroutine columns(m,n,a,status)
 !! @dimension rows = m
 !! @require rows >= 0
 !! @dimension cols = n
 !! @require cols >= 0
 integer,intent(in) :: m !! row count, >=0
 integer,intent(in) :: n !! column count, >=0
 real(c_double),intent(out) :: a(:,:) !! shape (rows,cols); repeated column indices
 integer,intent(out) :: status !! zero success; 2 incorrect native shape
 integer :: j
 status=2
 if(size(a,1)/=m.or.size(a,2)/=n)return
 do j=1,n
  a(:,j)=j
 end do
 status=0
end subroutine
end module
"""


class ScalarDimensionContractTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(rows='extent',cols='extent',m='rows',n='columns',a='indices',status='status')
        self.config['outputs']['shape_documentation']='shapes.md'
        self.config['subroutines']=dict(columns=dict(symbol='example_columns',
            dimensions=[dict(name='rows',minimum=0),dict(name='cols',minimum=0)],
            shapes=dict(a=['rows','cols']),dimension_inputs=dict(rows='m',cols='n'),
            status_argument='status',invalid_status=9,shape_contract=True,description='Fill caller-owned columns.'))

    def test_metadata_and_rejected_scalar_aliases(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        record=json.loads(output[self.root/'coverage.json'])['procedures'][0]
        self.assertEqual(record['shape_contract']['definitions']['rows'],dict(argument='m',axis=None,scalar=True))
        self.assertIn('| '+chr(96)+'rows'+chr(96)+' | '+chr(96)+'m'+chr(96)+' |',output[self.root/'shapes.md'])
        baseline=copy.deepcopy(self.config)
        self.config['subroutines']['columns']['dimension_inputs']['rows']=dict(argument='m',offset=0)
        self.assertEqual(output[self.root/'adapter.f90'],generate.generate(self.config,self.root)[self.root/'adapter.f90'])
        self.config=copy.deepcopy(baseline)
        for text in (SOURCE.replace('rows = m','rows = n'),SOURCE.replace('rows = m','rows = absent'),
                     SOURCE.replace('rows = m','rows = status'),SOURCE.replace('rows = m','rows = m+1'),
                     SOURCE.replace('integer,intent(in) :: m','real(c_double),intent(in) :: m'),
                     SOURCE.replace('integer,intent(in) :: m','integer,intent(out) :: m'),
                     SOURCE.replace('integer,intent(in) :: m','integer,intent(in),optional :: m')):
            self.source.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(SOURCE,encoding='ascii')
        for alias in (None,{},dict(rows='n',cols='n'),dict(rows=dict(argument='m',offset=1),cols='n')):
            self.config=copy.deepcopy(baseline);policy=self.config['subroutines']['columns']
            if alias is None:del policy['dimension_inputs']
            else:policy['dimension_inputs']=alias
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text("""#include "adapter.h"
int main(void){double a[6]={-71,-71,-71,-71,-71,-71};int status;
 example_columns(2,3,2,3,a,&status);
 if(status)return 1;
 for(int j=0;j<3;j++)for(int i=0;i<2;i++)if(a[i+2*j]!=j+1)return 2;
 for(int i=0;i<6;i++)a[i]=-71;
 example_columns(2,3,3,2,a,&status);
 if(status!=9)return 3;
 for(int i=0;i<6;i++)if(a[i]!=-71)return 4;
 example_columns(-1,3,-1,3,a,&status);
 if(status!=9)return 5;
 example_columns(0,3,0,3,a,&status);
 return status!=0 || a[0]!=-71;
}
""",encoding='ascii')
        check=self.root/'check.py'
        check.write_text("""import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for m,n in ((0,0),(0,3),(3,0),(2,3)):
 result=api.columns(m,n)
 assert result.status==0
 np.testing.assert_array_equal(result.outputs['a'],np.broadcast_to(np.arange(1,n+1),(m,n)))
try:api.columns(-1,3)
except ValueError:pass
else:raise AssertionError('negative scalar extent accepted')
""",encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',target],folder)
                    run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


del _Fixture
