# SPDX-License-Identifier: MIT
"""Reviewed input-sized automatic results without changing native declarations."""
import copy
import os
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate


class AutomaticResultTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90'
        self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']=dict(n='input/result extent')
        for name in ('real_result','complex_result','integer_result'):
            docs=dict(x='input values',y='input-sized result',status='native or transport status')
            self.bridge['entries'].append(dict(name=name,target=name,description='Forward an automatic result.',
                shapes=dict(x=['n'],y=['n']),argument_docs=docs,result_argument='y',
                automatic_result=dict(argument='x')))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Forward an automatic result.',argument_docs=docs)
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_validation_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit())
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},dict(argument='missing'),dict(argument='status'),dict(argument='x',extra=True)):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['automatic_result']=rule
            with self.assertRaises(ValueError):self.emit()
        for mutation in ('extent','rank','optional','capacity','mismatched_dimension','missing_policy'):
            self.bridge=copy.deepcopy(baseline);text=SOURCE
            if mutation=='extent':text=text.replace('y(size(x))','y(size(x)+1)',1)
            if mutation=='rank':text=text.replace('y(size(x))','y(size(x),1)',1)
            if mutation=='optional':text=text.replace('intent(in)::x(:)','intent(in),optional::x(:)',1)
            if mutation=='capacity':self.bridge['entries'][0]['result_capacity']=dict(sizes=['used'],allow_unallocated=False)
            if mutation=='mismatched_dimension':self.bridge['entries'][0]['shapes']['y']=['other']
            if mutation=='missing_policy':self.bridge['entries'][0].pop('automatic_result')
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii');self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'native_check.f90').write_text(NATIVE_CHECK,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            common=['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface']
            run([*common,'-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            exe=folder/'native_check.exe'
            run([*common,self.native,self.source,self.root/'native_check.f90','-o',exe],folder)
            run([exe],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)


SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public::real_result,complex_result,integer_result
contains
recursive function real_result(x,status) result(y)
real(c_double),intent(in)::x(:)
integer,intent(out)::status
real(c_double)::y(size(x))
y=2*x
status=0
if(any(x<0))status=5
end function
recursive function complex_result(x,status) result(y)
real(c_double),intent(in)::x(:)
integer,intent(out)::status
complex(c_double)::y(size(x))
y=cmplx(2*x,-x,c_double)
status=0
if(any(x<0))status=5
end function
recursive function integer_result(x,status) result(y)
real(c_double),intent(in)::x(:)
integer,intent(out)::status
integer::y(size(x))
y=nint(2*x)
status=0
if(any(x<0))status=5
end function
end module
'''
PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for values in ([],[1.],[1.,2.,3.],np.arange(10.)[::2],np.arange(4.).astype('>f8')):
 x=np.asarray(values,dtype=float)
 for method,multiplier in ((api.real_result,2),(api.complex_result,2-1j),(api.integer_result,2)):
  result=method(values)
  assert result.status==0,result
  np.testing.assert_array_equal(result.outputs['y'],x*multiplier)
assert api.real_result([-1.]).status==5
assert api.complex_result([-1.]).status==5
assert api.integer_result([-1.]).status==5
assert api.integer_result([1.]).outputs['y'].dtype==np.dtype('int32')
'''
CLIENT='''#include "adapter.h"
int main(void){
double x[3]={1,2,3},y[3]={0},z[6]={0};int status=-1,integers[3]={0};
example_real_result(3,x,&status,y);
if(status || y[0]!=2 || y[2]!=6)return 1;
example_complex_result(3,x,&status,z);
if(status || z[0]!=2 || z[1]!=-1 || z[4]!=6 || z[5]!=-3)return 2;
example_real_result(0,x,&status,y);
if(status)return 3;
example_integer_result(3,x,&status,integers);
if(status || integers[2]!=6)return 5;
x[0]=-1;
example_real_result(3,x,&status,y);
if(status!=5)return 4;
return 0;}
'''
NATIVE_CHECK='''program check_shape
use iso_c_binding,only:c_double
use example_optional,only:real_result
implicit none
real(c_double)::x(3)=[1,2,3],short(2)=[9,9],exact(3)
integer::status
call real_result(x,status,short)
if(status/=9.or.any(short/=0))error stop 1
call real_result(x,status,exact)
if(status/=0.or.any(exact/=2*x))error stop 2
end program
'''
