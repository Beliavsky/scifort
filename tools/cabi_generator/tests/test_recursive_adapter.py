# SPDX-License-Identifier: MIT
"""Deterministic reentry through an adapter without a configured callback."""
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE='''module example_optional
use iso_c_binding,only:c_double,c_int
implicit none
private
public :: bounce
interface
 subroutine foreign_bounce(n,x,total,status,depth) bind(c,name="example_bounce")
  import c_double,c_int
  implicit none
  integer(c_int),value,intent(in) :: n !! number of values
  real(c_double),intent(in) :: x(n) !! values
  real(c_double),intent(out) :: total !! recursive sum
  integer(c_int),intent(out) :: status !! call status
  integer(c_int),value,intent(in) :: depth !! remaining reentries
 end subroutine
end interface
contains
recursive subroutine bounce(x,total,status,depth)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); values; empty is permitted
 real(c_double),intent(out) :: total !! sum plus recursion depth
 integer,intent(out) :: status !! zero on success
 integer,intent(in) :: depth !! remaining reentries, nonnegative
 if(depth>0)then
  call foreign_bounce(size(x),x,total,status,depth-1)
  total=total+1
 else
  total=sum(x)
  status=0
 end if
end subroutine
end module
'''


class RecursiveAdapterTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='number of values',x='values',total='recursive sum',
                                         status='call status',depth='remaining reentries')
        self.config['subroutines']=dict(bounce=dict(symbol='example_bounce',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),status_argument='status',
            invalid_status=1,description='Reenter the same generated adapter.',
            shape_contract=True,recursive_adapter=True))

    def test_opt_in_validation_and_default(self):
        path=self.root/'adapter.f90'
        self.assertIn('recursive subroutine example_bounce',generate.generate(self.config,self.root)[path])
        policy=self.config['subroutines']['bounce']
        for value in (None,0,1,'true',[]):
            policy['recursive_adapter']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        policy['recursive_adapter']=False
        self.assertNotIn('recursive subroutine example_bounce',generate.generate(self.config,self.root)[path])
        del policy['recursive_adapter']
        self.assertNotIn('recursive subroutine example_bounce',generate.generate(self.config,self.root)[path])

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python_reentry(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
int main(void){double x[2]={1,2},total=0;int status;
example_bounce(2,x,&total,&status,50);
if(status || total!=53)return 1;
example_bounce(0,x,&total,&status,50);
return status || total!=50;}
''',encoding='ascii')
        check=self.root/'check.py'
        check.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def work(k):
 value=api.bounce([k,k+1],24)
 assert value.status==0 and value.outputs['total']==2*k+25
 return k
with ThreadPoolExecutor(max_workers=4) as pool:assert list(pool.map(work,range(32)))==list(range(32))
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',target],folder)
                    run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


del _Fixture
