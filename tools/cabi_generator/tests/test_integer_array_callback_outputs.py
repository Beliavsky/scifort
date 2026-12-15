# SPDX-License-Identifier: MIT
"""Mixed real/integer callback outputs retain exact C integers and atomic publication."""
import os
import shutil
import unittest
import generate
import test_optional_arrays as fixture
from test_generator import run


SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public::apply_values
abstract interface
 subroutine mapper(x,values,labels)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! unrestricted input vector
  real(c_double),intent(out)::values(:) !! shape (n); n=size(x)
  integer,intent(out)::labels(:) !! shape (n); caller labels
 end subroutine
end interface
contains
recursive subroutine apply_values(x,values,labels,func,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in)::x(:) !! shape (n); input vector
 real(c_double),intent(out)::values(:) !! shape (n); mapped values
 integer,intent(out)::labels(:) !! shape (n); integer labels
 procedure(mapper)::func !! synchronous mapping
 integer,intent(out)::status !! zero native completion
 call func(x,values,labels)
 call func(x,values,labels)
 status=0
end subroutine
end module
'''


class IntegerOutputTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='common extent, >=0',x='input values',
            values='mapped real values',labels='signed C integer labels',func='mapping callback',
            context='borrowed callback context',status='zero success; callback failure 8')
        records=[dict(category=c,rank=1,intent=i) for c,i in
                 (('real','in'),('real','out'),('integer','out'))]
        self.config['subroutines']=dict(apply_values=dict(symbol='example_apply_values',
            dimensions=[dict(name='n',minimum=0)],shapes={a:['n'] for a in ('x','values','labels')},
            status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
            description='Return real values and exact integer labels.',callbacks=dict(func=dict(
                interface='mapper',signature='arrays_to_arrays',context='context',error_status=8,
                arguments=records))))

    def test_metadata_and_types(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        self.assertIn('int *',outputs[self.root/'adapter.h'])
        self.assertIn('cg_a3=0',outputs[self.root/'adapter.f90'])
        self.source.write_text(SOURCE.replace('integer,intent(out)::labels(:)',
                                             'real(c_double),intent(out)::labels(:)'),encoding='ascii')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=generate.generate(self.config,self.root);outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none',
                 '-Werror=implicit-interface','-shared','-fPIC',self.source,
                 self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


CLIENT='''#include "adapter.h"
#include <limits.h>
static int mapper(int n,const double*x,int nv,double*values,int nl,int*labels,void*ctx){
 if(n!=nv||n!=nl){return 21;}
 for(int i=0;i<n;i++){values[i]=2*x[i];labels[i]=i%2?INT_MAX:INT_MIN;}
 return *(int*)ctx;
}
int main(void){int fail=0,status=0,labels[2]={17,18};double x[2]={1,2},values[2]={7,8};
 example_apply_values(2,x,values,labels,mapper,&fail,&status);
 if(status||values[0]!=2||values[1]!=4||labels[0]!=INT_MIN||labels[1]!=INT_MAX){return 1;}
 fail=19;values[0]=7;values[1]=8;labels[0]=17;labels[1]=18;
 example_apply_values(2,x,values,labels,mapper,&fail,&status);
 if(status!=8||values[0]!=7||values[1]!=8||labels[0]!=17||labels[1]!=18){return 2;}
 example_apply_values(0,x,values,labels,mapper,&fail,&status);
 if(status!=8){return 3;}return 0;
}
'''


PYTHON='''import ctypes as C,os,shutil,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]));limits=np.iinfo(np.intc)
def work(index):
 x=np.array([1.,2.])+index
 labels=np.array([limits.min,limits.max],dtype='>i8')
 def good(value):
  assert not value.flags.writeable
  return value*2,labels
 r=api.apply_values(x,good);assert r.status==0
 np.testing.assert_array_equal(r.outputs['values'],2*x)
 np.testing.assert_array_equal(r.outputs['labels'],labels)
 assert r.outputs['labels'].dtype==np.dtype(np.intc)
 out=dict(values=np.full(2,71.),labels=np.full(2,72,dtype=np.intc))
 for bad in (np.array([limits.max+1,0],dtype=np.int64),np.array([0,2**64-1],dtype=np.uint64),
             np.array([1.,2.]),np.array([True,False]),np.array([1],dtype=np.intc)):
  try:api.apply_values(x,lambda value:(value*2,bad),out=out)
  except ValueError:pass
  else:raise AssertionError('invalid integer output accepted')
  np.testing.assert_array_equal(out['values'],71.)
  np.testing.assert_array_equal(out['labels'],72)
 error=KeyboardInterrupt('exact integer callback exception');seen=[]
 def fail(value):seen.append(value.size);raise error
 try:api.apply_values(x,fail,out=out)
 except KeyboardInterrupt as caught:assert caught is error
 else:raise AssertionError('callback exception missing')
 assert seen==[2]
 def nested(value):
  inner=api.apply_values(value,good);assert inner.status==0
  return inner.outputs['values'],labels
 assert api.apply_values(x,nested).status==0
 r=api.apply_values([],lambda value:(np.empty(0),np.empty(0,dtype=np.intc)))
 assert r.status==0 and r.outputs['labels'].size==0
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
