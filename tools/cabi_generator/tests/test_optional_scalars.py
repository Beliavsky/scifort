# SPDX-License-Identifier: MIT
"""Native scalar-input presence and defaults remain within Fortran."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE='''module example_optional
use iso_c_binding,only:c_double,c_int64_t
implicit none
private
public :: summary
contains
recursive subroutine summary(x,total,status,offset,repeats,index)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); values
 real(c_double),intent(out) :: total !! presence-sensitive result
 integer,intent(out) :: status !! zero on native success
 real(c_double),intent(in),optional :: offset !! selected offset; absent uses no contribution
 integer,intent(in),optional :: repeats !! selected count; absent uses no contribution
 integer(c_int64_t),intent(in),optional :: index !! selected fixed-width index
 total=sum(x)
 if(present(offset)) total=total+100+offset
 if(present(repeats)) total=total+1000+repeats
 if(present(index)) total=total+10000+real(index,c_double)
 status=0
end subroutine
end module
'''


class OptionalScalarTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='extent',x='values',total='presence-sensitive sum',status='status',
            offset='optional offset',repeats='optional count',index='optional fixed-width index',
            has_offset='offset presence',has_repeats='count presence',has_index='index presence')
        self.config['subroutines']=dict(summary=dict(symbol='example_summary',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),status_argument='status',invalid_status=1,
            description='Evaluate native optional input defaults.',shape_contract=True,
            optional_scalars=dict(offset='has_offset',repeats='has_repeats',index='has_index'),
            integer_kinds=dict(index=dict(module='iso_c_binding',kind='c_int64_t',bits=64))))

    def test_metadata_and_rejected_policies(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        self.assertIn('offset=cg_optional_scalar_0',output[self.root/'adapter.f90'])
        baseline=copy.deepcopy(self.config)
        for mapping in (None,[],{},dict(x='flag'),dict(total='flag'),dict(status='flag'),
                        dict(missing='flag'),dict(offset='x'),dict(offset='cg_flag'),
                        dict(offset='same',repeats='same')):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['summary']['optional_scalars']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        self.policy['array_groups']['optional']['defaults']={'summary':{'offset':0.}}
        with self.assertRaises(ValueError):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_defaults(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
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
            run(['python',self.root/'check.py',self.root/'python',lib],folder)


CLIENT='''/* SPDX-License-Identifier: MIT */
#include "adapter.h"
#include <stdint.h>
int main(void){
 double x[2]={1,2},value;int status,a,b,c;
 for(a=0;a<2;a++)for(b=0;b<2;b++)for(c=0;c<2;c++){
  example_summary(2,x,&value,&status,a,0.,b,0,c,INT64_C(1099511627776));
  if(status || value!=3+100*a+1000*b+c*(10000.+1099511627776.))return 1;
 }
 value=-71;example_summary(2,x,&value,&status,2,0.,0,0,0,0);
 if(status!=1 || value!=-71)return 2;
 return 0;
}
'''


PYTHON='''import ctypes as C,sys,itertools
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for flags in itertools.product((False,True),repeat=3):
 offset,repeats,index=[v if f else None for f,v in zip(flags,(0.,0,2**40))]
 for x in ([1,2],[]):
  value=api.summary(x,offset,repeats,index)
  assert value.status==0 and value.outputs['total']==sum(x)+100*flags[0]+1000*flags[1]+(10000+2**40)*flags[2]
assert api.summary([1,2]).outputs['total']==3
def work(k):return api.summary([k],offset=0,repeats=k,index=None).outputs['total']
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(12))),1100+2*np.arange(12))
'''

del _Fixture
