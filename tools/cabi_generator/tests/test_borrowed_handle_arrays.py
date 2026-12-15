# SPDX-License-Identifier: MIT
"""Independent borrowed pointer lists, ownership and deterministic close/call locking."""
import copy
import json
import shutil
import unittest
from test_opaque_handles import OpaqueHandleTests, SOURCE
from test_generator import run
import generate

AGGREGATE='''
recursive subroutine aggregate(handles,total,status)
 !! @dimension n = size(handles,1)
 !! @require n >= 0
 type(c_ptr),intent(in) :: handles(:) !! shape (n); borrowed counters, repeated handles allowed
 real(c_double),intent(out) :: total !! sum of stored values
 integer,intent(out) :: status !! 0 success; 5 null element
 type(counter),pointer :: object
 real(c_double) :: result
 integer :: i
 total=-71
 status=5
 result=0
 do i=1,size(handles)
  if(.not.c_associated(handles(i))) return
  call c_f_pointer(handles(i),object)
  result=result+object%value
 end do
 total=result
 status=0
end subroutine
'''


class BorrowedHandleArrayTests(OpaqueHandleTests):
    test_metadata_and_policy_rejections=None
    test_checked_optimized_c_cpp_python_ownership=None

    def setUp(self):
        super().setUp()
        self.source.write_text(SOURCE.replace('public :: make,read,release,combine',
            'public :: make,read,release,combine,aggregate').replace('end module',AGGREGATE+'end module'))
        self.config['argument_docs'].update(handles='borrowed counters',total='sum of stored values')
        self.config['subroutines']['aggregate']=dict(symbol='example_aggregate',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(handles=['n']),
            status_argument='status',invalid_status=1,description='Sum borrowed counter values.',
            shape_contract=True,borrowed_handle_arrays=dict(handles=dict(type='counter',
                                                         release_symbol='example_release')))

    def test_metadata_and_rejections(self):
        out=generate.generate(self.config,self.root)
        self.assertEqual(out,generate.generate(self.config,self.root))
        self.assertIn('void *const * arg_handles',out[self.root/'adapter.h'])
        self.assertIn('type(c_ptr), intent(in) :: handles(n)',out[self.root/'adapter.f90'])
        records=json.loads(out[self.root/'coverage.json'])['procedures']
        record=next(r for r in records if r['procedure']=='aggregate')
        self.assertIn('borrowed_handle_arrays',record)
        baseline=copy.deepcopy(self.config)
        for value in ({},[],None,{'other':dict(type='counter',release_symbol='example_release')},
                      {'handles':dict(type='bad-tag',release_symbol='example_release')},
                      {'handles':dict(type='counter',release_symbol='example_read')}):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['aggregate']['borrowed_handle_arrays']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        text=self.source.read_text()
        for changed in ('type(c_ptr),intent(out) :: handles(:)',
                        'type(c_ptr),intent(inout) :: handles(:)',
                        'type(c_ptr),intent(in),optional :: handles(:)',
                        'type(c_ptr),intent(in) :: handles(:,:)',
                        'type(c_ptr),intent(in) :: handles(2)',
                        'type(c_ptr),intent(in) :: handles'):
            self.source.write_text(text.replace('type(c_ptr),intent(in) :: handles(:)',changed))
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_lists(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for i,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(i);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',library,'-o',target],folder)
                    run([target],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


CLIENT='''#include "adapter.h"
#include <stddef.h>
int main(void){
 double x=2,total=-71;int status;void *one=NULL,*two=NULL;
 example_make(1,&x,&one,&status);if(status || !one)return 1;
 x=3;example_make(1,&x,&two,&status);if(status || !two)return 2;
 void *const list[3]={one,two,one};
 example_aggregate(3,list,&total,&status);if(status || total!=7)return 3;
 example_aggregate(0,list,&total,&status);if(status || total!=0)return 4;
 total=99;example_aggregate(-1,list,&total,&status);if(status!=1 || total!=99)return 5;
 void *const bad[1]={NULL};example_aggregate(1,bad,&total,&status);if(status!=5)return 6;
 example_release(&one,&status);if(status || one)return 7;
 example_release(&two,&status);if(status || two)return 8;
 return 0;
}
'''

PYTHON='''import ctypes as C,sys,copy,pickle,os,shutil
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
lib=C.CDLL(sys.argv[2]);api=Optional(lib)
one=api.make([2]).outputs['handle'];two=api.make([3]).outputs['handle']
assert api.aggregate([one,two,one]).outputs['total']==7
assert api.aggregate(()).outputs['total']==0
assert api.aggregate((two,one)).outputs['total']==5
other=Optional(C.CDLL(sys.argv[2]));foreign=other.make([4]).outputs['handle']
for values,error in (([None],TypeError),([1],TypeError),([foreign],ValueError),(iter([one]),TypeError)):
 try:api.aggregate(values)
 except error:pass
 else:raise AssertionError('bad borrowed list accepted')
policy=one._policy;one._policy=dict(policy,type='other')
try:
 try:api.aggregate([one])
 except ValueError:pass
 else:raise AssertionError('wrong tag accepted')
finally:one._policy=policy
with ThreadPoolExecutor(max_workers=4) as pool:
 result=list(pool.map(lambda i:api.aggregate([one,two] if i%2 else [two,one]).outputs['total'],range(40)))
assert result==[5]*40
def read_or_closed(i):
 if i%7==0:two.close();return 0
 try:api.aggregate([one,two,one]);return 1
 except ValueError:return 2
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(read_or_closed,range(40)))
assert two.closed and not one.closed
try:api.aggregate([two])
except ValueError:pass
else:raise AssertionError('closed element accepted')
one.close();two.close();foreign.close()
'''

del OpaqueHandleTests
