# SPDX-License-Identifier: MIT
"""Callback constructors: staged ownership and leak-free exception transport."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE = """module example_optional
use iso_c_binding,only:c_double,c_ptr,c_null_ptr,c_loc,c_f_pointer,c_associated
implicit none
private
public :: make_scalar,make_fill,make_array,release,info,live_count
type :: counter
 real(c_double) :: value
end type
! Test-only allocation instrumentation; no generated/runtime mutable global state.
integer :: live=0
abstract interface
 function scalar_mapping(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar input
  real(c_double) :: value
 end function
 subroutine vector_mapping(x,values)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar input
  real(c_double),intent(out) :: values(:) !! unrestricted requested output length
 end subroutine
 subroutine array_mapping(t,state,values)
  import c_double
  implicit none
  real(c_double),intent(in) :: t !! scalar input
  real(c_double),intent(in) :: state(:) !! unrestricted input extents
  real(c_double),intent(out) :: values(:) !! unrestricted requested output length
 end subroutine
end interface
contains
recursive subroutine make_scalar(x,func,value,first,second,status)
 real(c_double),intent(in) :: x !! scalar input
 procedure(scalar_mapping) :: func !! caller scalar mapping
 real(c_double),intent(out) :: value !! mapped scalar
 type(c_ptr),intent(out) :: first !! newly owned first counter
 type(c_ptr),intent(out) :: second !! newly owned second counter
 integer,intent(out) :: status !! call status
 value=func(x)
 call own(value,first,second)
 status=0
end subroutine
recursive subroutine make_fill(x,func,value,first,second,status)
 real(c_double),intent(in) :: x !! scalar input
 procedure(vector_mapping) :: func !! caller vector mapping
 real(c_double),intent(out) :: value !! sum of mapped values
 type(c_ptr),intent(out) :: first !! newly owned first counter
 type(c_ptr),intent(out) :: second !! newly owned second counter
 integer,intent(out) :: status !! call status
 real(c_double) :: values(2)
 call func(x,values)
 value=sum(values)
 ! Deliberately allocate after callback failure, exercising generated cleanup.
 call own(value,first,second)
 status=0
end subroutine
recursive subroutine make_array(x,seed,func,value,first,second,status)
 !! @dimension n = size(seed)
 !! @require n >= 0
 real(c_double),intent(in) :: x !! scalar input
 real(c_double),intent(in) :: seed(:) !! shape (n); seed vector, including empty
 procedure(array_mapping) :: func !! caller array mapping
 real(c_double),intent(out) :: value !! sum of mapped values
 type(c_ptr),intent(out) :: first !! newly owned first counter
 type(c_ptr),intent(out) :: second !! newly owned second counter
 integer,intent(out) :: status !! call status
 real(c_double) :: values(size(seed))
 call func(x,seed,values)
 value=sum(values)
 call own(value,first,second)
 status=0
end subroutine
recursive subroutine own(value,first,second)
 real(c_double),intent(in) :: value !! stored value
 type(c_ptr),intent(out) :: first !! newly owned first counter
 type(c_ptr),intent(out) :: second !! newly owned second counter
 type(counter),pointer :: a,b
 allocate(a,b)
 live=live+2
 a%value=value
 b%value=value+1
 first=c_loc(a)
 second=c_loc(b)
end subroutine
recursive subroutine release(handle,status)
 type(c_ptr),intent(inout) :: handle !! owner slot, null after release
 integer,intent(out) :: status !! call status
 type(counter),pointer :: object
 if(c_associated(handle)) then
  call c_f_pointer(handle,object)
  deallocate(object)
  live=live-1
  handle=c_null_ptr
 end if
 status=0
end subroutine
recursive subroutine info(handle,value,status)
 type(c_ptr),intent(in) :: handle !! live counter
 real(c_double),intent(out) :: value !! stored value
 integer,intent(out) :: status !! call status
 type(counter),pointer :: object
 status=5
 value=-1
 if(.not.c_associated(handle)) return
 call c_f_pointer(handle,object)
 value=object%value
 status=0
end subroutine
recursive subroutine live_count(count,status)
 integer,intent(out) :: count !! number of live test allocations
 integer,intent(out) :: status !! call status
 count=live
 status=0
end subroutine
end module
"""


class CallbackHandleTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs'] = dict(x='scalar input',func='caller mapping',context='borrowed context',
            value='mapped result',first='new owning counter',second='independent new owning counter',
            handle='counter owner',count='live allocation count',status='call status',n='seed count',seed='seed vector')
        self.config['subroutines'] = {}
        tag = dict(type='counter',release_symbol='example_release')
        for name in ('make_scalar','make_fill','make_array','info','release','live_count'):
            policy = dict(symbol='example_'+name,dimensions=[],shapes={},scalar_only=True,
                status_argument='status',invalid_status=1,description='Counter '+name+'.',shape_contract=True)
            if name.startswith('make'):
                policy['opaque_handles'] = {arg:copy.deepcopy(tag) for arg in ('first','second')}
                mapping = dict(interface='scalar_mapping' if name=='make_scalar' else 'vector_mapping',
                    signature='real_to_real' if name=='make_scalar' else 'real_to_real_vector',context='context')
                if name=='make_fill':
                    mapping['error_status'] = 8
                if name=='make_array':
                    mapping = dict(interface='array_mapping',signature='real_and_array_to_real_array',
                        context='context',input_rank=1,output_rank=1,error_status=8)
                    policy.pop('scalar_only')
                    policy.update(dimensions=[dict(name='n',minimum=0)],shapes=dict(seed=['n']))
                policy['callbacks'] = dict(func=mapping)
            elif name in ('info','release'):
                policy['opaque_handles'] = dict(handle=copy.deepcopy(tag))
            self.config['subroutines'][name] = policy

    def test_handle_policy_and_destructor_order_rejections(self):
        generate.generate(self.config,self.root)
        for text in (SOURCE.replace('intent(out) :: first','intent(in) :: first',1),
                     SOURCE.replace('intent(out) :: first','intent(inout) :: first',1),
                     SOURCE.replace('subroutine release(handle,status)','subroutine release(status,handle)')):
            self.source.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):
                generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_ownership(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        client = self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
struct context {int calls,fail;};
static double scalar(double x,void *context){(void)context;return 2*x;}
static int fill(double x,int n,double *y,void *context){
 struct context *c=(struct context *)context;int i;c->calls++;
 if(n)y[0]=12345;
 if(c->fail)return 17;
 for(i=0;i<n;i++)y[i]=x+i;
 return 0;
}
static int array(double t,int nx,const double *x,int ny,double *y,void *context){
 struct context *c=(struct context *)context;int i;c->calls++;
 if(nx!=ny)return 1;
 if(ny)y[0]=12345;
 if(c->fail)return 17;
 for(i=0;i<ny;i++)y[i]=t+x[i];
 return 0;
}
int main(void){
 void *first=NULL,*second=NULL,*old_first,*old_second;int status,count;double value;
 struct context c={0,0};double seed[2]={1,2};
 example_make_scalar(2,scalar,NULL,&value,&first,&second,&status);
 if(status || value!=4 || !first || !second || first==second)return 1;
 example_live_count(&count,&status);if(status || count!=2)return 2;
 old_first=first;old_second=second;value=-77;c.fail=1;
 example_make_fill(2,fill,&c,&value,&first,&second,&status);
 if(status!=8 || value!=-77 || first!=old_first || second!=old_second)return 3;
 example_live_count(&count,&status);if(status || count!=2 || c.calls!=1)return 4;
 example_make_fill(2,NULL,&c,&value,&first,&second,&status);
 if(status!=1 || value!=-77 || first!=old_first || second!=old_second)return 5;
 example_info(first,&value,&status);if(status || value!=4)return 6;
 value=-77;
 example_make_array(2,2,seed,array,&c,&value,&first,&second,&status);
 if(status!=8 || value!=-77 || first!=old_first || second!=old_second)return 11;
 example_live_count(&count,&status);if(status || count!=2)return 12;
 example_release(&first,&status);if(status || first)return 7;
 example_release(&second,&status);if(status || second)return 8;
 example_live_count(&count,&status);if(status || count)return 9;
 c.fail=0;
 example_make_fill(2,fill,&c,&value,&first,&second,&status);
 if(status || value!=5 || !first || !second)return 10;
 example_release(&first,&status);example_release(&second,&status);
 example_make_array(2,2,seed,array,&c,&value,&first,&second,&status);
 if(status || value!=7 || !first || !second)return 13;
 example_release(&first,&status);example_release(&second,&status);
 example_live_count(&count,&status);return status || count;
}
''',encoding='ascii')
        script = self.root/'check.py'
        script.write_text('''import ctypes as C,gc,sys
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def live():return api.live_count().outputs['count']
assert live()==0
cases=(('make_scalar',(),lambda x:2*x),('make_fill',(),lambda x:[x,x+1]),
       ('make_array',([1,2],),lambda t,x:t+x))
for name,args,callback in cases:
 r=getattr(api,name)(2,*args,callback)
 assert r.status==0 and live()==2
 first,second=r.outputs['first'],r.outputs['second']
 assert first is not second
 assert api.info(first).outputs['value']==r.outputs['value']
 assert api.info(second).outputs['value']==r.outputs['value']+1
 first.close();second.close();assert live()==0
error=KeyboardInterrupt('constructor callback error')
def broken(*args):raise error
for _ in range(20):
 for name,args,callback in cases:
  try:getattr(api,name)(2,*args,broken)
  except KeyboardInterrupt as caught:assert caught is error
  else:raise AssertionError('lost constructor exception')
  assert live()==0, 'callback result leaked'
for name,bad in (('make_scalar',lambda x:[1,2]),('make_fill',lambda x:[1])):
 try:getattr(api,name)(2,bad)
 except TypeError:pass
 else:raise AssertionError('invalid constructor result accepted')
 assert live()==0
try:api.make_array(2,[1,2],lambda t,x:[1])
except TypeError:pass
else:raise AssertionError('invalid array result accepted')
assert live()==0
r=api.make_fill(2,lambda x:[x,x+1]);assert live()==2
del r;gc.collect();assert live()==0
''',encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder = self.root/str(index)
            folder.mkdir()
            lib = folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
