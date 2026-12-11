# SPDX-License-Identifier: MIT
"""Owned callback results with dynamic payloads and explicit ownership transfer."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

CASES=(('real',1),('real',2),('complex',1),('complex',2))


def source():
    lines=['module example_optional','use iso_c_binding,only:c_double,c_int,c_ptr,c_null_ptr,c_loc,c_f_pointer,c_associated',
           'implicit none','private','public :: packet_make,packet_release,other_make,other_release,live_count,parent',
           'public :: '+','.join(f'consume_{kind[0]}{rank}' for kind,rank in CASES),
           'type :: packet','real(c_double),allocatable :: values(:)','end type','interface',
           'function fixture_counter(delta) result(count) bind(c)','import c_int','implicit none',
           'integer(c_int),value,intent(in) :: delta !! test-only allocation count adjustment',
           'integer(c_int) :: count','end function','end interface','abstract interface']
    for kind,rank in CASES:
        tag=kind[0]+str(rank)
        lines += [f'subroutine map_{tag}(scalar,x,owner)','import c_double,c_ptr','implicit none',
                  'real(c_double),intent(in) :: scalar !! scalar input',
                  f"{kind}(c_double),intent(in) :: x({','.join([':']*rank)}) !! unrestricted input extents",
                  'type(c_ptr),intent(out) :: owner !! independent owned packet','end subroutine']
    lines += ['end interface','contains',
              'recursive subroutine packet_make(values,owner,status)',
              '!! @dimension n = size(values)','!! @require n >= 0',
              'real(c_double),intent(in) :: values(:) !! shape (n); copied payload, including empty',
              'type(c_ptr),intent(out) :: owner !! newly owned packet',
              'integer,intent(out) :: status !! call status','type(packet),pointer :: p','integer(c_int) :: unused',
              'allocate(p)','p%values=values','unused=fixture_counter(1_c_int)',
              'owner=c_loc(p)','status=0','end subroutine',
              'recursive subroutine packet_release(owner,status)',
              'type(c_ptr),intent(inout) :: owner !! owner slot; null after release',
              'integer,intent(out) :: status !! zero on success','type(packet),pointer :: p','integer(c_int) :: unused',
              'if(c_associated(owner)) then','call c_f_pointer(owner,p)','deallocate(p)',
              'unused=fixture_counter(-1_c_int)','owner=c_null_ptr','end if','status=0','end subroutine',
              'recursive subroutine other_make(values,owner,status)',
              '!! @dimension n = size(values)','!! @require n >= 0',
              'real(c_double),intent(in) :: values(:) !! shape (n); copied alternate packet payload',
              'type(c_ptr),intent(out) :: owner !! alternate typed packet owner',
              'integer,intent(out) :: status !! zero on success',
              'call packet_make(values,owner,status)','end subroutine',
              'recursive subroutine other_release(owner,status)',
              'type(c_ptr),intent(inout) :: owner !! alternate owner slot; null after release',
              'integer,intent(out) :: status !! zero on success',
              'call packet_release(owner,status)','end subroutine',
              'recursive subroutine live_count(count,status)',
              'integer,intent(out) :: count !! test-only live allocation count',
              'integer,intent(out) :: status !! zero on success',
              'count=fixture_counter(0_c_int)','status=0','end subroutine']
    for kind,rank in CASES:
        tag=kind[0]+str(rank)
        shape=','.join([':']*rank)
        dims=['x'+str(i+1) for i in range(rank)]
        lines += [f'recursive subroutine consume_{tag}(scalar,x,func,total,length,status)']
        for i,dim in enumerate(dims):lines += [f'!! @dimension {dim} = size(x,{i+1})',f'!! @require {dim} >= 0']
        lines += ['real(c_double),intent(in) :: scalar !! scalar input',
                  f'{kind}(c_double),intent(in) :: x({shape}) !! shape ({",".join(dims)}); input values',
                  f'procedure(map_{tag}) :: func !! owned packet callback',
                  'real(c_double),intent(out) :: total !! summed dynamic payload values',
                  'integer,intent(out) :: length !! sum of two payload lengths',
                  'integer,intent(out) :: status !! zero on native success',
                  'type(c_ptr) :: owner','type(packet),pointer :: p','integer :: release_status,i',
                  'total=0','length=0','do i=0,1']
        xs='x(size(x,1):1:-1,size(x,2):1:-1)' if rank==2 else 'x(size(x):1:-1)'
        lines += [f'call func(scalar+i,{xs},owner)',
                  'if(c_associated(owner)) then','call c_f_pointer(owner,p)',
                  'total=total+sum(p%values)','length=length+size(p%values)',
                  'call packet_release(owner,release_status)','end if','end do','status=0','end subroutine']
    lines += ['recursive subroutine parent(scalar,x,func,owner,status)',
              '!! @dimension x1 = size(x)','!! @require x1 >= 0',
              'real(c_double),intent(in) :: scalar !! scalar input',
              'real(c_double),intent(in) :: x(:) !! shape (x1); callback input values',
              'procedure(map_r1) :: func !! callback transferring a packet owner',
              'type(c_ptr),intent(out) :: owner !! owner republished to the caller',
              'integer,intent(out) :: status !! zero on native success',
              'call func(scalar,x,owner)',
              '! Deliberately allocate after failure, testing outer-owner cleanup.',
              'if(.not.c_associated(owner)) call packet_make([0.0_c_double],owner,status)',
              'status=0','end subroutine','end module']
    return '\n'.join(lines)+'\n'


class OwnedOutputCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(source(),encoding='ascii')
        self.config['argument_docs']=dict(n='payload length',values='copied payload',owner='packet owner',
            status='call status',count='live allocation count',scalar='scalar input',x='input values',
            func='owned packet callback',total='payload total',length='payload length sum',context='borrowed context',
            x1='first input extent',x2='second input extent')
        self.config['subroutines']={}
        handles={tag:dict(type=tag,release_symbol='example_'+release) for tag,release in
                 (('packet','packet_release'),('other_packet','other_release'))}
        for name in ('packet_make','packet_release','other_make','other_release','live_count'):
            policy=dict(symbol='example_'+name,dimensions=[],shapes={},status_argument='status',invalid_status=1,
                        description='Packet '+name+'.',shape_contract=True)
            if name.endswith('make'):
                policy.update(dimensions=[dict(name='n',minimum=0)],shapes=dict(values=['n']))
            else:policy['scalar_only']=True
            if name!='live_count':policy['opaque_handles']=dict(owner=handles['other_packet' if name.startswith('other') else 'packet'])
            self.config['subroutines'][name]=policy
        for kind,rank in CASES:
            tag=kind[0]+str(rank)
            dims=['x'+str(i+1) for i in range(rank)]
            self.config['subroutines']['consume_'+tag]=dict(symbol='example_consume_'+tag,
                dimensions=[dict(name=d,minimum=0) for d in dims],shapes=dict(x=dims),
                status_argument='status',invalid_status=1,description='Consume dynamic packets.',shape_contract=True,
                callbacks=dict(func=dict(interface='map_'+tag,
                    signature='real_and_'+('complex_' if kind=='complex' else '')+'array_to_owned_handle',
                    input_rank=rank,context='context',error_status=8,result_handle=handles['packet'])))
        self.config['subroutines']['parent']=copy.deepcopy(self.config['subroutines']['consume_r1'])
        self.config['subroutines']['parent'].update(symbol='example_parent',opaque_handles=dict(owner=handles['packet']))

    def test_metadata_and_policy_validation(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        text=outputs[self.root/'adapter.f90']
        self.assertIn('call example_packet_release(cg_candidate,cg_release_status)',text)
        self.assertIn('cg_owner=cg_candidate',text)
        baseline=copy.deepcopy(self.config)
        bad=(dict(input_rank=True),dict(input_rank=3),dict(error_status=0),dict(result_handle=None),
             dict(result_handle={}),dict(result_handle=dict(type='bad-name',release_symbol='example_packet_release')),
             dict(result_handle=dict(type='packet',release_symbol='missing_release')),
             dict(result_handle=dict(type='other_packet',release_symbol='example_packet_release')))
        for update in bad:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['consume_r1']['callbacks']['func'].update(update)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for value in (source().replace('intent(out) :: owner !! independent','intent(inout) :: owner !! independent',1),
                      source().replace('real(c_double),intent(in) :: x(:) !! unrestricted',
                                       'complex(c_double),intent(in) :: x(:) !! unrestricted',1)):
            self.source.write_text(value,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_transfer(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        counter=self.root/'counter.c'
        counter.write_text('''/* SPDX-License-Identifier: MIT */
/* Test-only instrumentation; no generated or production global state. */
#include <stdatomic.h>
static _Atomic int live;
int fixture_counter(int delta){
 if(delta)atomic_fetch_add_explicit(&live,delta,memory_order_seq_cst);
 return atomic_load_explicit(&live,memory_order_seq_cst);
}
''',encoding='ascii')
        (self.root/'check.py').write_text(PYTHON_CLIENT,encoding='ascii')
        (self.root/'client.c').write_text(C_CLIENT,encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index)
            folder.mkdir()
            obj=folder/'counter.o'
            run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-fPIC','-c',counter,'-o',obj],folder)
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90',obj,'-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',lib],folder)


C_CLIENT='''#include "adapter.h"
#include <stddef.h>
struct context {int calls,fail;};
static int mapping(double t,int n,const double *x,void **owner,void *context){
 struct context *c=(struct context *)context;double values[4];int i,count=(int)t,status;
 c->calls++;for(i=0;i<count;i++)values[i]=t+(n?x[0]:0)+i;
 if(c->fail==2){*owner=NULL;return 0;}
 example_packet_make(count,values,owner,&status);if(status)return status;
 return c->fail ? 17 : 0;
}
int main(void){
 double x[3]={1,2,3},total=-77;int length=-88,status,count;
 struct context c={0,0};void *owner=NULL,*old;
 example_consume_r1(3,2,x,mapping,&c,&total,&length,&status);
 if(status || c.calls!=2 || length!=5 || total!=32)return 1;
 example_live_count(&count,&status);if(status || count)return 2;
 c.calls=0;c.fail=1;total=-77;length=-88;
 example_consume_r1(3,2,x,mapping,&c,&total,&length,&status);
 if(status!=8 || c.calls!=1 || total!=-77 || length!=-88)return 3;
 example_live_count(&count,&status);if(status || count)return 4;
 c.fail=2;c.calls=0;
 example_consume_r1(3,2,x,mapping,&c,&total,&length,&status);
 if(status!=8 || c.calls!=1 || total!=-77 || length!=-88)return 9;
 example_live_count(&count,&status);if(status || count)return 10;
 example_consume_r1(3,2,x,NULL,&c,&total,&length,&status);
 if(status!=1 || total!=-77 || length!=-88)return 11;
 c.fail=0;example_parent(3,2,x,mapping,&c,&owner,&status);if(status || !owner)return 5;
 old=owner;c.fail=1;example_parent(3,2,x,mapping,&c,&owner,&status);
 if(status!=8 || owner!=old)return 6;
 example_live_count(&count,&status);if(status || count!=1)return 7;
 example_packet_release(&owner,&status);if(status || owner)return 8;
 example_live_count(&count,&status);return status || count;
}
'''

PYTHON_CLIENT='''import ctypes as C,gc,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import CallbackFrame
api=Optional(C.CDLL(sys.argv[2]))
def live():return api.live_count().outputs['count']
saved=[];transferred=[]
def mapping(t,x):
 assert not x.flags.writeable and x.flags.f_contiguous
 saved.append(x)
 values=t+x.real.sum()+x.imag.sum()+np.arange(int(t))
 owner=api.packet_make(values).outputs['owner']
 transferred.append(owner)
 return owner
for kind in ('r','c'):
 for rank in (1,2):
  x=np.arange(1,4,dtype=float) if rank==1 else np.arange(1,7,dtype=float).reshape((2,3),order='F')
  if kind=='c':x=x+2j
  result=getattr(api,'consume_'+kind+str(rank))(2,x,mapping)
  assert result.status==0 and result.outputs['length']==5 and live()==0
  assert result.outputs['total']==17+5*(x.real.sum()+x.imag.sum())
  assert all(owner.closed for owner in transferred)
  np.testing.assert_array_equal(saved[-1],x[::-1] if rank==1 else x[::-1,::-1])
  error=KeyboardInterrupt('owned callback')
  def broken(t,x):raise error
  try:getattr(api,'consume_'+kind+str(rank))(2,x,broken)
  except KeyboardInterrupt as caught:assert caught is error
  else:raise AssertionError('lost exception')
  assert live()==0
  calls=[]
  def late_failure(t,x):
   calls.append(t)
   if len(calls)==2:raise error
   return mapping(t,x)
  try:getattr(api,'consume_'+kind+str(rank))(2,x,late_failure)
  except KeyboardInterrupt as caught:assert caught is error
  else:raise AssertionError('lost late exception')
  assert len(calls)==2 and transferred[-1].closed and live()==0
  for bad in (None,3,object()):
   try:getattr(api,'consume_'+kind+str(rank))(2,x,lambda t,x:bad)
   except TypeError:pass
   else:raise AssertionError('invalid result accepted')
  empty=np.empty((0,) if rank==1 else (0,3),dtype=complex if kind=='c' else float)
  assert getattr(api,'consume_'+kind+str(rank))(0,empty,mapping).outputs['length']==1
  assert live()==0
wrong=api.other_make([1]).outputs['owner']
try:api.consume_r1(2,[1],lambda t,x:wrong)
except ValueError:pass
else:raise AssertionError('wrong kind accepted')
assert not wrong.closed and live()==1
wrong.close()
other=Optional(C.CDLL(sys.argv[2]));wrong=other.packet_make([1]).outputs['owner']
try:api.consume_r1(2,[1],lambda t,x:wrong)
except ValueError:pass
else:raise AssertionError('wrong library accepted')
assert not wrong.closed and live()==1
wrong.close()
closed=api.packet_make([1]).outputs['owner'];closed.close()
try:api.consume_r1(2,[1],lambda t,x:closed)
except ValueError:pass
else:raise AssertionError('closed result accepted')
parent=api.parent(2,[1,2],mapping).outputs['owner']
assert not parent.closed and live()==1
parent.close();assert live()==0
try:api.parent(2,[1,2],broken)
except KeyboardInterrupt as caught:assert caught is error
else:raise AssertionError('failed outer owner escaped')
assert live()==0
def nested(t,x):
 r=api.consume_c2(t,np.ones((2,3))*1j,mapping)
 return api.packet_make([r.outputs['total']]).outputs['owner']
assert api.consume_r1(2,[1],nested).status==0 and live()==0
def work(k):
 return api.consume_c2(2,np.full((2,3),k+1j),mapping).outputs['total']
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(work,range(16)))
np.testing.assert_array_equal(results,17+5*(6*np.arange(16)+6))
assert live()==0
gc.collect();assert live()==0
# Invalid raw dimensions/slots are rejected before pointer access or user code.
element=C.c_double(0);pointer=C.pointer(element);null=C.POINTER(C.c_double)()
policy={'type':'packet','release_symbol':'example_packet_release'}
for rank,dims in ((1,(-1,)),(1,(2**30,)),(2,(2**30,2**30))):
 frame=CallbackFrame(api._library);calls=[];slot=C.c_void_p()
 cb=frame.wrap(lambda t,x:calls.append(x),'guard',
  'real_and_complex_array_to_owned_handle',input_rank=rank,result_handle=policy)
 assert cb(0,*dims,pointer,C.pointer(slot),None)==1
 assert isinstance(frame.error,ValueError) and not calls and slot.value is None
 frame.error=None
 assert cb(0,*([0]*rank),null,C.POINTER(C.c_void_p)(),None)==1
 assert isinstance(frame.error,ValueError) and not calls
owner=api.packet_make([1]).outputs['owner']
frame=CallbackFrame(api._library);calls=[]
cb=frame.wrap(lambda t,x:calls.append(x),'guard','real_and_array_to_owned_handle',
 input_rank=1,result_handle=policy)
assert cb(0,0,null,C.pointer(owner._pointer),None)==1 and not calls
assert isinstance(frame.error,ValueError) and not owner.closed
owner.close();assert live()==0
'''

del _Fixture
