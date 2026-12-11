# SPDX-License-Identifier: MIT
"""Independent optional output presence, caller canaries and Python conventions."""
import copy
import itertools
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE='''module example_optional
use iso_c_binding,only:c_double,c_int64_t
implicit none
private
public :: produce,scalar_result,high
abstract interface
 subroutine mapper(x,y)
 import c_double
 implicit none
 real(c_double),intent(in) :: x(:) !! unrestricted input vector
 real(c_double),intent(out) :: y(:) !! output vector, same size as x
 end subroutine
end interface
contains
recursive subroutine produce(x,mode,fun,total,status,mean,count,values,pairs,indices,cube,location)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input values, including empty
 integer,intent(in) :: mode !! 1 native failure after writes; otherwise success
 procedure(mapper) :: fun !! synchronous mapping
 real(c_double),intent(out) :: total !! ordinary result with presence-sensitive behavior
 integer,intent(out) :: status !! zero success; 2 native failure
 real(c_double),intent(in),optional :: mean(:) !! shape (n); optional input
 integer,intent(out),optional :: count !! input length
 real(c_double),intent(out),optional :: values(:) !! shape (n); mapped values
 complex(c_double),intent(out),optional :: pairs(:,:) !! shape (n,n); component transport
 integer(c_int64_t),intent(out),optional :: indices(:) !! shape (n); fixed-width integers
 real(c_double),intent(out),optional :: cube(:,:,:) !! shape (n,n,n); mapped sum
 real(c_double),intent(out),optional :: location !! mapped sum
 real(c_double) :: y(size(x))
 call fun(x,y)
 total=sum(y)
 if(present(mean)) total=total+1000+sum(mean)
 if(present(count)) then
  count=size(x)
  total=total+10
 end if
 if(present(values)) then
  values=y
  total=total+20
 end if
 if(present(pairs)) then
  pairs=cmplx(sum(y),-sum(y),kind=c_double)
  total=total+40
 end if
 if(present(indices)) then
  indices=2147483648_c_int64_t
  total=total+80
 end if
 if(present(cube)) then
  cube=sum(y)
  total=total+160
 end if
 if(present(location)) then
  location=sum(y)
  total=total+320
 end if
 status=0
 if(mode==1) status=2
end subroutine
recursive subroutine scalar_result(value)
 real(c_double),intent(out),optional :: value !! presence-controlled scalar
 if(present(value)) value=42
end subroutine
recursive subroutine high(x,tensor,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input vector
 complex(c_double),intent(out),optional :: &
  tensor(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n,n,n,n,n,n,n,n,n,n,n,n,n,n,n); optional tensor
 integer,intent(out) :: status !! zero on native success
 if(present(tensor)) tensor=cmplx(sum(x),-sum(x),kind=c_double)
 status=0
end subroutine
end module
'''


OUTPUTS=('count','values','pairs','indices','cube','location')


class OptionalOutputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='input extent',x='input vector',mode='failure switch',
            total='presence-sensitive result',status='call status',fun='mapping',context='borrowed context',
            mean='optional input',use_mean='input presence',count='input length',values='mapped values',
            pairs='complex sum',indices='fixed-width indices',cube='rank-three sum',location='scalar sum',
            value='scalar output',tensor='rank-fifteen output',want_value='scalar selection',want_tensor='tensor selection',
            **{'want_'+a:'0 absent; 1 present' for a in OUTPUTS})
        base=dict(dimensions=[],shapes={},status_argument='status',invalid_status=1,description='Optional outputs.',
                  output_error_status=3,shape_contract=True)
        main=dict(base,symbol='example_produce',dimensions=[dict(name='n',minimum=0)],
            shapes=dict(x=['n'],mean=['n'],values=['n'],pairs=['n','n'],indices=['n'],cube=['n','n','n']),
            optional_outputs={arg:'want_'+arg for arg in OUTPUTS},optional_arrays=dict(mean='use_mean'),
            integer_kinds=dict(indices=dict(module='iso_c_binding',kind='c_int64_t',bits=64)),
            callbacks=dict(fun=dict(interface='mapper',signature='real_vector_to_real_vector',context='context',error_status=8)))
        scalar=dict(base,symbol='example_scalar',scalar_only=True,synthetic_status=True,
                    optional_outputs=dict(value='want_value'))
        high=dict(base,symbol='example_high',dimensions=[dict(name='n',minimum=0)],
                  shapes=dict(x=['n'],tensor=['n']*15),optional_outputs=dict(tensor='want_tensor'))
        self.config['subroutines']=dict(produce=main,scalar_result=scalar,high=high)
        self.policy['array_groups']['optional']['defaults']={
            'produce':{'want_'+a:0 for a in OUTPUTS},'scalar_result':dict(want_value=0),'high':dict(want_tensor=0)}

    def test_metadata_and_rejected_policies(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        code=output[self.root/'adapter.f90']
        self.assertIn('count=cg_optional_out_0',code)
        self.assertIn('integer, allocatable :: cg_optional_out_0',code)
        self.assertIn('cg_optional_out_2',code)
        self.assertNotIn('complex(cg_kind), allocatable :: cg_complex_pairs',code)
        baseline=copy.deepcopy(self.config)
        bad=(None,[],{},dict(missing='want_x'),dict(count='x'),dict(count='status'),
             dict(count='cg_bad'),dict(count='choice',location='choice'),dict(x='want_x'),
             dict(status='want_status'),dict(fun='want_fun'),dict(mean='want_mean'),dict(total='want_total'))
        for mapping in bad:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['produce']['optional_outputs']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for value in (0,True,-1,2**31):
            self.config['subroutines']['produce']['output_error_status']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_presence_and_failure(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',library,'-o',target],folder);run([target],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


CLIENT='''/* SPDX-License-Identifier: MIT */
#include "adapter.h"
#include <stdint.h>
#include <stddef.h>
struct context {int calls,fail;};
static int mapping(int n,const double *x,int m,double *y,void *context){
 struct context *c=(struct context *)context;int i;c->calls++;
 if(n!=m)return 1;
 for(i=0;i<n;i++)y[i]=2*x[i];
 return c->fail?17:0;
}
int main(void){
 struct context c={0,0};double x[2]={1,2},mean[2]={3,4},total,values[2],pairs[8],cube[8],location;
 int count,status,mask,i,flags[6];int64_t indices[2];
 for(mask=0;mask<64;mask++){
  for(i=0;i<6;i++)flags[i]=(mask>>i)&1;
  count=-71;location=-72;values[0]=-73;pairs[0]=-74;indices[0]=-75;cube[0]=-76;
  example_produce(2,x,0,mapping,&c,&total,&status,0,mean,
   flags[0],&count,flags[1],values,flags[2],pairs,flags[3],indices,flags[4],cube,flags[5],&location);
  if(status || total!=6+10*flags[0]+20*flags[1]+40*flags[2]+80*flags[3]+160*flags[4]+320*flags[5])return 1;
  if(count!=(flags[0]?2:-71) || location!=(flags[5]?6:-72) || values[0]!=(flags[1]?2:-73))return 2;
  if(pairs[0]!=(flags[2]?6:-74) || indices[0]!=(flags[3]?INT64_C(2147483648):-75) || cube[0]!=(flags[4]?6:-76))return 3;
 }
 for(i=0;i<3;i++){
  count=-71;location=-72;values[0]=-73;pairs[0]=-74;indices[0]=-75;cube[0]=-76;total=-77;
  c.fail=i==2;c.calls=0;
  example_produce(2,x,i==1?1:0,mapping,&c,&total,&status,0,mean,
   i==0?2:1,&count,1,values,1,pairs,1,indices,1,cube,1,&location);
  if(status!=(i==0?1:i==1?2:8) || count!=-71 || location!=-72 || values[0]!=-73 || pairs[0]!=-74 || indices[0]!=-75 || cube[0]!=-76)return 4;
  if(c.calls!=(i==0?0:1))return 5;
 }
 location=-71;example_scalar(0,&location,&status);if(status || location!=-71)return 6;
 example_scalar(1,&location,&status);if(status || location!=42)return 7;
 pairs[0]=-71;example_high(1,x,0,pairs,&status);if(status || pairs[0]!=-71)return 8;
 example_high(1,x,1,pairs,&status);if(status || pairs[0]!=1 || pairs[1]!=-1)return 9;
 return 0;
}
'''


PYTHON='''import ctypes as C,sys,itertools
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]));names=('count','values','pairs','indices','cube','location')
for n in (2,0):
 x=np.arange(1,n+1,dtype=float);s=2*x.sum()
 for flags in itertools.product((0,1),repeat=6):
  result=api.produce(x,0,lambda x:2*x,**dict(zip(('want_'+a for a in names),flags)))
  assert result.status==0 and result.outputs['total']==s+sum(f*v for f,v in zip(flags,(10,20,40,80,160,320)))
  for name,selected in zip(names,flags):
   value=result.outputs[name]
   if not selected:assert value is None
   elif name=='count':assert value==n
   elif name=='location':assert value==s
   elif name=='values':np.testing.assert_array_equal(value,2*x)
   elif name=='pairs':np.testing.assert_array_equal(value,np.full((n,n),s-1j*s))
   elif name=='indices':np.testing.assert_array_equal(value,2147483648)
   else:np.testing.assert_array_equal(value,s)
 result=api.produce(x,0,lambda x:2*x,mean=np.ones(n))
 assert result.outputs['total']==s+1000+n
error=KeyboardInterrupt('optional output')
def broken(x):raise error
out=dict(values=np.full(2,-71.),pairs=np.full((2,2),-72+0j,order='F'),
         indices=np.full(2,-73,dtype=np.int64),cube=np.full((2,2,2),-74.,order='F'))
for flags,mode,fun in ((dict.fromkeys(('want_'+a for a in names),0),0,lambda x:2*x),
                       (dict.fromkeys(('want_'+a for a in names),1),1,lambda x:2*x),
                       (dict.fromkeys(('want_'+a for a in names),1),0,broken)):
 try:result=api.produce([1,2],mode,fun,out=out,**flags)
 except KeyboardInterrupt as caught:assert fun is broken and caught is error
 else:
  assert fun is not broken
  for name in names:assert result.outputs[name] is None
 for name,value in out.items():np.testing.assert_array_equal(value,dict(values=-71,pairs=-72,indices=-73,cube=-74)[name])
assert api.scalar_result().outputs['value'] is None
assert api.scalar_result(1).outputs['value']==42
for n in (0,1):
 assert api.high(np.ones(n)).outputs['tensor'] is None
 value=api.high(np.ones(n),1).outputs['tensor']
 assert value.shape==(n,)*15
 np.testing.assert_array_equal(value,np.full((n,)*15,n-1j*n))
for invalid in (2,-1):
 try:api.high([1],invalid)
 except ValueError:pass
 else:raise AssertionError('invalid presence accepted')
def work(k):return api.produce([k],0,lambda x:2*x,want_count=1,want_location=1).outputs['location']
with ThreadPoolExecutor(max_workers=4) as pool:np.testing.assert_array_equal(list(pool.map(work,range(12))),2*np.arange(12))
def nested(x):return np.full(x.shape,work(3))
assert api.produce([1,2],0,nested,want_values=1).outputs['total']==32
'''

del _Fixture
