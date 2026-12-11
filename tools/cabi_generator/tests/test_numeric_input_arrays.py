# SPDX-License-Identifier: MIT
"""Literal native buffers, mixed optional numeric arrays and required optional outputs."""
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
recursive subroutine summary(x,total,count,status,indices,weights,levels,tensor,empty)
 !! @dimension n = size(x)
 !! @require n >= 0
 !! @dimension p = size(indices)
 !! @require p >= 0
 !! @dimension q = size(weights,2)
 !! @require q >= 0
 !! @dimension z = size(empty)
 !! @require z >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); values; empty is permitted
 real(c_double),intent(out) :: total !! presence-sensitive total
 integer,intent(out),optional :: count !! number of values; 99 on selected native failure
 integer,intent(out) :: status !! zero on success; two for negative indices
 integer,intent(in),optional :: indices(2) !! selected indices
 complex(c_double),intent(in),optional :: weights(2,3) !! selected complex weights
 integer(c_int64_t),intent(in),optional :: levels(:) !! shape (n); selected fixed-width levels
 complex(c_double),intent(in),optional :: tensor(:,:,:,:) !! shape (n,n,n,n); selected tensor
 real(c_double),intent(in),optional :: empty(0) !! zero-extent presence-sensitive input
 total=sum(x)
 status=0
 if(present(count)) count=size(x)
 if(present(indices))then
  if(any(indices<0))then
   total=-90
   status=2
   if(present(count))count=99
   return
  end if
  total=total+100+sum(indices)
 end if
 if(present(weights))total=total+200+sum(real(weights,c_double))+2*sum(aimag(weights))
 if(present(levels))total=total+300+real(sum(levels),c_double)
 if(present(tensor))total=total+400+sum(real(tensor,c_double))+2*sum(aimag(tensor))
 if(present(empty))total=total+500
end subroutine
end module
'''


class NumericInputArrayTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='value count',p='index extent',q='weight columns',z='empty extent',
            x='values',total='presence-sensitive total',count='native count including failure metadata',status='call status',
            indices='selected indices',weights='selected complex weights',levels='selected fixed-width levels',
            tensor='selected complex tensor',empty='selected empty array',use_indices='presence',
            use_weights='presence',use_levels='presence',use_tensor='presence',use_empty='presence')
        self.config['subroutines']=dict(summary=dict(symbol='example_summary',
            dimensions=[dict(name=d,minimum=0) for d in ('n','p','q','z')],
            shapes=dict(x=['n'],indices=['p'],weights=['p','q'],levels=['n'],tensor=['n']*4,empty=['z']),
            status_argument='status',invalid_status=9,description='Exercise optional numeric native buffers.',
            shape_contract=True,recursive_adapter=True,
            optional_arrays={a:'use_'+a for a in ('indices','weights','levels','tensor','empty')},
            explicit_input_shapes=dict(indices=[2],weights=[2,3],empty=[0]),
            required_optional_outputs=['count'],
            integer_kinds=dict(levels=dict(module='iso_c_binding',kind='c_int64_t',bits=64))))

    def test_literal_shapes_numeric_policies_and_required_output_validation(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        text=output[self.root/'adapter.f90']
        for dim,value in (('p',2),('q',3),('z',0)):
            self.assertIn(f'if ({dim} /= {value}_c_int) then',text)
        self.assertIn('integer(c_int64_t), allocatable :: cg_optional_levels',text)
        self.assertIn('complex(cg_kind), allocatable :: cg_optional_weights',text)
        self.assertIn('weights=cg_optional_weights',text)
        self.assertLess(text.index('if (use_weights == 1_c_int) then'),text.index('cg_complex_weights=cmplx'))
        baseline=copy.deepcopy(self.config)
        bad=(None,[],{},dict(x=[2]),dict(indices=[3]),dict(indices=[True]),dict(indices=[-1]),
             dict(indices=[2**31]),dict(indices=[]),dict(indices=[2]*16),dict(status=[2]))
        for mapping in bad:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['summary']['explicit_input_shapes']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        for value in (None,{},[],['total'],['status'],['indices'],['count','count']):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['summary']['required_optional_outputs']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.config['subroutines']['summary']['shapes']['weights']=['p','p']
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        self.source.write_text(SOURCE.replace('indices(2)','indices(3)'),encoding='ascii')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_presence_and_failure_metadata(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c';client.write_text(CLIENT,encoding='ascii')
        check=self.root/'check.py';check.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',target],folder);run([target],folder)
            run(['python',check,self.root/'python',lib],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_flat_rank_fifteen_optional_complex_input(self):
        extent=','.join([':']*15);shape=','.join(['n']*15);first=','.join(['1']*15)
        source=SOURCE.replace('complex(c_double),intent(in),optional :: tensor(:,:,:,:) !! shape (n,n,n,n); selected tensor',
            'complex(c_double),intent(in),optional :: &\n tensor('+extent+') !! shape ('+shape+'); selected tensor')
        source=source.replace('if(present(tensor))total=total+400+sum(real(tensor,c_double))+2*sum(aimag(tensor))',
            'if(present(tensor))then\n total=total+400\n if(size(tensor)>0)total=total+ &\n'+
            '  real(tensor('+first+'),c_double)+2*aimag(tensor('+first+'))\nend if')
        self.source.write_text(source,encoding='ascii')
        self.config['subroutines']['summary']['shapes']['tensor']=['n']*15
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'flat.c'
        client.write_text('''#include "adapter.h"
int main(void){double x[1]={1},w[12]={0},t[2]={2,3},empty[1]={0},total;
int indices[2]={0},count,status;int64_t levels[1]={0};
example_summary(1,2,3,0,x,&total,&count,&status,0,indices,0,w,0,levels,1,t,0,empty);
if(status || total!=409 || count!=1)return 1;
example_summary(0,2,3,0,x,&total,&count,&status,0,indices,0,w,0,levels,1,t,0,empty);
return status || total!=400 || count!=0;}
''',encoding='ascii')
        check=self.root/'flat.py'
        check.write_text('''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for n in (0,1):
 value=api.summary(np.ones(n),tensor=np.full((n,)*15,2+3j))
 assert value.status==0 and value.outputs['count']==n and value.outputs['total']==400+9*n
 value=api.summary(np.ones(n))
 assert value.status==0 and value.outputs['total']==n
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('flat.dll' if __import__('os').name=='nt' else 'flat.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',target],folder);run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


CLIENT='''/* SPDX-License-Identifier: MIT */
#include "adapter.h"
#include <stdint.h>
#include <math.h>
int main(void){
 double x[2]={1,2},weights[12],tensor[32],empty[1]={0},total;
 int indices[2]={1,2},status,count;
 int64_t levels[2]={INT64_C(1099511627776),INT64_C(1099511627777)};
 for(int i=0;i<6;i++){weights[2*i]=1;weights[2*i+1]=2;}
 for(int i=0;i<16;i++){tensor[2*i]=1;tensor[2*i+1]=2;}
 for(int n=0;n<=2;n+=2)for(int mask=0;mask<32;mask++){
  int a=mask&1,b=(mask>>1)&1,c=(mask>>2)&1,d=(mask>>3)&1,e=(mask>>4)&1;
  example_summary(n,2,3,0,x,&total,&count,&status,a,indices,b,weights,c,levels,d,tensor,e,empty);
  double expected=(n?3.:0.)+103*a+230*b+c*(300.+(n?2199023255553.:0.))+d*(400.+(n?80.:0.))+500*e;
  if(status || total!=expected || count!=n)return 1;
 }
 total=-71;count=-72;
 example_summary(2,1,3,0,x,&total,&count,&status,0,indices,0,weights,0,levels,0,tensor,0,empty);
 if(status!=9 || total!=-71 || count!=-72)return 2;
 example_summary(2,2,3,0,x,&total,&count,&status,0,indices,2,weights,0,levels,0,tensor,0,empty);
 if(status!=9 || total!=-71 || count!=-72)return 3;
 indices[0]=-1;
 example_summary(2,2,3,0,x,&total,&count,&status,1,indices,0,weights,0,levels,0,tensor,0,empty);
 if(status!=2 || total!=-90 || count!=99)return 4;
 for(int i=0;i<12;i++)weights[i]=NAN;
 example_summary(2,2,3,0,x,&total,&count,&status,0,indices,0,weights,0,levels,0,tensor,0,empty);
 return status || total!=3 || count!=2;
}
'''


PYTHON='''import ctypes as C,sys,itertools
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for n in (0,2):
 x=np.arange(1,n+1,dtype=float)
 arrays=[np.array([1,2]),np.full((2,3),1+2j),np.arange(n,dtype=np.int64)+2**40,
         np.full((n,n,n,n),1+2j),np.empty(0)]
 for flags in itertools.product((False,True),repeat=5):
  inputs=[a if flag else None for a,flag in zip(arrays,flags)]
  value=api.summary(x,*inputs)
  expected=sum(x)+103*flags[0]+230*flags[1]+flags[2]*(300+(2**41+1 if n else 0))
  expected+=flags[3]*(400+(80 if n else 0))+500*flags[4]
  assert value.status==0 and value.outputs['count']==n and value.outputs['total']==expected
for indices in ([1],np.ones((1,2),dtype=int)):
 try:api.summary([1,2],indices=indices)
 except ValueError:pass
 else:raise AssertionError('fixed extent/rank mismatch accepted')
try:api.summary([1,2],weights=np.zeros((2,4),complex))
except ValueError:pass
else:raise AssertionError('fixed matrix extent mismatch accepted')
try:api.summary([1],empty=[0.])
except ValueError:pass
else:raise AssertionError('fixed empty extent mismatch accepted')
bad=api.summary([1,2],indices=[-1,2])
assert bad.status==2 and bad.outputs['count']==99 and bad.outputs['total']==-90
def work(k):
 value=api.summary([k,k+1],indices=[1,2],weights=np.full((2,3),1+2j),levels=np.array([2**40,2**40+1],dtype='>i8'))
 assert value.status==0 and value.outputs['total']==2*k+1+103+230+300+2**41+1
 return k
with ThreadPoolExecutor(max_workers=4) as pool:assert list(pool.map(work,range(16)))==list(range(16))
'''


del _Fixture
