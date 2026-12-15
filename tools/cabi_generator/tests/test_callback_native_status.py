# SPDX-License-Identifier: MIT
"""Trailing native callback status with unchanged C array callback transport."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


def source():
    lines=['module example_optional','use iso_c_binding,only:c_double','implicit none','private',
           'public :: apply_real,apply_complex','abstract interface']
    for category in ('real','complex'):
        lines += [f'subroutine map_{category}(x,y,diagnostic)','import c_double',
                  f'{category}(c_double),intent(in) :: x(:,:) !! unrestricted input array',
                  f'{category}(c_double),intent(out) :: y(:,:) !! requested output array',
                  'integer,intent(out) :: diagnostic !! zero success; configured failure otherwise','end subroutine']
    lines += ['end interface','contains']
    for category in ('real','complex'):
        metric='sum(y)' if category=='real' else 'sum(real(y,c_double))+sum(aimag(y))'
        lines += [f'recursive subroutine apply_{category}(x,failed,func,y,total,status)',
                  '!! @dimension n = size(x,1)','!! @require n >= 0',
                  f'{category}(c_double),intent(in) :: x(:,:) !! shape (n,n); input values',
                  'integer,intent(in) :: failed !! expected foreign failure, 0 or 1',
                  f'procedure(map_{category}) :: func !! mapping with native status',
                  f'{category}(c_double),intent(out) :: y(:,:) !! shape (n,n); mapped values',
                  'real(c_double),intent(out) :: total !! sum over successful calls',
                  'integer,intent(out) :: status !! native call status',
                  'integer :: observed,i','total=0','do i=1,2','call func(x,y,observed)',
                  'if(failed==1)then',' if(observed/=8)error stop 11',
                  'else',' if(observed/=0)error stop 12','end if',
                  'if(observed/=0)then',' status=2',' return','end if',f'total=total+{metric}',
                  'end do','status=0','end subroutine']
    return '\n'.join(lines+['end module',''])


class CallbackNativeStatusTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(source(),encoding='ascii')
        self.config['argument_docs']=dict(n='extent',x='values',failed='expected failure',
            func='mapping',y='mapped values',total='sum',status='status',context='borrowed context')
        self.config['subroutines']={}
        for category in ('real','complex'):
            self.config['subroutines']['apply_'+category]=dict(symbol='example_apply_'+category,
                dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n','n'],y=['n','n']),
                status_argument='status',invalid_status=1,shape_contract=True,description='Map with native status.',
                callbacks=dict(func=dict(interface='map_'+category,signature='arrays_to_arrays',
                    context='context',error_status=8,native_status_argument='diagnostic',
                    arguments=[dict(category=category,rank=2,intent=intent) for intent in ('in','out')])))

    def test_metadata_and_rejected_native_status_contracts(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        report=json.loads(output[self.root/'coverage.json'])
        self.assertEqual(report['procedures'][0]['callbacks']['func']['native_status_argument'],'diagnostic')
        baseline=copy.deepcopy(self.config);text=source()
        for value in (None,False,1,'missing','x','y'):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['apply_real']['callbacks']['func']['native_status_argument']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for before,after in (('integer,intent(out) :: diagnostic','integer,intent(in) :: diagnostic'),
                             ('integer,intent(out) :: diagnostic','logical,intent(out) :: diagnostic'),
                             ('integer,intent(out) :: diagnostic','integer(kind=8),intent(out) :: diagnostic'),
                             (':: diagnostic !!',':: diagnostic(:) !!'),
                             ('map_real(x,y,diagnostic)','map_real(x,diagnostic,y)')):
            self.source.write_text(text.replace(before,after),encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(text,encoding='ascii')
        del self.config['subroutines']['apply_real']['callbacks']['func']['native_status_argument']
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text("""#include "adapter.h"
#include <math.h>
struct context {int fail,count,z;};
static int mapping(int n,int m,const double*x,int p,int q,double*y,void*ctx){
 struct context*c=(struct context*)ctx;c->count++;
 if(n!=p || m!=q)return 4;
 for(int i=0;i<n*m*c->z;i++)y[i]=2*x[i];
 return c->fail?3:0;
}
int main(void){
 double x[8]={1,.5,2,.5,3,.5,4,.5},y[8],total;int status;
 for(int z=1;z<=2;z++)for(int n=0;n<=2;n+=2)for(int failed=0;failed<=1;failed++){
  struct context ctx={failed,0,z};for(int i=0;i<8;i++)y[i]=-71;total=-72;
  if(z==1)example_apply_real(n,x,failed,mapping,&ctx,y,&total,&status);
  else example_apply_complex(n,x,failed,mapping,&ctx,y,&total,&status);
  if(status!=(failed?8:0) || ctx.count!=(failed?1:2))return 1;
  if(failed){for(int i=0;i<8;i++)if(y[i]!=-71)return 2;if(total!=-72)return 3;}
  else{
   double expected=0;for(int i=0;i<n*n*z;i++){if(y[i]!=2*x[i])return 4;expected+=4*x[i];}
   if(total!=expected)return 5;
  }
 }
 return 0;
}
""",encoding='ascii')
        check=self.root/'check.py'
        check.write_text("""import ctypes as C,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
if os.name=='nt':_dll=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
for complex_values in (False,True):
 method=api.apply_complex if complex_values else api.apply_real
 for n in (0,2):
  x=np.arange(n*n,dtype=float).reshape(n,n,order='F')
  if complex_values:x=x+1j
  saved=[]
  def mapping(values):
   assert not values.flags.writeable
   saved.append(values)
   return 2*values
  result=method(x,0,mapping)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['y'],2*x)
  assert len(saved)==2
  error=KeyboardInterrupt('native callback status')
  def failed(values):raise error
  out=np.full(x.shape,-71,dtype=x.dtype,order='F')
  try:method(x,1,failed,out={'y':out})
  except KeyboardInterrupt as caught:assert caught is error
  else:raise AssertionError('exception lost')
  np.testing.assert_array_equal(out,-71)
def work(k):return api.apply_real(np.full((2,2),k),0,lambda x:2*x).outputs['total']
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(work,range(12)))==[16*k for k in range(12)]
assert api.apply_real(np.ones((2,2)),0,lambda x:np.full(x.shape,work(2))).status==0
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
