# SPDX-License-Identifier: MIT
"""Portable mapped logical arrays, ranks, presence, metadata and C/Python buffers."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


class LogicalArrayOutputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.configure(2)

    def configure(self,rank):
        colons=','.join([':']*rank);shape=','.join(['n']*rank)
        source=f'''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: classify
contains
recursive subroutine classify(x,failed,required,status,detail,promoted)
 !! @dimension n = size(x,1)
 !! @require n >= 0
 real(c_double),intent(in) :: x({colons}) !! shape ({shape}); classification values
 integer,intent(in) :: failed !! 1 forces failure after defining results
 logical,intent(out) :: required({colons}) !! shape ({shape}); positive entries
 integer,intent(out) :: status !! 0 success; 2 forced failure
 logical,intent(out),optional :: detail({colons}) !! shape ({shape}); negative entries
 logical,intent(out),optional :: promoted({colons}) !! shape ({shape}); zero entries
 required=x>0
 if(present(detail))detail=x<0
 if(present(promoted))promoted=x==0
 status=0
 if(failed==1)status=2
end subroutine
end module
'''
        self.source.write_text(source,encoding='ascii')
        self.config['argument_docs']=dict(n='extent of every axis',x='values',failed='failure switch',
            required='positive entries',detail='negative entries',promoted='zero entries',
            status='call status',want_detail='0 absent; 1 present')
        self.config['outputs']['shape_documentation']='shapes.md'
        self.config['subroutines']=dict(classify=dict(symbol='example_classify',
            dimensions=[dict(name='n',minimum=0)],
            shapes={a:['n']*rank for a in ('x','required','detail','promoted')},
            status_argument='status',invalid_status=9,output_error_status=3,
            description='Classify into mapped logical arrays.',shape_contract=True,recursive_adapter=True,
            logical_outputs={a:{'false':-7,'true':12} for a in ('required','detail','promoted')},
            optional_outputs={'detail':'want_detail'},required_optional_outputs=['promoted']))
        self.policy['array_groups']['optional']['defaults']={'classify':{'want_detail':0}}

    def test_metadata_shapes_and_rejections(self):
        for rank in (1,2,3,15):
            self.configure(rank);output=generate.generate(self.config,self.root)
            self.assertEqual(output,generate.generate(self.config,self.root))
            record=json.loads(output[self.root/'coverage.json'])['procedures'][0]
            self.assertEqual(len(record['shapes']['required']),rank)
            self.assertEqual(record['logical_outputs']['required'],{'false':-7,'true':12})
            self.assertIn('NumPy boolean array',output[self.root/'shapes.md'])
        self.configure(2);baseline=self.source.read_text();base=copy.deepcopy(self.config)
        for before,after in (('logical,intent(out) :: required','logical,intent(inout) :: required'),
                             ('logical,intent(out) :: required','logical(kind=4),intent(out) :: required'),
                             ('required(:,:)', 'required(2,2)'),
                             ('required(:,:)', 'required(0:,0:)'),
                             ('required(:,:)', 'required('+','.join([':']*16)+')')):
            self.source.write_text(baseline.replace(before,after),encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(baseline,encoding='ascii')
        for value in (None,0,-1,True,2147483648):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['classify']['output_error_status']=value
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=base
        del self.config['subroutines']['classify']['output_error_status']
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        for rank in (1,2,3,15):
            self.configure(rank)
            outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
            for path,text in outputs.items():
                path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
            count=2**rank
            client=self.root/'client.c'
            client.write_text('''#include "adapter.h"
#include <stdlib.h>
#include <limits.h>
int main(void){
 const int count=COUNT;
 double *x=(double *)calloc((size_t)count,sizeof(double));
 int *a=(int *)calloc((size_t)count,sizeof(int));
 int *b=(int *)calloc((size_t)count,sizeof(int));
 int *c=(int *)calloc((size_t)count,sizeof(int));
 int status;
 if(!x || !a || !b || !c)return 10;
 for(int i=0;i<count;i++)x[i]=i%3-1;
 for(int failed=0;failed<2;failed++)for(int want=0;want<2;want++){
  for(int i=0;i<count;i++)a[i]=b[i]=c[i]=-71;
  example_classify(2,x,failed,a,&status,want,b,c);
  if(status!=2*failed)return 1;
  for(int i=0;i<count;i++){
   if(a[i]!=(x[i]>0?12:-7) || c[i]!=(x[i]==0?12:-7))return 2;
   if(b[i]!=((want && !failed)?(x[i]<0?12:-7):-71))return 3;
  }
 }
 a[0]=b[0]=c[0]=-71;
 example_classify(-1,x,0,a,&status,1,b,c);
 if(status!=9 || a[0]!=-71 || b[0]!=-71 || c[0]!=-71)return 4;
 example_classify(2,x,0,a,&status,2,b,c);
 if(status!=9 || a[0]!=-71)return 5;
 example_classify(0,x,0,a,&status,1,b,c);
 if(status || a[0]!=-71 || b[0]!=-71 || c[0]!=-71)return 6;
 OVERFLOW
 free(x);free(a);free(b);free(c);return 0;
}
'''.replace('COUNT',str(count)).replace('OVERFLOW',
                f'example_classify({2**(31//rank+1)},x,0,a,&status,1,b,c); if(status!=9 || a[0]!=-71)return 7;'
                if rank>1 else ''),encoding='ascii')
            check=self.root/'check.py'
            check.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]));rank=int(sys.argv[3])
for n in (0,1,2):
 x=(np.arange(n**rank)%3-1.).reshape((n,)*rank,order='F')
 for failed in (0,1):
  for want in (0,1):
   buffers={a:np.full(x.shape,-71,dtype=np.int32,order='F') for a in ('required','detail','promoted')}
   result=api.classify(x,failed,want_detail=want,out=buffers)
   assert result.status==failed*2
   for key,truth in (('required',x>0),('promoted',x==0)):
    assert result.outputs[key].dtype==np.bool_
    np.testing.assert_array_equal(result.outputs[key],truth)
    np.testing.assert_array_equal(buffers[key],np.where(truth,12,-7))
   if not want or failed:
    assert result.outputs['detail'] is None
    np.testing.assert_array_equal(buffers['detail'],-71)
   else:
    np.testing.assert_array_equal(result.outputs['detail'],x<0)
    np.testing.assert_array_equal(buffers['detail'],np.where(x<0,12,-7))
def work(k):return bool(api.classify(np.full((1,)*rank,k-2),0).outputs['required'].item())
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(work,range(12)))==[k>2 for k in range(12)]
''',encoding='ascii')
            for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
                folder=self.root/(str(rank)+'-'+label);folder.mkdir()
                lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
                run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                     self.source,self.root/'adapter.f90','-o',lib],folder)
                for compiler,standard in (('gcc','c11'),('g++','c++11')):
                    if shutil.which(compiler):
                        target=folder/(compiler+'.exe')
                        run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                             client,lib,'-o',target],folder);run([target],folder)
                run(['python',check,self.root/'python',lib,str(rank)],folder)


del _Fixture
