# SPDX-License-Identifier: MIT
"""Independent affine extents and rank-four numeric transport, without SciFort."""
import copy
import shutil
import unittest

import test_optional_arrays as fixtures
from test_generator import run
import generate

SOURCE = '''module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: transform
contains
subroutine transform(nt,x,mode,y,status)
 !! @dimension count = size(x,1)
 !! @dimension b = size(x,2)
 !! @dimension c = size(x,3)
 !! @dimension d = size(x,4)
 !! @require count >= 1
 !! @require b >= 0
 !! @require c >= 0
 !! @require d >= 0
 integer,intent(in) :: nt !! requested half-width
 DTYPE,intent(in) :: x(:,:,:,:) !! shape (count,b,c,d); input tensor
 integer,intent(in) :: mode !! failure injection
 DTYPE,allocatable,intent(out) :: y(:,:,:,:) !! shape (count,b,c,d); doubled tensor
 integer,intent(out) :: status !! zero on success
 status=0
 if(mode==1) then
  status=2
  return
 end if
 if(mode==2) return
 allocate(y(0:2*nt,0:size(x,2)-1,0:size(x,3)-1,0:size(x,4)-1))
 y=2*x
end subroutine
end module
'''


class RankFourAffineTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    def setUp(self):
        super().setUp()
        self.source.write_text(SOURCE.replace('DTYPE','real(c_double)'),encoding='ascii')
        self.config['argument_docs']=dict(count='odd width',b='second extent',c='third extent',
            d='fourth extent',nt='half-width',x='input',y='output',mode='failure injection',status='status')
        self.config['subroutines']=dict(transform=dict(symbol='example_transform',
            dimensions=[dict(name=v,minimum=1 if v=='count' else 0) for v in ('count','b','c','d')],
            shapes=dict(x=['count','b','c','d'],y=['count','b','c','d']),
            status_argument='status',invalid_status=1,description='Double a tensor.',shape_contract=True,
            allocatable_outputs=['y'],output_error_status=3,
            dimension_inputs={'count':{'argument':'nt','multiplier':2,'offset':1}}))

    def test_invalid_affine_policies(self):
        baseline=copy.deepcopy(self.config)
        for bad in (0,-1,True,1.5,2**31,'2'):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['transform']['dimension_inputs']['count']['multiplier']=bad
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_real_integer_complex_clients(self):
        for category,dtype in [('real','real(c_double)'),('integer','integer'),('complex','complex(c_double)')]:
            self.source.write_text(SOURCE.replace('DTYPE',dtype),encoding='ascii')
            outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
            for path,text in outputs.items():
                path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
            scalar='int' if category=='integer' else 'double'
            count=24 if category=='complex' else 12
            client=self.root/'client.c'
            client.write_text('''#include "adapter.h"
#include <limits.h>
int main(void) {
 TYPE x[COUNT],y[COUNT]; int status;
 for(int i=0;i<COUNT;i++){x[i]=i+1;y[i]=99;}
 example_transform(3,2,1,2,1,x,0,y,&status);
 if(status || y[COUNT-1]!=2*COUNT) return 1;
 y[0]=99;
 example_transform(2,2,1,2,1,x,0,y,&status);
 if(status!=1 || y[0]!=99) return 2;
 example_transform(INT_MAX,2,1,2,INT_MAX,x,0,y,&status);
 if(status!=1 || y[0]!=99) return 3;
 example_transform(1,2,1,2,INT_MIN,x,0,y,&status);
 if(status!=1 || y[0]!=99) return 4;
 for(int mode=1;mode<=2;mode++) {
  example_transform(3,2,1,2,1,x,mode,y,&status);
  if(status!=(mode==1?2:3) || y[0]!=99) return 5;
 }
 return 0;
}
'''.replace('TYPE',scalar).replace('COUNT',str(count)),encoding='ascii')
            script=self.root/'check.py'
            script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
dtype={'real':np.float64,'integer':np.intc,'complex':np.complex128}[sys.argv[3]]
x=np.arange(12).reshape(3,2,1,2).astype(dtype)
if sys.argv[3]=='complex':x=x+1j*(x+10)
for a in (x,np.asfortranarray(x),x[:,::-1,:,:],x.astype(x.dtype.newbyteorder('>'))):
 out=np.empty(x.shape,dtype=dtype,order='F')
 r=api.transform(1,a,0,out={'y':out})
 assert r.status==0 and r.outputs['y'] is out
 np.testing.assert_array_equal(out,2*a)
 for mode in (1,2):
  out.fill(99)
  assert api.transform(1,a,mode,out={'y':out}).status==(2 if mode==1 else 3)
  np.testing.assert_array_equal(out,99)
assert api.transform(0,np.empty((1,0,2,3),dtype=dtype),0).outputs['y'].shape==(1,0,2,3)
for n in (-1,2**31-1):
 try:api.transform(n,x,0)
 except ValueError:pass
 else:raise AssertionError(n)
''',encoding='ascii')
            for index,flags in enumerate((['-O0','-g','-fcheck=all','-ftrapv'],['-O3'])):
                folder=self.root/(category+str(index));folder.mkdir()
                lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
                run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
                exe=folder/'client.exe'
                run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder)
                run([exe],folder);run(['python',script,self.root/'python',lib,category],folder)
            if shutil.which('g++'):
                run(['g++','-std=c++11','-Wall','-Wextra','-Werror','-I',self.root,'-fsyntax-only',client],self.root)
