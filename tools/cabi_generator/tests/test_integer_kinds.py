# SPDX-License-Identifier: MIT
"""Fixed-width integer transport, boundary validation and ABI declarations."""
import copy
import shutil
import unittest
import test_optional_arrays as fixtures
from test_generator import run
import generate

SOURCE = '''module example_optional
use iso_c_binding, only: c_double
use iso_fortran_env, only: int32, int64
implicit none
private
public :: transport
contains
subroutine transport(x, value, small, y, returned, narrow, status)
 !! @dimension n = size(x,1)
 !! @dimension m = size(x,2)
 !! @require n >= 0
 !! @require m >= 1
 integer(int64), intent(in) :: x(:,:) !! shape (n,m); exact signed values
 integer(int64), intent(in) :: value !! exact signed scalar
 integer(int32), intent(in) :: small !! exact int32 scalar
 integer(int64), intent(out) :: y(:,:) !! shape (n,m); exact copied values
 integer(int64), intent(out) :: returned !! copied scalar
 integer(int32), intent(out) :: narrow !! copied int32 scalar
 integer, intent(out) :: status !! call status
 y=x
 returned=value
 narrow=small
 status=0
end subroutine
end module
'''


class IntegerKindTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    def setUp(self):
        super().setUp()
        self.source.write_text(SOURCE, encoding='ascii')
        kinds = {a: dict(module='iso_fortran_env', kind=kind, bits=bits)
                 for args, kind, bits in [(('x','value','y','returned'),'int64',64),
                                          (('small','narrow'),'int32',32)] for a in args}
        self.config['argument_docs'] = dict(n='row count',m='column count',x='signed values',
            value='wide scalar',small='narrow scalar',y='copied values',returned='wide result',
            narrow='narrow result',status='call status')
        self.config['subroutines'] = dict(transport=dict(symbol='example_transport',
            dimensions=[dict(name='n',minimum=0),dict(name='m',minimum=1)],
            shapes=dict(x=['n','m'],y=['n','m']),status_argument='status',invalid_status=1,
            description='Transport exact integer values.',shape_contract=True,integer_kinds=kinds,
            integer_limits={'value':dict(minimum=-(2**63),maximum=2**63-1)}))

    def test_explicit_width_metadata_and_rejections(self):
        outputs = generate.generate(self.config,self.root)
        self.assertIn('int64_t arg_value',outputs[self.root/'adapter.h'])
        self.assertIn('const int64_t * arg_x',outputs[self.root/'adapter.h'])
        self.assertIn('int32_t * arg_narrow',outputs[self.root/'adapter.h'])
        self.assertIn('(-9223372036854775807_c_int64_t-1_c_int64_t)',outputs[self.root/'adapter.f90'])
        baseline = copy.deepcopy(self.config)
        for mapping in [None,{},dict(x=dict(module='iso_fortran_env',kind='int64',bits=16)),
                        dict(missing=dict(module='iso_fortran_env',kind='int64',bits=64))]:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['transport']['integer_kinds']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.config['subroutines']['transport']['integer_limits']['value']['maximum']=2**63
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.config['subroutines']['transport']['integer_sums']={'x':10}
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran'),'compiler required')
    def test_wrong_native_width_fails_compilation(self):
        self.config['subroutines']['transport']['integer_kinds']['small']['bits']=64
        outputs=generate.generate(self.config,self.root)
        (self.root/'adapter.f90').write_text(outputs[self.root/'adapter.f90'])
        with self.assertRaises(AssertionError):
            run(['gfortran','-std=f2018','-c',self.source,self.root/'adapter.f90'],self.root)

    @unittest.skipUnless(shutil.which('gfortran'),'compiler required')
    def test_rank_three_integer_arrays_compile(self):
        source=SOURCE
        source=source.replace(' !! @require n >= 0',
            ' !! @dimension k = size(x,3)\n !! @require k >= 1\n !! @require n >= 0')
        source=source.replace('x(:,:)','x(:,:,:)').replace('y(:,:)','y(:,:,:)')
        source=source.replace('shape (n,m)','shape (n,m,k)')
        self.source.write_text(source)
        policy=self.config['subroutines']['transport']
        policy['dimensions'].append(dict(name='k',minimum=1))
        policy['shapes']={a:['n','m','k'] for a in ('x','y')}
        self.config['argument_docs']['k']='third extent'
        outputs=generate.generate(self.config,self.root)
        (self.root/'adapter.f90').write_text(outputs[self.root/'adapter.f90'])
        run(['gfortran','-std=f2018','-c',self.source,self.root/'adapter.f90'],self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_compiled_signed_extremes_python_buffers_and_guards(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stdint.h>
int main(void) {
 int64_t x[4]={INT64_MIN,INT64_MAX,INT64_C(4294967296),-7}, y[4], result;
 int32_t small; int status;
 example_transport(2,2,x,INT64_MIN,INT32_MIN,y,&result,&small,&status);
 if(status || result!=INT64_MIN || small!=INT32_MIN) return 1;
 for(int i=0;i<4;i++) if(x[i]!=y[i]) return 2;
 result=17;
 example_transport(-1,2,x,0,0,y,&result,&small,&status);
 return status!=1 || result!=17;
}
''',encoding='ascii')
        script=self.root/'check.py'
        script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for x in (np.array([[-2**63,2**63-1],[2**40,-7]],dtype=np.int64),
          np.arange(12,dtype=np.int64).reshape(3,4)[:,::2],
          np.array([[2**40,7]],dtype='>i8')):
 out=np.empty(x.shape,dtype=np.int64,order='F')
 result=api.transport(x,-2**63,-2**31,out={'y':out})
 assert result.status==0 and result.outputs['y'] is out
 np.testing.assert_array_equal(out,x)
 assert result.outputs['returned']==-2**63 and result.outputs['narrow']==-2**31
assert api.transport(np.empty((0,2),dtype=np.int64),2**63-1,2**31-1).outputs['returned']==2**63-1
for value in (np.uint64(2**63),-2**63-1,True,1.5):
 try:api.transport([[1]],value,0)
 except (TypeError,ValueError,OverflowError):pass
 else:raise AssertionError(value)
try:api.transport(np.array([[2**63]],dtype=np.uint64),0,0)
except ValueError:pass
else:raise AssertionError('unsigned narrowing')
try:api.transport([[1]],0,0,out={'y':np.empty((1,1),dtype=np.int32)})
except TypeError:pass
else:raise AssertionError('wrong output dtype')
''',encoding='ascii')
        for number,flags in enumerate([['-O0','-g','-fcheck=all','-ftrapv'],['-O3']]):
            folder=self.root/str(number);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,
                 self.root/'adapter.f90','-o',library],folder)
            exe=folder/'client.exe'
            run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',exe],folder)
            run([exe],folder)
            run(['python',script,self.root/'python',library],folder)
        if shutil.which('g++'):
            run(['g++','-std=c++11','-Wall','-Wextra','-Werror','-I',self.root,'-fsyntax-only',client],self.root)
