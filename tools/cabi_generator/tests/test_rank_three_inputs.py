# SPDX-License-Identifier: MIT
"""Explicit numeric cube inputs: Fortran order, capacities and interleaved complex C storage."""
import shutil
import unittest

import test_optional_arrays as fixtures
from test_generator import run
import generate

SOURCE = '''module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: reduce_cube
contains
subroutine reduce_cube(x,value,status)
    !! @dimension m = size(x,1)
    !! @dimension n = size(x,2)
    !! @dimension b = size(x,3)
    !! @require m >= 0
    !! @require n >= 0
    !! @require b >= 0
    DTYPE,intent(in) :: x(:,:,:) !! shape (m,n,b); independent matrices
    DTYPE,intent(out) :: value(:,:) !! shape (m,n); sum over the third axis
    integer,intent(out) :: status !! zero on success
    value=sum(x,dim=3)
    status=0
end subroutine
end module
'''


class RankThreeInputTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    def setUp(self):
        super().setUp()
        self.config['argument_docs'] = dict(m='rows', n='columns', b='batch count',
            x='input cube', value='matrix sum', status='status')
        self.config['subroutines'] = dict(reduce_cube=dict(symbol='example_reduce_cube',
            dimensions=[dict(name=d, minimum=0) for d in ('m','n','b')],
            shapes=dict(x=['m','n','b'], value=['m','n']), status_argument='status',
            invalid_status=1, description='Sum independent input matrices.', shape_contract=True))

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc') and shutil.which('g++'),
                         'GNU Fortran/C/C++ compilers required')
    def test_all_numeric_categories_checked_optimized_clients(self):
        for category, dtype in [('real','real(c_double)'), ('integer','integer'),
                                ('complex','complex(c_double)')]:
            with self.subTest(category=category):
                self.source.write_text(SOURCE.replace('DTYPE',dtype), encoding='ascii')
                outputs = self.python_outputs()
                outputs.update(generate.generate(self.config,self.root))
                for path, text in outputs.items():
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(text, encoding='utf-8')
                ctype = 'int' if category=='integer' else 'double'
                complex_ = category=='complex'
                # Complex ABI elements are adjacent real/imaginary binary64 pairs.
                initial = ','.join(str(v) for i in range(1,13) for v in ((i,-i) if complex_ else (i,)))
                client = self.root/'client.c'
                client.write_text('''#include "adapter.h"
#include <limits.h>
int main(void) {
  TYPE x[COUNT]={INITIAL},out[OUTCOUNT]; int status;
  example_reduce_cube(2,3,2,x,out,&status);
  if(status || CHECK) return 1;
  out[0]=77; example_reduce_cube(2,3,-1,x,out,&status);
  if(status!=1 || out[0]!=77) return 2;
  return 0;
}
'''.replace('TYPE',ctype).replace('OUTCOUNT',str(12 if complex_ else 6))
                    .replace('COUNT',str(24 if complex_ else 12)).replace('INITIAL',initial)
                    .replace('CHECK', 'out[0]!=8 || out[1]!=-8 || out[10]!=18 || out[11]!=-18'
                             if complex_ else 'out[0]!=8 || out[5]!=18'), encoding='ascii')
                script = self.root/'check.py'
                script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]));category=sys.argv[3]
dtype={'real':np.float64,'integer':np.intc,'complex':np.complex128}[category]
base=np.arange(1,25).reshape(2,3,4).astype(dtype)
if category=='complex':base=base+1j*(100+base)
for x in (base,np.asfortranarray(base),base[:,:,::-1],base.astype(base.dtype.newbyteorder('>'))):
    out=np.empty((2,3),dtype=dtype,order='F')
    result=api.reduce_cube(x,out={'value':out})
    assert result.status==0 and result.outputs['value'] is out
    np.testing.assert_equal(out,x.sum(axis=2))
for shape in ((2,3,0),(0,3,2),(2,0,3)):
    result=api.reduce_cube(np.empty(shape,dtype=dtype))
    np.testing.assert_equal(result.outputs['value'],np.zeros(shape[:2],dtype=dtype))
for bad in (np.ones((2,3),dtype=dtype),np.ones((2,3,4,1),dtype=dtype)):
    try:api.reduce_cube(bad)
    except ValueError:pass
    else:raise AssertionError('rank was not checked')
if category=='integer':
    try:api.reduce_cube(np.full((2,3,4),2**40,dtype=np.int64))
    except ValueError:pass
    else:raise AssertionError('integer overflow was not checked')
''', encoding='ascii')
                for index, flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'], ['-O3'])):
                    folder=self.root/(category+str(index));folder.mkdir()
                    lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
                    run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,
                         self.root/'adapter.f90','-o',lib],folder)
                    for compiler, standard in [('gcc','-std=c11'), ('g++','-std=c++17')]:
                        exe=folder/(compiler+'.exe')
                        run([compiler,standard,'-Wall','-Wextra','-Werror','-I',self.root,
                             client,lib,'-o',exe],folder)
                        run([exe],folder)
                    run(['python',script,self.root/'python',lib,category],folder)
