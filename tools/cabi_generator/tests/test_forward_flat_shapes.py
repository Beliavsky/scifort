# SPDX-License-Identifier: MIT
"""Native grid metadata is checked against reviewed input axes before dispatch."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public::evaluate
contains
recursive subroutine evaluate(x,grid_shape,y,status)
real(c_double),intent(in)::x(:) !! unrestricted input values
integer,intent(in)::grid_shape(:) !! shape (r); r=size(grid_shape)>=0; grid extents
real(c_double),intent(out)::y(:) !! shape (n); n=size(x); evaluated values
integer,intent(out)::status !! zero on completed fixture evaluation
y=x+10._c_double+sum(grid_shape)
status=0
end subroutine
end module
'''


class FlatShapeTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs
    matrix=False
    extra_c_values={}
    python_header=''
    python_footer=''

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90'
        text=SOURCE
        if self.matrix:
            text=text.replace('::x(:)','::x(:,:)')
            text=text.replace('n=size(x)','n=size(x,2)')
            text=text.replace('y=x+','y=sum(x,dim=1)+')
        self.native.write_text(text,encoding='ascii')
        shapes=dict(x=['rows','n'] if self.matrix else ['n'],grid_shape=['nr'],y=['n'])
        docs=dict(x='input values',grid_shape='grid extents in Fortran axis order',
                  y='evaluated values',status='zero success; nine invalid metadata')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(
                name='evaluate',target='evaluate',shapes=shapes,description='Check native grid metadata.',
                argument_docs=docs,flat_shape_inputs=dict(x=dict(shape='grid_shape',
                    axis=2 if self.matrix else 1,minimum_rank=0,maximum_rank=15,
                    maximum_nonzero_product=2147483647)))])
        dims=['n','nr']+(['rows'] if self.matrix else [])
        self.config.update(subroutines=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=d,minimum=0) for d in dims],shapes=shapes,
            status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
            description='Check native grid metadata.',argument_docs=docs)),
            argument_docs={d:'nonnegative extent' for d in dims})

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_policy_reviews(self):
        self.assertEqual(self.emit(),self.emit())
        original=copy.deepcopy(self.bridge)
        for rule in ({},None,{'missing':{}},{'y':dict(shape='grid_shape',axis=1,
                minimum_rank=0,maximum_rank=15)}):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['flat_shape_inputs']=rule
            with self.assertRaises(ValueError):self.emit()
        for update in (dict(shape='x'),dict(axis=0),dict(axis=16),dict(axis=True),
                       dict(minimum_rank=-1),dict(maximum_rank=2**31),
                       dict(maximum_nonzero_product=0),dict(maximum_nonzero_product=True),
                       dict(maximum_nonzero_product=2**31)):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['flat_shape_inputs']['x'].update(update)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        text=self.native.read_text()
        self.native.write_text(text.replace('integer,intent(in)::grid_shape',
                                           'integer,intent(in),optional::grid_shape'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(text,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_compiled_c_cpp_python(self):
        outputs=self.emit()
        outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        parameters=re.search(r'void example_evaluate\(([^;]+)\);',
                             (self.root/'adapter.h').read_text())[1]
        values=dict(n='n',nr='nr',rows='3',x='x',grid_shape='grid',y='y',status='&status')
        values.update(self.extra_c_values)
        call='example_evaluate('+','.join(values[n]
            for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
        client=self.root/'client.c'
        text=CLIENT.replace('CALL',call).replace('FIRST','19' if self.matrix else '14')
        text=text.replace('SECOND','28' if self.matrix else '15')
        text=text.replace('SCALAR','16' if self.matrix else '11')
        client.write_text(text,encoding='ascii')
        script=self.root/'check.py'
        text=PYTHON.replace('matrix=MATRIX',self.python_header+'\nmatrix=MATRIX')
        script.write_text(text.replace('MATRIX',str(int(self.matrix)))+self.python_footer,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            directory=self.root/label;directory.mkdir()
            library=directory/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],directory)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=directory/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,client,library,'-o',executable],directory)
                run([executable],directory)
            run(['python',script,self.root/'python',library],directory)


class MatrixFlatShapeTests(FlatShapeTests):
    matrix=True


class WideGridShapeTests(FlatShapeTests):
    python_footer='''
check([1]*16)
check([1]*32)
check([0]+[1]*31)
'''

    def setUp(self):
        super().setUp()
        self.bridge['entries'][0]['flat_shape_inputs']['x']['maximum_rank']=32


class LimitedOptionalShapeTests(FlatShapeTests):
    extra_c_values=dict(rank_shift='0',n_shift='0',shape_shift='grid',shift='x',use_shift='0')
    python_header='''raw=api.evaluate
def evaluate(x,grid_shape,**kwargs):
 return raw(x=x,grid_shape=grid_shape,shape_shift=np.empty(0,dtype=np.int32),**kwargs)
api.evaluate=evaluate
'''
    python_footer='''
for shape,valid in (([2,2,0],True),([3,3,0],False),([8],True),([9],False)):
 n=int(np.prod(shape))
 out=np.full(2,-99.)
 r=raw(x=data(2),grid_shape=np.array([2],dtype=np.int32),
       shape_shift=np.array(shape,dtype=np.int32),shift=np.zeros(n),out={'y':out})
 assert r.status==(0 if valid else 9)
 np.testing.assert_array_equal(out,data(2)+112 if valid else -99.)
# Absent array metadata is ignored, rather than conflated with a present empty.
r=raw(x=data(2),grid_shape=np.array([2],dtype=np.int32),
      shape_shift=np.array([-1],dtype=np.int32),shift=None)
assert r.status==0
'''

    def setUp(self):
        super().setUp()
        text=self.native.read_text().replace('evaluate(x,grid_shape,y,status)',
                                            'evaluate(x,grid_shape,y,status,shift)')
        text=text.replace('y=x+',
            'real(c_double),intent(in),optional::shift(..) !! optional shift values\ny=x+')
        text=text.replace('status=0','if(present(shift))y=y+100\nstatus=0')
        self.native.write_text(text,encoding='ascii')
        entry=self.bridge['entries'][0]
        entry['optional_rank_inputs']=dict(shift=dict(shape='shape_shift',minimum_rank=0,
            maximum_rank=15,maximum_nonzero_product=8))
        entry['shapes'].update(shift=['n_shift'],shape_shift=['rank_shift'])
        entry['argument_docs'].update(shift='optional flat shift values',
            shape_shift='shift extents with nonzero product at most eight')
        abi=self.config['subroutines']['evaluate']
        abi['shapes']=copy.deepcopy(entry['shapes'])
        abi['argument_docs']=dict(entry['argument_docs'],use_shift='one when shift is present')
        abi['dimensions']+=[dict(name=d,minimum=0) for d in ('n_shift','rank_shift')]
        abi['optional_arrays']=dict(shift='use_shift')
        abi['native_array_attributes']=dict(shift=['contiguous','target'])
        self.config['argument_docs'].update(n_shift='shift count',rank_shift='shift rank')
        self.config['omit_internal_implementations']=['evaluate']
        self.policy['array_groups']['optional']['dimension_defaults']=dict(evaluate=dict(n_shift=0))


CLIENT='''#include "adapter.h"
int main(void){
double x[6]={1,2,3,4,5,6},y[2];int grid[3]={1,2,0},n=2,nr=2,status;
CALL
if(status || y[0]!=FIRST || y[1]!=SECOND)return 1;
grid[0]=2;y[0]=-99;y[1]=-99;
CALL
if(status!=9 || y[0]!=-99 || y[1]!=-99)return 2;
grid[0]=65536;grid[1]=65536;grid[2]=0;n=0;nr=3;
CALL
if(status!=9 || y[0]!=-99)return 3;
grid[0]=0;grid[1]=3;nr=2;
CALL
if(status || y[0]!=-99)return 4;
n=1;nr=0;
CALL
if(status || y[0]!=SCALAR)return 5;
return 0;}
'''

PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
matrix=MATRIX
def data(n):return np.arange(1,3*n+1,dtype=float).reshape((3,n),order='F') if matrix else np.arange(1,n+1,dtype=float)
def check(shape):
 n=int(np.prod(shape,dtype=np.int64))
 x=data(n)
 r=api.evaluate(x,np.asarray(shape,dtype=np.int32))
 assert r.status==0
 expected=(x.sum(axis=0) if matrix else x)+10+sum(shape)
 np.testing.assert_array_equal(r.outputs['y'],expected)
 return True
for rank in range(16):
 check([] if rank==0 else [2]+[1]*(rank-1))
 if rank:check([0]+[1]*(rank-1))
for shape in ([-1],[2,2],[1]*16,[65536,65536,0],[0]+[2147483647]*14):
 n=0 if 0 in shape else 2
 out=np.full(n,-99.)
 r=api.evaluate(data(n),np.asarray(shape,dtype=np.int32),out={'y':out})
 assert r.status==9
 np.testing.assert_array_equal(out,-99.)
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,[[2],[1,2],[]]*8))
'''

del _Fixture
