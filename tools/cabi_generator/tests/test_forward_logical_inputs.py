# SPDX-License-Identifier: MIT
"""Required logical arrays use reviewed integer encodings, never descriptors."""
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
recursive function evaluate(x,mask,status) result(y)
 complex(c_double),intent(in)::x(:,:)
 logical,intent(in)::mask(:,:)
 integer,intent(out)::status
 complex(c_double),allocatable::y(:,:)
 status=1
 allocate(y(0,0))
 if(any(shape(x)/=shape(mask)))return
 y=merge(x,cmplx(0.0_c_double,0.0_c_double,c_double),mask)
 status=0
end function
end module
'''


class LogicalInputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE)
        docs=dict(x='sample matrix',mask='footprint encoded as -2 false or 5 true',
                  y='selected samples',status='completion')
        shapes=dict(x=['nx','mx'],mask=['nm','mm'],y=['ny','my'])
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(
                name='evaluate',target='evaluate',description='Decode an integer mask.',
                argument_docs=docs,shapes=shapes,result_argument='y',logical_array_inputs=dict(
                    mask=dict(false=-2,true=5,allocation_status=8)))])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=n,minimum=0) for n in ('nx','mx','nm','mm','ny','my')],
            shapes=shapes,status_argument='status',invalid_status=9,
            description='Decode an integer mask.',shape_contract=True,recursive_adapter=True,argument_docs=docs))
        self.config['argument_docs']={n:'buffer extent' for n in ('nx','mx','nm','mm','ny','my')}
        self.policy['array_groups']['optional']['output_dimensions']=dict(evaluate=dict(ny=0,my=0))
        self.emit()

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t,encoding='ascii')
        return output

    def test_policy_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},{'missing':dict(false=0,true=1,allocation_status=8)},
                     {'x':dict(false=0,true=1,allocation_status=8)},
                     {'mask':dict(false=1,true=1,allocation_status=8)},
                     {'mask':dict(false=False,true=1,allocation_status=8)},
                     {'mask':dict(false=0,true=1,allocation_status=0)},
                     {'mask':dict(false=0,true=2**31,allocation_status=8)}):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['logical_array_inputs']=rule
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_rank_one_three_and_fifteen_compile(self):
        for rank in (1,3,15):
            folder=self.root/('rank'+str(rank));folder.mkdir()
            self.native.write_text(SOURCE.replace('(:,:)','('+','.join(':' for _ in range(rank))+')')
                                   .replace('y(0,0)','y('+','.join('0' for _ in range(rank))+')'))
            shapes={name:[prefix+str(i) for i in range(rank)]
                    for name,prefix in (('x','nx'),('mask','nm'),('y','ny'))}
            self.bridge['entries'][0]['shapes']=shapes
            self.config['subroutines']['evaluate']['shapes']=shapes
            dims=[d for shape in shapes.values() for d in shape]
            self.config['subroutines']['evaluate']['dimensions']=[dict(name=d,minimum=0) for d in dims]
            self.config['argument_docs']={d:'axis extent' for d in dims}
            self.emit()
            for p,t in generate.generate(self.config,self.root).items():p.write_text(t)
            run(['gfortran','-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-fsyntax-only',self.native,self.source,self.root/'adapter.f90'],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        (self.root/'check.py').write_text(PYTHON)
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_evaluate\(([^;]+)\);',output[self.root/'adapter.h'])[1])
        values=dict(nx='2',mx='1',nm='2',mm='1',ny='2',my='1',x='x',mask='mask',y='y',status='&status')
        call='example_evaluate('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
int main(void){int status=0,mask[2]={5,-2};double x[4]={1,2,3,4},y[4]={0};
'''+call+'''
if(status || y[0]!=1 || y[1]!=2 || y[2]!=0 || y[3]!=0)return 1;
mask[0]=4;y[0]=17;y[3]=17;
'''+call+'''
if(status!=9 || y[0]!=17 || y[3]!=17)return 2;
return 0;}
''')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
x=np.arange(6.).reshape(2,3)+1j
mask=np.array([[5,-2,5],[-2,5,-2]],dtype='>i4')
def evaluate(x,mask):return api.evaluate(x,mask,ny=x.shape[0],my=x.shape[1])
r=evaluate(x,mask);assert r.status==0
np.testing.assert_array_equal(r.outputs['y'],np.where(mask==5,x,0))
assert evaluate(np.empty((0,2),complex),np.empty((0,2),int)).status==0
out=np.full((2,3),17+3j,order='F')
for invalid in (np.full((2,3),4),np.full((1,3),5)):
 r=api.evaluate(x,invalid,ny=2,my=3,out={'y':out})
 assert r.status==(9 if invalid.shape==x.shape else 1)
 np.testing.assert_array_equal(out,17+3j)
with ThreadPoolExecutor(max_workers=4) as pool:
 for k,r in enumerate(pool.map(lambda k:evaluate(k*x,mask),range(12))):
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['y'],np.where(mask==5,k*x,0))
'''


if __name__=='__main__':unittest.main()
