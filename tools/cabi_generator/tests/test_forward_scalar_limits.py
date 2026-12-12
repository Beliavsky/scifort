# SPDX-License-Identifier: MIT
"""Reviewed scalar domains prevent execution of unsafe native helpers."""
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
use, intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::evaluate
contains
recursive function evaluate(x,r,omega,eps,gain) result(y)
 real(c_double),intent(in)::x(:),r,omega,eps,gain
 complex(c_double),allocatable::y(:)
 if(.not.ieee_is_finite(r).or.abs(r)<=0.or.abs(r)>=1) error stop 'unguarded pole'
 if(.not.ieee_is_finite(omega))error stop 'unguarded angle'
 if(sin(omega)==0)error stop 'unguarded sine'
 if(.not.ieee_is_finite(eps).or.eps<=0.or.eps>=1)error stop 'unguarded tolerance'
 if(.not.ieee_is_finite(gain))error stop 'unguarded gain'
 allocate(y(size(x)))
 y=cmplx(x*gain/(1-r),x*sin(omega),c_double)
end function
end module
'''


class ScalarLimitTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        docs=dict(x='input values',r='nonzero stable pole',omega='nonsingular angle',
                  eps='positive tolerance below one',gain='finite gain',y='output values',status='completion')
        limits=dict(r=dict(finite=True,absolute=True,minimum_exclusive=0,maximum_exclusive=1),
                    omega=dict(finite=True,nonzero_sine=True),
                    eps=dict(finite=True,minimum_exclusive=0,maximum_exclusive=1),gain=dict(finite=True))
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(
                name='evaluate',target='evaluate',description='Guard a native scalar domain.',
                argument_docs=docs,shapes=dict(x=['nx'],y=['ny']),result_argument='y',scalar_limits=limits)])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=n,minimum=0) for n in ('nx','ny')],shapes=dict(x=['nx'],y=['ny']),
            status_argument='status',invalid_status=9,description='Guard a native scalar domain.',
            shape_contract=True,recursive_adapter=True,argument_docs=docs))
        self.config['argument_docs']={n:'buffer extent' for n in ('nx','ny')}
        self.policy['array_groups']['optional']['output_dimensions']=dict(evaluate={'ny':0})
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_validation_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},{'missing':{'finite':True}},{'x':{'finite':True}},
                     {'r':{'finite':1}},{'r':{'finite':True,'absolute':1}},
                     {'r':{'finite':True,'minimum_exclusive':True}},
                     {'r':{'finite':True,'maximum_exclusive':float('inf')}},
                     {'r':{'finite':True,'minimum_exclusive':'0;stop'}},
                     {'r':{'finite':True,'minimum_exclusive':1,'maximum_exclusive':0}},
                     {'r':{'finite':True,'minimum_exclusive':2**53,'maximum_exclusive':2**53+1}}):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['scalar_limits']=rule
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_evaluate\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
        values=dict(nx='2',ny='2',x='x',r='0.5',omega='1',eps='.01',gain='2',y='y',status='&status')
        call='example_evaluate('+','.join(values[n] for n in params)+');'
        values['r']='1'
        invalid='example_evaluate('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
int main(void){int status=0;double x[2]={1,2},y[4]={0};
'''+call+'''
if(status || y[0]!=4 || y[2]!=8) return 1;
y[0]=17;y[1]=17;y[2]=17;y[3]=17;
'''+invalid+'''
if(status!=9 || y[0]!=17 || y[3]!=17) return 2;
return 0;}
''',encoding='ascii')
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
options=dict(r=.5,omega=1.,eps=.01,gain=2.,ny=2)
r=api.evaluate([1.,2.],**options)
assert r.status==0
np.testing.assert_allclose(r.outputs['y'],[4+1j*np.sin(1),8+2j*np.sin(1)])
for field,values in dict(r=[0.,1.,-1.,np.nan,np.inf],omega=[0.,np.nan,np.inf],
                         eps=[0.,1.,-1.,np.nan,np.inf],gain=[np.nan,np.inf,-np.inf]).items():
 for value in values:
  out=np.full(2,17+3j)
  r=api.evaluate([1.,2.],**dict(options,**{field:value}),out={'y':out})
  assert r.status==9,(field,value,r)
  np.testing.assert_array_equal(out,17+3j)
def work(k):return api.evaluate([1.,2.],**dict(options,gain=k)).outputs['y']
with ThreadPoolExecutor(max_workers=4) as pool:
 for k,y in enumerate(pool.map(work,range(12))):
  np.testing.assert_allclose(y,[2*k+1j*np.sin(1),4*k+2j*np.sin(1)])
'''


if __name__=='__main__':unittest.main()
