# SPDX-License-Identifier: MIT
"""Optional array callbacks retain native absence without promotion to required."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_array_subroutines
import forward_bridges
import generate

SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public::apply
abstract interface
 subroutine mapper(x,y)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); borrowed input, n>=0
  real(c_double),intent(out)::y(:) !! shape (n); requested values
 end subroutine
end interface
contains
recursive subroutine apply(x,y,status,transform)
 !! n=size(x)>=0; size(y)=n.
 real(c_double),intent(in)::x(:) !! shape (n); observations, including empty
 real(c_double),intent(out)::y(:) !! shape (n); mapped values or native fallback
 integer,intent(out)::status !! zero successful call
 procedure(mapper),optional::transform !! optional mapping; absent adds five
 status=0
 if(present(transform))then
  call transform(x,y)
 else
  y=x+5
 end if
end subroutine
end module
'''

class OptionalArrayCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90'
        self.native.write_text(SOURCE,encoding='ascii')
        values=[dict(category='real',rank=1,intent=intent) for intent in ('in','out')]
        self.rule=dict(source='native.f90',module='original',interface='mapper',
            mode='array_subroutine',arguments=values,lifetime='call',preserve_optional=True)
        docs=dict(x='observations',y='mapped values',status='completion',transform='optional mapping')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(
                name='apply',target='apply',shapes=dict(x=['n'],y=['n']),
                description='Retain optional array callback presence.',argument_docs=docs,
                callback_adapters=dict(transform=self.rule))])
        self.config.update(subroutines=dict(apply=dict(symbol='example_apply',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
            status_argument='status',invalid_status=9,recursive_adapter=True,shape_contract=True,
            description='Retain optional callbacks.',argument_docs=dict(docs,context='borrowed state'),
            nullable_callbacks=['transform'],callbacks=dict(transform=dict(
                interface=forward_array_subroutines.interface_name(self.rule),signature='arrays_to_arrays',
                context='context',error_status=8,arguments=values)))),argument_docs=dict(n='extent, >=0'))

    def emit(self):
        return forward_bridges.artifacts(self.bridge,self.root)

    def test_policy_review(self):
        result=self.emit();self.assertEqual(result,self.emit())
        text=result[self.source]
        self.assertIn('procedure(fb_arrays_multir1nr1t), optional :: transform',text)
        baseline=copy.deepcopy(self.bridge)
        for value in (None,False,1,'true'):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['transform']['preserve_optional']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][0]['callback_adapters']['transform']['promote_optional']=True
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.native.write_text(SOURCE.replace('procedure(mapper),optional','procedure(mapper)'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.emit()
        for p,text in outputs.items():p.write_text(text,encoding='ascii')
        outputs.update(generate.generate(self.config,self.root));outputs.update(self.python_outputs())
        for p,text in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text,encoding='ascii')
        parameters=re.search(r'void example_apply\(([^;]+)\);',(self.root/'adapter.h').read_text())[1]
        names=re.findall(r'\barg_(\w+)\b',parameters)
        values=dict(n='3',x='x',y='y',transform='mapping',context='&failure',status='&status')
        call='example_apply('+','.join(values[name] for name in names)+');'
        client=CLIENT.replace('CALL',call).replace('ABSENT',call.replace('mapping','NULL'))
        (self.root/'client.c').write_text(client,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'-presence.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)

CLIENT='''#include "adapter.h"
#include <stddef.h>
static int mapping(int n,const double*x,int m,double*y,void*c){
 if(*(int*)c)return 17;
 if(n!=m)return 18;
 for(int i=0;i<n;i++){y[i]=2*x[i];}return 0;
}
int main(void){double x[3]={1.,2.,3.},y[3];int status,failure=0;
ABSENT
if(status || y[0]!=6. || y[2]!=8.)return 1;
CALL
if(status || y[0]!=2. || y[2]!=6.)return 2;
failure=1;y[0]=-71.;y[1]=-71.;y[2]=-71.;
CALL
if(status!=8 || y[0]!=-71. || y[2]!=-71.)return 3;
return 0;}
'''

PYTHON='''import ctypes as C,os,shutil,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for n in (0,1,3):
 x=np.arange(n,dtype=float)
 r=api.apply(x,None);assert r.status==0;np.testing.assert_equal(r.outputs['y'],x+5)
 def mapping(values):
  assert not values.flags.writeable
  return 2*values
 r=api.apply(x,mapping);assert r.status==0;np.testing.assert_equal(r.outputs['y'],2*x)
error=KeyboardInterrupt('optional callback')
def failure(x):raise error
out=np.full(3,-71.)
try:api.apply(np.arange(3.),failure,out={'y':out})
except KeyboardInterrupt as caught:assert caught is error
else:raise AssertionError('exception identity lost')
np.testing.assert_equal(out,-71.)
def nested(values):return api.apply(values,None).outputs['y']
np.testing.assert_equal(api.apply(np.arange(3.),nested).outputs['y'],np.arange(3.)+5)
def work(i):return api.apply(np.array([float(i)]),lambda x:2*x).outputs['y'][0]
with ThreadPoolExecutor(max_workers=4) as pool:assert list(pool.map(work,range(16)))==[2*i for i in range(16)]
'''

del _Fixture
