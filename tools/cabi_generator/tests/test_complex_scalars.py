# SPDX-License-Identifier: MIT
"""Interleaved complex scalars, optional presence, function results and deferred errors."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


LONG='z'+'x'*62
SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: transform,echo,conjugate_values,measure
abstract interface
 function scalar_map(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! scalar evaluation point
  real(c_double) :: value
 end function
end interface
contains
recursive subroutine transform(z,value,status,fail,offset,detail)
 complex(c_double),intent(in) :: z !! input value
 complex(c_double),intent(out) :: value !! transformed value on success
 integer,intent(out) :: status !! zero on success; two for selected native failure
 integer,intent(in) :: fail !! zero for success; one for native failure
 complex(c_double),intent(in),optional :: offset !! present offset adds a presence marker
 complex(c_double),intent(out),optional :: detail !! independent optional result on success
 value=z
 if(present(offset))value=value+offset+100
 if(present(detail))detail=z+cmplx(0,1,kind=c_double)
 status=0
 if(fail==1)then
  value=999
  if(present(detail))detail=999
  status=2
 end if
end subroutine
pure recursive complex(c_double) function echo( &
 z) result(value)
 complex(c_double),intent(in) :: z !! value returned without numerical operations
 value=z
end function
recursive function conjugate_values(z) result(value)
 !! @dimension n = size(z)
 !! @require n >= 0
 complex(c_double),intent(in) :: z(:) !! shape (n); inputs; empty is permitted
 complex(c_double) :: value(size(z)) !! shape (n); conjugated values
 value=conjg(z)
end function
recursive subroutine measure(z,func,value,status)
 complex(c_double),intent(in) :: z !! complex evaluation point
 procedure(scalar_map) :: func !! real scalar callback
 complex(c_double),intent(out) :: value !! callback result with original imaginary component
 integer,intent(out) :: status !! zero on native success
 value=cmplx(func(real(z,c_double)),aimag(z),kind=c_double)
 status=0
end subroutine
end module
'''


class ComplexScalarTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.config['outputs']['shape_documentation']='shapes.md'
        # A maximum-length native argument also exercises portable local aliases.
        text=SOURCE.replace('subroutine transform(z,','subroutine transform( &\n z,')
        import re
        text=re.sub(r'\bz\b',LONG,text)
        first=text.index('recursive function conjugate_values(')
        last=text.index('end function',first)+len('end function')
        text=text[:first]+text[first:last].replace(LONG,'z')+text[last:]
        text=text.replace(' value=cmplx(func(real('+LONG+',c_double)),aimag('+LONG+'),kind=c_double)',
            ' value=cmplx( &\n  func(real('+LONG+',c_double)), &\n  aimag('+LONG+'),kind=c_double)')
        self.source.write_text(text,encoding='ascii')
        self.config['argument_docs']=dict(value='complex result',status='call status',fail='selected failure',
            offset='optional offset',detail='optional complex detail',has_offset='input presence',
            want_detail='output presence',n='number of values',func='real scalar callback',context='borrowed context',
            z='complex array input',**{LONG:'complex input'})
        self.config['subroutines']=dict(transform=dict(symbol='example_transform',dimensions=[],shapes={},
            scalar_only=True,status_argument='status',invalid_status=9,description='Transform complex scalars.',
            shape_contract=True,recursive_adapter=True,integer_limits=dict(fail=dict(minimum=0,maximum=1)),
            optional_scalars=dict(offset='has_offset'),optional_outputs=dict(detail='want_detail'),output_error_status=3),
            measure=dict(symbol='example_measure',dimensions=[],shapes={},scalar_only=True,
                status_argument='status',invalid_status=9,description='Measure using a real scalar callback.',
                shape_contract=True,callbacks=dict(func=dict(interface='scalar_map',signature='real_to_real',context='context'))))
        self.config['array_functions']=dict(
            echo=dict(symbol='example_echo',dimensions=[],shapes={},scalar_only=True,result_argument='value',
                status_argument='status',invalid_status=9,optional_policy='required',
                description='Preserve complex scalar components.',shape_contract=True,recursive_adapter=True),
            conjugate_values=dict(symbol='example_conjugate',dimensions=[dict(name='n',minimum=0)],
                shapes={'z':['n'],'value':['n']},result_argument='value',status_argument='status',invalid_status=9,
                optional_policy='required',description='Return a complex array function result.',shape_contract=True,
                recursive_adapter=True))
        self.policy['array_groups']['optional']['defaults']={'transform':dict(fail=0,want_detail=1)}

    def test_scalar_metadata_and_rejected_roles(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        text=output[self.root/'adapter.f90']
        self.assertIn('complex(cg_kind) :: cg_complex_scalar_',text)
        self.assertIn(LONG+'(2)',text)
        self.assertIn('physical Fortran shape `(2)`',output[self.root/'shapes.md'])
        self.assertTrue(all(len(line)<=132 for line in text.splitlines()))
        baseline=self.source.read_text()
        self.source.write_text(baseline.replace('intent(out) :: value','intent(inout) :: value'),encoding='ascii')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(baseline,encoding='ascii')
        policy=self.config['subroutines']['transform']
        policy['optional_outputs']['offset']='wrong_flag'
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c';client.write_text(CLIENT,encoding='ascii')
        check=self.root/'check.py';check.write_text(PYTHON.replace('LONG_ARGUMENT',LONG),encoding='ascii')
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


CLIENT='''/* SPDX-License-Identifier: MIT */
#include "adapter.h"
#include <math.h>
static double square(double x,void *context){(void)context;return x*x;}
int main(void){double z[2]={3,4},o[2]={2,3},v[2],d[2];int status;
for(int present=0;present<=1;present++)for(int detail=0;detail<=1;detail++){
 d[0]=-71;d[1]=-72;
 example_transform(z,v,&status,0,present,o,detail,d);
 if(status || v[0]!=3+present*102 || v[1]!=4+present*3)return 1;
 if(detail?(d[0]!=3 || d[1]!=5):(d[0]!=-71 || d[1]!=-72))return 2;
}
v[0]=-71;v[1]=-72;d[0]=-73;d[1]=-74;
example_transform(z,v,&status,1,1,o,1,d);
if(status!=2 || v[0]!=-71 || v[1]!=-72 || d[0]!=-73 || d[1]!=-74)return 3;
example_transform(z,v,&status,2,0,o,0,d);
if(status!=9 || v[0]!=-71 || v[1]!=-72)return 4;
z[0]=-0.;z[1]=INFINITY;example_echo(z,v,&status);
if(status || !signbit(v[0]) || !isinf(v[1]))return 5;
double x[4]={1,2,3,4},y[4];example_conjugate(2,x,y,&status);
if(status || y[0]!=1 || y[1]!=-2 || y[2]!=3 || y[3]!=-4)return 6;
z[0]=3;z[1]=4;example_measure(z,square,0,v,&status);
return status || v[0]!=9 || v[1]!=4;}
'''


PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for offset in (None,0,2+3j):
 for selected in (0,1):
  result=api.transform(3+4j,offset=offset,want_detail=selected)
  assert result.status==0 and type(result.outputs['value']) is complex
  assert result.outputs['value']==3+4j+(100+offset if offset is not None else 0)
  assert result.outputs['detail']==(3+5j if selected else None)
v=np.array(-71+3j);d=np.array(-72+4j)
result=api.transform(3+4j,fail=1,out={'value':v,'detail':d})
assert result.status==2 and result.outputs['value']==-71+3j and result.outputs['detail'] is None
assert v==-71+3j and d==-72+4j
for z in (complex(-0.,np.inf),complex(np.nan,-0.),complex(-np.inf,np.nan),3+4j):
 value=api.echo(z)
 assert type(value) is complex
 np.testing.assert_equal([value.real,value.imag],[z.real,z.imag])
 np.testing.assert_equal(np.signbit([value.real,value.imag]),np.signbit([z.real,z.imag]))
assert api.echo(np.array(3+4j,dtype='>c16'))==3+4j
out=np.array(-71+4j);assert api.echo(3+4j,out=out)==3+4j and out==3+4j
for z in (np.array([1+2j,3+4j]),np.empty(0,complex)):
 np.testing.assert_array_equal(api.conjugate_values(z),z.conj())
for bad in ([1+2j],object()):
 try:api.echo(bad)
 except (ValueError,TypeError):pass
 else:raise AssertionError('invalid scalar input accepted')
for bad in (np.zeros(1,complex),np.array(0j,dtype=np.complex64)):
 try:api.echo(1+2j,out=bad)
 except (ValueError,TypeError):pass
 else:raise AssertionError('invalid scalar output buffer accepted')
same=np.array(3+4j)
try:api.echo(same,out=same)
except ValueError:pass
else:raise AssertionError('aliased scalar buffers accepted')
class Failure(BaseException):pass
error=Failure('callback failed')
def broken(x):raise error
out=np.array(-71+4j)
try:api.measure(3+4j,broken,out={'value':out})
except Failure as caught:assert caught is error
else:raise AssertionError('callback exception swallowed')
assert out==-71+4j
def nested(x):return api.echo(complex(x+1,2)).real
assert api.measure(3+4j,nested).outputs['value']==4+4j
def work(k):return api.transform(k+1j,offset=0).outputs['value']
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_equal(list(pool.map(work,range(24))),np.arange(24)+100+1j)
'''


del _Fixture
