# SPDX-License-Identifier: MIT
"""Required inputs after native/defaulted optional inputs use Python keywords."""
import ast
import json
import os
import re
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import generate

SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: blend,combine,tail,tune,plain,real_echo,complex_echo
contains
recursive subroutine blend(x,scale,shift,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); observations; empty is permitted
 real(c_double),intent(in),optional :: scale !! multiplier; default two
 real(c_double),intent(in) :: shift !! required additive shift
 real(c_double),intent(out) :: y(:) !! shape (n); affine result
 integer,intent(out) :: status !! zero on success
 real(c_double) :: factor
 factor=2
 if(present(scale))factor=scale
 y=factor*x+shift
 status=0
end subroutine
recursive subroutine combine(x,weights,y,status)
 !! @dimension n = size(weights)
 !! @require n >= 0
 real(c_double),intent(in),optional :: x(:) !! shape (n); optional additions
 real(c_double),intent(in) :: weights(:) !! shape (n); base values; empty is permitted
 real(c_double),intent(out) :: y(:) !! shape (n); combined values
 integer,intent(out) :: status !! zero on success
 y=3*weights
 if(present(x))y=x+weights
 status=0
end subroutine
recursive subroutine tail(x,scale,shift,bias,count,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); observations; empty is permitted
 real(c_double),intent(in),optional :: scale !! multiplier; default two
 real(c_double),intent(in) :: shift !! required additive shift
 real(c_double),intent(in),optional :: bias !! second additive shift; default zero
 integer,intent(in) :: count !! required additional integer shift
 real(c_double),intent(out) :: y(:) !! shape (n); affine result
 integer,intent(out) :: status !! zero on success
 real(c_double) :: factor,offset
 factor=2
 if(present(scale))factor=scale
 offset=0
 if(present(bias))offset=bias
 y=factor*x+shift+offset+count
 status=0
end subroutine
recursive subroutine tune(x,scale,shift,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); observations; empty is permitted
 real(c_double),intent(in) :: scale !! multiplier supplied by the Python default when omitted
 real(c_double),intent(in) :: shift !! required additive shift
 real(c_double),intent(out) :: y(:) !! shape (n); affine result
 integer,intent(out) :: status !! zero on success
 y=scale*x+shift
 status=0
end subroutine
recursive subroutine plain(x,shift,scale,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); observations; empty is permitted
 real(c_double),intent(in) :: shift !! required additive shift
 real(c_double),intent(in),optional :: scale !! multiplier; default two
 real(c_double),intent(out) :: y(:) !! shape (n); affine result
 integer,intent(out) :: status !! zero on success
 real(c_double) :: factor
 factor=2
 if(present(scale))factor=scale
 y=factor*x+shift
 status=0
end subroutine
recursive function real_echo(offset,value) result(answer)
 real(c_double),intent(in),optional :: offset !! additive offset
 real(c_double),intent(in) :: value !! required value
 real(c_double) :: answer
 answer=value
 if(present(offset))answer=answer+offset
end function
recursive function complex_echo(self,value) result(answer)
 real(c_double),intent(in),optional :: self !! additive real offset
 complex(c_double),intent(in) :: value !! required complex value
 complex(c_double) :: answer
 answer=value
 if(present(self))answer=answer+self
end function
end module
'''


class KeywordInputTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='buffer extent',x='observations',weights='base values',
            scale='multiplier',shift='required shift',bias='optional additional shift',count='required integer shift',
            y='affine result',status='completion',offset='additive offset',value='required value',
            answer='returned sum',self='additive offset',has_x='input presence',has_scale='scale presence',has_bias='bias presence')
        self.config['subroutines']={}
        for name in ('blend','combine','tail','tune','plain'):
            shapes=dict(x=['n'],y=['n'])
            if name=='combine':shapes['weights']=['n']
            entry=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],shapes=shapes,
                status_argument='status',invalid_status=9,description='Evaluate independent arithmetic.',shape_contract=True,recursive_adapter=True)
            if name in ('blend','tail','plain'):entry['optional_scalars']=dict(scale='has_scale')
            if name=='tail':entry['optional_scalars']['bias']='has_bias'
            if name=='combine':entry['optional_arrays']=dict(x='has_x')
            self.config['subroutines'][name]=entry
        self.config['array_functions']={name:dict(symbol='example_'+name,dimensions=[],shapes={},scalar_only=True,
            result_argument='answer',status_argument='status',invalid_status=9,optional_policy='required',
            description='Return an independent scalar sum.',shape_contract=True,recursive_adapter=True)
            for name in ('real_echo','complex_echo')}
        self.policy['array_groups']['optional'].update(
            defaults=dict(tune=dict(scale=2.),real_echo=dict(offset=2.),complex_echo=dict(self=2.)),
            input_names=dict(real_echo=dict(value='point'),complex_echo=dict(self='offset',value='point')))

    def test_deterministic_valid_python(self):
        outputs=self.python_outputs();self.assertEqual(outputs,self.python_outputs())
        source=outputs[self.root/'python/example/_generated.py']
        compile(source,'<generated>','exec');ast.parse(source,feature_version=(3,10))
        self.assertNotIn('scifort',source.lower())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        parameters={symbol:re.findall(r'\barg_(\w+)\b',args)
                    for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)}
        lines=['#include "adapter.h"','int main(void){int status=-1;',
               'double x[2]={1,2},weights[2]={2,3},y[2]={0},answer=0;',
               'double z[2]={3,4},cz[2]={0,0};']
        lines+=['(void)&'+symbol+';' for symbol in parameters]
        cases=[('blend',dict(n='2',x='x',has_scale='0',scale='0',shift='3',y='y',status='&status'),'y[0]!=5 || y[1]!=7'),
               ('combine',dict(n='2',has_x='0',x='x',weights='weights',y='y',status='&status'),'y[0]!=6 || y[1]!=9'),
               ('real_echo',dict(offset='2',value='3',answer='&answer',status='&status'),'answer!=5'),
               ('complex_echo',dict(self='2',value='z',answer='cz',status='&status'),'cz[0]!=5 || cz[1]!=4')]
        for index,(name,values,condition) in enumerate(cases,1):
            symbol='example_'+name
            lines+=[symbol+'('+','.join(values[p] for p in parameters[symbol])+');',
                    'if(status || '+condition+')return '+str(index)+';']
        lines+=['return 0;}']
        client=self.root/'client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        check=self.root/'check.py';check.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',check,self.root/'python',library],folder)


PYTHON='''import ctypes as C,inspect,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
K=inspect.Parameter.KEYWORD_ONLY
assert inspect.signature(api.blend).parameters['shift'].kind==K
assert inspect.signature(api.combine).parameters['weights'].kind==K
assert inspect.signature(api.tail).parameters['shift'].kind==K
assert inspect.signature(api.tail).parameters['count'].kind==K
assert inspect.signature(api.plain).parameters['shift'].kind==inspect.Parameter.POSITIONAL_OR_KEYWORD
assert inspect.signature(api.real_echo).parameters['point'].kind==K
assert 'out' not in inspect.signature(api.real_echo).parameters
assert inspect.signature(api.complex_echo).parameters['out'].kind==K
for x in (np.array([1.,2.]),np.array([1.,2.],dtype='>f8'),np.arange(4.)[::2],np.empty(0)):
 for factor in (None,4.):
  result=api.blend(x,factor,shift=3.)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['y'],(2 if factor is None else factor)*x+3)
  result=api.tail(x,factor,shift=3.,count=2,bias=1.)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['y'],(2 if factor is None else factor)*x+6)
 np.testing.assert_array_equal(api.tune(x,shift=3.).outputs['y'],2*x+3)
 np.testing.assert_array_equal(api.plain(x,3.).outputs['y'],2*x+3)
 np.testing.assert_array_equal(api.combine(weights=x).outputs['y'],3*x)
 np.testing.assert_array_equal(api.combine(x,weights=x.copy()).outputs['y'],2*x)
assert api.real_echo(point=3)==5
assert api.real_echo(4,point=3)==7
out=np.array(37+1j)
assert api.complex_echo(point=3+4j,out=out)==5+4j and out==5+4j
for call in (lambda:api.blend([1,2],4,3),lambda:api.blend([1,2]),
             lambda:api.combine(),lambda:api.tail([1,2],shift=3),
             lambda:api.real_echo(),lambda:api.complex_echo(2,3+4j)):
 try:call()
 except TypeError:pass
 else:raise AssertionError('required keyword accepted positionally or omitted')
def work(k):
 np.testing.assert_array_equal(api.blend([k,k+1],shift=3).outputs['y'],[2*k+3,2*k+5])
 assert api.complex_echo(point=k+1j)==k+2+1j
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))
print('PASS keyword-only native/defaulted inputs, arrays/scalars, aliases, empty buffers and threads')
'''
