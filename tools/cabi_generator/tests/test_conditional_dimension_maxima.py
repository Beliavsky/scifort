# SPDX-License-Identifier: MIT
"""Method-specific extent ceilings preserve ignored placeholders and other methods."""
import copy
import os
import shutil
import unittest
import generate
import test_optional_arrays as fixture
from test_generator import run


SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public::choose
contains
pure subroutine choose(x,method,value,visits,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in)::x(:) !! shape (n); input values
 integer,intent(in),optional::method !! one uses bounded work; two permits longer vectors
 real(c_double),intent(out)::value !! selected sum
 integer,intent(out)::visits !! one when native code executes
 integer,intent(out)::status !! zero native completion
 integer::selected
 selected=1
 if(present(method))selected=method
 value=sum(x)+100*selected
 visits=1
 status=0
end subroutine
end module
'''


class ConditionalDimensionTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='vector length, >=0',x='input values',method='method selector',
            has_method='zero absent; one present',value='computed sum',visits='native execution indicator',
            status='zero success; invalid extent 9')
        self.config['subroutines']=dict(choose=dict(symbol='example_choose',dimensions=[dict(name='n',minimum=0)],
            shapes=dict(x=['n']),optional_scalars=dict(method='has_method'),status_argument='status',
            invalid_status=9,shape_contract=True,description='Select a method-specific extent ceiling.',
            conditional_dimension_maxima=[dict(when={'has_method':[0]},maxima={'n':4}),
                dict(when={'has_method':[1],'method':[1]},maxima={'n':4})]))

    def test_schema_and_reproducibility(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        self.assertIn('When has_method in {0}: n <= 4',outputs[self.root/'adapter.h'])
        baseline=copy.deepcopy(self.config)
        for rules in (None,[],[{}],[dict(when={},maxima={'n':4})],
            [dict(when={'method':[1]},maxima={'n':4})],
            [dict(when={'has_method':[2]},maxima={'n':4})],
            [dict(when={'has_method':[True]},maxima={'n':4})],
            [dict(when={'value':[0]},maxima={'n':4})],
            [dict(when={'has_method':[0]},maxima={'n':-1})],
            [dict(when={'has_method':[0]},maxima={'missing':4})]):
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['choose']['conditional_dimension_maxima']=rules
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=generate.generate(self.config,self.root);outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


CLIENT='''#include "adapter.h"
int main(void){int status=0,visits=72;double x[6]={1,1,1,1,1,1},value=71;
 example_choose(5,x,0,2,&value,&visits,&status);
 if(status!=9||value!=71||visits!=72){return 1;}
 example_choose(5,x,1,1,&value,&visits,&status);
 if(status!=9||value!=71||visits!=72){return 2;}
 example_choose(5,x,1,2,&value,&visits,&status);
 if(status||value!=205||visits!=1){return 3;}
 example_choose(4,x,0,2,&value,&visits,&status);
 if(status||value!=104||visits!=1){return 4;}
 example_choose(5,x,2,2,&value,&visits,&status);
 if(status!=9||value!=104||visits!=1){return 5;}return 0;
}
'''


PYTHON='''import ctypes as C,os,shutil,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(index):
 for n in (0,4,5,6):
  for method in (None,1,2):
   r=api.choose(np.ones(n),method)
   if n>4 and method!=2:
    assert r.status==9 and r.outputs['visits']==0
   else:
    assert r.status==0 and r.outputs['value']==n+100*(1 if method is None else method)
    assert r.outputs['visits']==1
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
