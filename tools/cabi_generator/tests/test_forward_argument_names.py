# SPDX-License-Identifier: MIT
"""Required input aliases avoid intrinsic-name collisions without changing native APIs."""
import copy
import os
import shutil
import unittest
import test_optional_arrays as fixture
import forward_bridges
import generate
from test_generator import run

SOURCE="""module original
use iso_c_binding,only:c_double
implicit none
private
public::form
contains
recursive function form(shape,bias,status) result(value)
 integer,intent(in)::shape(:) !! two desired extents
 real(c_double),intent(in),optional::bias(:) !! optional shift, including present-empty
 integer,intent(out)::status !! zero success
 real(c_double),allocatable::value(:,:)
 allocate(value(shape(1),shape(2)))
 value=3
 if(present(bias))value=value+10+sum(bias)
 status=0
end function
end module
"""


class ArgumentNameTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        shapes=dict(extents=['ne'],bias=['nb'],value=['rows','cols'])
        docs=dict(extents='native shape vector',bias='presence-sensitive shift',value='matrix result',status='completion')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,output='optional.f90',
            entries=[dict(name='form',target='form',argument_names=dict(shape='extents'),result_argument='value',
                shapes=shapes,argument_docs=docs,description='Alias an intrinsic-shadowing native input.')])
        self.config['subroutines']=dict(form=dict(symbol='example_form',dimensions=[dict(name=n,minimum=0) for n in ('ne','nb','rows','cols')],
            shapes=shapes,description='Alias a native input.',argument_docs=dict(docs,has_bias='presence'),
            status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,optional_arrays=dict(bias='has_bias')))
        self.config['argument_docs']={n:'extent' for n in ('ne','nb','rows','cols')}
        self.policy['array_groups']['optional'].update(output_dimensions=dict(form=dict(rows=2,cols=3)),
            dimension_defaults=dict(form=dict(nb=0)),input_names=dict(form=dict(extents='shape')))
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_alias_policy_and_native_keywords(self):
        text=self.source.read_text();self.assertIn('shape=extents',text);self.assertIn('shape(value)',text)
        for mapping in (None,{},dict(missing='extents'),dict(status='code'),dict(shape='bias'),dict(shape='fb_shape'),dict(shape='status'),dict(bias='input_bias')):
            self.bridge['entries'][0]['argument_names']=mapping
            with self.assertRaises(ValueError):self.emit()
        self.bridge['entries'][0]['argument_names']=dict(shape='extents');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON="""import ctypes as C,os,shutil,sys
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
for options,value in (({},3),({'bias':[]},13),({'bias':[1.,2.]},16)):
 result=api.form(shape=[2,3],**options);assert result.status==0
 np.testing.assert_array_equal(result.outputs['value'],np.full((2,3),value))
"""
CLIENT="""#include "adapter.h"
int main(void){int dims[2]={2,3},status;double value[6],dummy=0;
example_form(2,0,2,3,dims,0,&dummy,&status,value);if(status||value[5]!=3)return 1;
example_form(2,0,2,3,dims,1,&dummy,&status,value);return status||value[5]!=13;}
"""
