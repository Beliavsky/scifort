# SPDX-License-Identifier: MIT
"""Reviewed fixed-rank forwarding dimensions enforce nonzero native preconditions."""
import copy
import os
import shutil
import unittest
import test_forward_bridges as fixture
import generate
from test_generator import run


class DimensionMinimumTests(unittest.TestCase):
    setup_fixture=fixture.ForwardBridgeTests.setup_fixture
    emit=fixture.ForwardBridgeTests.emit
    python_outputs=fixture.ForwardBridgeTests.python_outputs

    def setUp(self):
        fixture.ForwardBridgeTests.setUp(self)
        self.entry=next(e for e in self.bridge['entries'] if e['name']=='fixed')
        self.entry['dimension_minimums']=dict(rows=1,cols=2)
        for dim in self.config['subroutines']['fixed']['dimensions']:
            dim['minimum']=dict(rows=1,cols=2)[dim['name']]
        self.emit()

    def test_schema_and_annotations(self):
        text=self.source.read_text()
        self.assertIn('!! @require rows >= 1',text);self.assertIn('!! @require cols >= 2',text)
        self.assertIn('if (size(x,2)<2) return',text)
        for rule in (None,{},dict(unknown=1),dict(rows=True),dict(rows=-1),dict(rows=2**31)):
            self.entry['dimension_minimums']=rule
            with self.assertRaises(ValueError):self.emit()
        self.entry['dimension_minimums']=dict(rows=1,cols=2);self.emit()
        self.config['subroutines']['fixed']['dimensions'][0]['minimum']=0
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        native='program test_minimum\nuse iso_c_binding,only:c_double\nuse example_optional,only:fixed\nimplicit none\nreal(c_double)::empty(0,2),small(1,1),ok(1,2),result(1,2),bad(1,1),nothing(0,2)\ninteger::status\nok=2\ncall fixed(ok,result,status=status)\nif(status/=0.or.any(result/=6))stop 1\ncall fixed(empty,nothing,status=status)\nif(status/=9)stop 2\ncall fixed(small,bad,status=status)\nif(status/=9)stop 3\nend program\n'
        (self.root/'native_check.f90').write_text(native,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            exe=folder/'native.exe';run(['gfortran',*flags,self.root/'native_check.f90',library,'-o',exe],folder);run([exe],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON="""import ctypes as C,os,shutil,sys
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
r=api.fixed([[2.,3.]]);assert r.status==0;np.testing.assert_array_equal(r.outputs['y'],[[6.,9.]])
for shape in ((0,2),(1,1)):
 try:r=api.fixed(np.zeros(shape))
 except ValueError:pass
 else:assert r.status==9
"""
CLIENT="""#include "adapter.h"
int main(void){double x[2]={2,3},y[2];int status;
example_fixed(1,2,x,y,0,0,&status);if(status||y[0]!=6||y[1]!=9)return 1;
example_fixed(0,2,x,y,0,0,&status);if(status!=9)return 2;
example_fixed(1,1,x,y,0,0,&status);return status==9?0:3;}
"""
