# SPDX-License-Identifier: MIT
"""Reviewed C dimension ceilings reject unsupported sizes before native access."""
import copy
import json
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

class DimensionMaximumTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.config['subroutines']['summarize']['dimension_maxima']={'n':3}

    def test_validation_and_metadata(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        coverage=json.loads(outputs[self.root/'coverage.json'])
        self.assertEqual(coverage['procedures'][0]['dimension_maxima'],{'n':3})
        original=copy.deepcopy(self.config)
        for rule in ({},{'unknown':3},{'n':True},{'n':-1},{'n':0},{'n':2**31}):
            self.config=copy.deepcopy(original)
            self.config['subroutines']['summarize']['dimension_maxima']=rule
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=generate.generate(self.config,self.root);outputs.update(self.python_outputs())
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        parameters=re.search(r'void example_summary\(([^;]+)\);',header)[1]
        values=dict(n='n',x='x',total='&total',status='&status',use_mean='0',mean='NULL',use_cov='0',cov='NULL')
        call='example_summary('+','.join(values[n] for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
#include <stddef.h>
int main(void){double x[4]={1.,2.,3.,4.},total=-71.;int n=3,status;
CALL
if(status || total!=6.)return 1;
n=4;total=-71.;
CALL
if(status!=1 || total!=-71.)return 2;
return 0;}
'''.replace('CALL',call),encoding='ascii')
        (self.root/'check.py').write_text('''import ctypes as C,sys,os,shutil
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
assert api._specs['summarize']['dimension_maxima']=={'n':3}
r=api.summarize(np.arange(1.,4.));assert r.status==0 and r.outputs['total']==6.
try:api.summarize(np.arange(4.))
except ValueError as error:assert 'maximum' in str(error)
else:raise AssertionError('oversized input accepted')
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                target=folder/(compiler+'-maximum.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',target],folder)
                run([target],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)

del _Fixture
