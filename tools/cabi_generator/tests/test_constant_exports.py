# SPDX-License-Identifier: MIT
"""Read compiled scalar PARAMETER values without evaluating Fortran initializers."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate
import pipeline

SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
integer,parameter :: base=7
integer,parameter,public :: limit=6*base,negative=-7
real(c_double),parameter,public :: threshold=acos(-1.0_c_double)
complex(c_double),parameter,public :: phase=cmplx(-0.0_c_double,2.5_c_double,kind=c_double)
logical,parameter,public :: available=.true.
integer,public :: mutable=1
integer,parameter,public :: array_value(2)=[1,2]
character(*),parameter,public :: label='example'
public :: passthrough
contains
pure subroutine passthrough(x,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); input vector
 real(c_double),intent(out) :: y(:) !! shape (n); copied vector
 integer,intent(out) :: status !! zero on success
 y=x
 status=0
end subroutine
end module
'''


class ConstantExportTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='input extent',x='input values',y='copied values',status='call status')
        self.config['subroutines']=dict(passthrough=dict(symbol='example_copy',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
            status_argument='status',invalid_status=9,description='Copy values.',shape_contract=True))
        self.config['constants']={n:dict(symbol='example_'+n,description='Read native '+n+'.')
                                  for n in ('limit','negative','threshold','phase','available')}
        self.config['constants']['available']['logical_values']={'false':-3,'true':8}
        self.config['excluded']={n:'Unsupported constant type or mutable value.' for n in ('mutable','array_value','label')}
        self.config['outputs']['shape_documentation']='shapes.md'

    def test_declarations_metadata_and_rejections(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        code=output[self.root/'adapter.f90']
        self.assertNotIn('value=42',code)
        self.assertIn('Read native limit.',code)
        records=json.loads(output[self.root/'coverage.json'])['procedures']
        limit=next(r for r in records if r['procedure']=='limit')
        self.assertTrue(limit['native_constant']);self.assertEqual(limit['native_constant_type'],'integer')
        self.assertIn('Initializers are not evaluated',output[self.root/'shapes.md'])
        baseline=copy.deepcopy(self.config)
        for name in ('mutable','array_value','label'):
            self.config=copy.deepcopy(baseline)
            self.config['excluded'].pop(name)
            self.config['constants'][name]=dict(symbol='example_bad',description='Rejected value.')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        for rule in ({'symbol':'bad','description':'bad\nline'},
                     {'symbol':'bad','description':'bad */ text'},
                     {'symbol':'bad','description':'bad','logical_values':{'false':0,'true':1}},
                     {'symbol':'example_copy','description':'duplicate symbol'}):
            self.config=copy.deepcopy(baseline);self.config['constants']['limit']=rule
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.config['constants']['available'].pop('logical_values')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.source.write_text(SOURCE.replace('integer,parameter,public :: limit','integer(kind=8),parameter,public :: limit'))
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    def test_constant_only_pipeline_and_order_independent_coverage(self):
        self.config['excluded']['passthrough']='Not selected by the constant-only manifest.'
        self.config['subroutines']={}
        self.python_outputs()
        (self.root/'batch.json').write_text('["arrays.json"]')
        policy=dict(schema_version=1,c_manifests='batch.json',python_policy='python.json',
            source_directories=['.'],build_manifest='plan.json',coverage_report='interfaces.json',
            aggregate_header='all.h',aggregate_header_guard='EXAMPLE_ALL_H')
        path=self.root/'pipeline.json';path.write_text(json.dumps(policy))
        # Include the independent scalar manifest used by the Python fixture.
        (self.root/'batch.json').write_text('["arrays.json","scalar.json"]')
        output=pipeline.artifacts(path,self.root)
        report=json.loads(output[self.root/'interfaces.json'])
        row=next(r for r in report['procedures'] if r['procedure']=='limit')
        self.assertEqual(row['array_adapter'],'example_limit');self.assertTrue(row['native_constant'])
        self.assertEqual(row['python'],'optional.limit')
        native=copy.deepcopy(self.config);excluded=copy.deepcopy(native)
        excluded['excluded'].update({n:'Selected by another manifest.' for n in native['constants']})
        excluded['constants']={}
        python=json.loads((self.root/'python.json').read_text())
        scalar=json.loads((self.root/'scalar.json').read_text())
        a=pipeline.coverage([native,excluded,scalar],python,self.root)
        b=pipeline.coverage([excluded,native,scalar],python,self.root)
        ra=next(r for r in a['procedures'] if r['procedure']=='limit')
        rb=next(r for r in b['procedures'] if r['procedure']=='limit')
        for row in (ra,rb):
            self.assertEqual(row['array_adapter'],'example_limit');self.assertNotIn('c_manifest_exclusion',row)
        self.assertEqual(ra,rb)

    def test_coverage_preserves_array_procedures_after_exclusion(self):
        self.python_outputs()
        native=copy.deepcopy(self.config);excluded=copy.deepcopy(native)
        excluded['excluded'].update({n:'Selected by another manifest.' for n in (
            *native['constants'],*native['subroutines'])})
        excluded['constants']={};excluded['subroutines']={}
        python=json.loads((self.root/'python.json').read_text())
        scalar=json.loads((self.root/'scalar.json').read_text())
        first=pipeline.coverage([native,excluded,scalar],python,self.root)
        second=pipeline.coverage([excluded,native,scalar],python,self.root)
        a=next(r for r in first['procedures'] if r['procedure']=='passthrough')
        b=next(r for r in second['procedures'] if r['procedure']=='passthrough')
        self.assertEqual(a,b);self.assertEqual(a['array_adapter'],'example_copy')
        self.assertNotIn('c_manifest_exclusion',a)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_and_recompiled_values(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <math.h>
int main(void){int iv,status;double rv,z[2];
example_limit(&iv,&status);if(status || iv!=42)return 1;
example_negative(&iv,&status);if(status || iv!=-7)return 2;
example_available(&iv,&status);if(status || iv!=8)return 3;
example_threshold(&rv,&status);if(status || fabs(rv-acos(-1.))>1e-15)return 4;
example_phase(z,&status);if(status || !signbit(z[0]) || z[1]!=2.5)return 5;
return 0;}
''',encoding='ascii')
        check=self.root/'check.py'
        check.write_text('''import ctypes as C,sys,math
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
assert api.limit()==int(sys.argv[3]);assert api.negative()==-7
assert api.available() is (sys.argv[4]=='true')
assert abs(api.threshold()-math.pi)<1e-15
value=api.phase();assert math.copysign(1,value.real)==-1 and value.imag==2.5
out=np.array(0j);assert api.phase(out=out)==value and out==value
np.testing.assert_array_equal(api.passthrough([1,2]).outputs['y'],[1,2])
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(lambda _:api.limit(),range(32)))==[int(sys.argv[3])]*32
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,*(['-lm'] if __import__('os').name!='nt' else []),'-o',target],folder)
                    run([target],folder)
            run(['python',check,self.root/'python',lib,'42','true'],folder)
        # Reuse the same generated Fortran/Python. The new native module decides values.
        self.source.write_text(SOURCE.replace('base=7','base=9').replace('available=.true.','available=.false.'))
        folder=self.root/'changed';folder.mkdir();lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
        run(['gfortran','-O3','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
        run(['python',check,self.root/'python',lib,'54','false'],folder)


del _Fixture
