# SPDX-License-Identifier: MIT
"""Preserve optional exact-width scalar presence and signed integer endpoints."""
import os
import re
import shutil
import unittest
import generate
import forward_bridges
import test_forward_objects as fixture
from test_generator import run


class OptionalIntegerKindTests(unittest.TestCase):
    setup_fixture=fixture.ForwardObjectTests.setup_fixture
    emit=fixture.ForwardObjectTests.emit
    python_outputs=fixture.ForwardObjectTests.python_outputs

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        self.native.write_text('''module example_codec
use iso_c_binding,only:c_double
use iso_fortran_env,only:int64
implicit none
private
public::echo
contains
recursive subroutine echo(value,presence,returned,status)
 integer(int64),intent(in),optional::value !! optional signed value
 integer,intent(out)::presence !! whether the argument was present
 integer(int64),intent(out)::returned !! supplied value, or an absence sentinel
 integer,intent(out)::status !! completion
 presence=0
 returned=-99_int64
 if(present(value))then
  presence=1
  returned=value
 end if
 status=0
end subroutine
end module
''',encoding='ascii')
        rule=dict(module='iso_fortran_env',kind='int64',bits=64)
        docs=dict(value='optional exact signed value',presence='presence indicator',
                  returned='exact value or absence sentinel',status='call completion')
        self.bridge.update(native_module='example_codec',entries=[dict(name='echo',target='echo',description='Forward optional signed value.',
            shapes={},argument_docs=docs,integer_kinds=dict(value=rule,returned=rule))])
        for key in ('owned_types','ownership_registry','properties','value_constructors'):
            self.bridge.pop(key,None)
        self.config['excluded']={}
        self.config['subroutines']=dict(echo=dict(symbol='example_echo',dimensions=[],shapes={},
            scalar_only=True,shape_contract=True,recursive_adapter=True,status_argument='status',invalid_status=9,
            description='Forward optional signed value.',argument_docs=dict(docs,has_value='presence flag'),
            optional_scalars=dict(value='has_value'),integer_kinds=dict(value=rule,returned=rule)))
        self.policy['array_groups']['optional'].update(output_dimensions={},dimension_defaults={})
        self.emit()

    def test_reject_optional_output_and_array_kinds(self):
        original=self.native.read_text()
        for declaration in ('integer(int64),intent(out),optional::value',
                            'integer(int64),intent(in),optional::value(:)'):
            with self.subTest(declaration=declaration):
                self.native.write_text(original.replace(
                    'integer(int64),intent(in),optional::value',declaration),encoding='ascii')
                with self.assertRaisesRegex(ValueError,'integer kinds require'):
                    forward_bridges.artifacts(self.bridge,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
        (self.root/'check.py').write_text('''import ctypes as C,os,shutil,sys
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
assert api.echo().outputs==dict(presence=0,returned=-99)
for value in (0,-1,2**31,2**63-1,-2**63):
 r=api.echo(value)
 assert r.status==0 and r.outputs==dict(presence=1,returned=value)
for value in (2**63,-2**63-1,True,.5):
 try:api.echo(value)
 except (ValueError,TypeError,OverflowError):pass
 else:raise AssertionError('invalid integer accepted')
''',encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_echo\(([^;]+)\);',header)[1])
        def call(flag,value):
            args=dict(has_value=flag,value=value,presence='&presence',returned='&returned',status='&status')
            return 'example_echo('+','.join(args[n] for n in names)+');'
        client=self.root/'client.c';client.write_text('\n'.join(['#include "adapter.h"',
            'int main(void){int status,presence;int64_t returned;',call('0','INT64_MAX'),
            'if(status||presence||returned!=-99)return 1;',call('1','INT64_MIN'),
            'if(status||presence!=1||returned!=INT64_MIN)return 2;',call('2','0'),
            'if(status!=9)return 3;','return 0;}'])+'\n',encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir()
            lib=folder/('sample.dll' if os.name=='nt' else 'sample.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
            run(['python',self.root/'check.py',self.root/'python',lib],folder)
            for compiler,std in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe');run([compiler,'-std='+std,'-pedantic-errors','-Wall',
                        '-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
