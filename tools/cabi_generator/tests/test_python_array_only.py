# SPDX-License-Identifier: MIT
"""Generate useful array-only packages without an unrelated scalar provider."""
import copy
import os
import shutil
import unittest
import generate
import generate_python
import test_optional_arrays as fixture
from test_generator import run


class ArrayOnlyPackageTests(unittest.TestCase):
    setUp = fixture.OptionalArrayTests.setUp
    python_outputs = fixture.OptionalArrayTests.python_outputs

    def test_array_only_schema_and_protected_output(self):
        self.policy['groups']={}
        outputs=self.python_outputs()
        generated=outputs[self.root/'python/example/_generated.py']
        self.assertIn('class Optional(ArrayGroup):',generated)
        self.assertNotIn('class Arithmetic',generated)
        baseline=copy.deepcopy(self.policy)
        for arrays in ({},None,[],{'optional':None}):
            self.policy=copy.deepcopy(baseline);self.policy['array_groups']=arrays
            with self.assertRaises(ValueError):self.python_outputs()
        self.policy=copy.deepcopy(baseline)
        for scalar in (None,[],False):
            self.policy['groups']=scalar
            with self.assertRaises(ValueError):self.python_outputs()
        self.policy=copy.deepcopy(baseline)
        self.policy['output_directory']='.'
        # An input named as an output must still be protected without scalar groups.
        self.config['source']='_generated.py'
        (self.root/'_generated.py').write_text(fixture.SOURCE,encoding='ascii')
        with self.assertRaisesRegex(ValueError,'overwrite'):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_compiled_array_only_api(self):
        self.policy['groups']={}
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script='''import ctypes as C,os,shutil,sys
sys.path.insert(0,sys.argv[1])
from example._generated import API
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=API(sys.argv[2])
assert not hasattr(api,'arithmetic')
assert api.optional.summarize([1.,2.]).outputs['total']==3
assert api.optional.summarize([1.,2.],mean=[.5,.5],cov=[[1.,2.],[3.,4.]]).outputs['total']==314
'''
        (self.root/'check.py').write_text(script,encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir()
            library=folder/('array.dll' if os.name=='nt' else 'libarray.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
