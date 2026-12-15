# SPDX-License-Identifier: MIT
"""Optional logical arrays retain absence through ordinary explicit C buffers."""
import copy
import os
import re
import shutil
import unittest
import test_forward_logical_inputs as fixture
from test_generator import run
import generate


SOURCE = fixture.SOURCE.replace(
    'logical,intent(in)::mask', 'logical,intent(in),optional::mask').replace(
    ' if(any(shape(x)/=shape(mask)))return',
    ' if(present(mask))then\n if(any(shape(x)/=shape(mask)))return').replace(
    ' y=merge(x,cmplx(0.0_c_double,0.0_c_double,c_double),mask)',
    ' y=merge(x,cmplx(0.0_c_double,0.0_c_double,c_double),mask)\n else\n y=x\n end if')


class OptionalLogicalInputTests(unittest.TestCase):
    setup_fixture = fixture.LogicalInputTests.setup_fixture
    python_outputs = fixture.LogicalInputTests.python_outputs
    emit = fixture.LogicalInputTests.emit

    def setUp(self):
        fixture.LogicalInputTests.setUp(self)
        self.native.write_text(SOURCE, encoding='ascii')
        self.config['subroutines']['evaluate']['optional_arrays'] = {'mask': 'has_mask'}
        self.config['argument_docs']['has_mask'] = 'zero absent; one present'
        self.policy['array_groups']['optional']['dimension_defaults'] = {
            'evaluate': dict(nm=0, mm=0)}
        self.emit()

    def test_policy_validation_and_reproducibility(self):
        self.assertEqual(self.emit(), self.emit())
        generate.generate(self.config, self.root)
        for declaration in ('logical,intent(inout),optional::mask',
                            'logical,allocatable,intent(in),optional::mask',
                            'logical,target,intent(in),optional::mask',
                            'logical(c_double),intent(in),optional::mask'):
            self.native.write_text(SOURCE.replace(
                'logical,intent(in),optional::mask', declaration))
            with self.assertRaises(ValueError):
                self.emit()
        self.native.write_text(SOURCE.replace('optional::mask(:,:)', 'optional::mask(2,3)'))
        with self.assertRaises(ValueError):
            self.emit()
        self.native.write_text(SOURCE)
        original = copy.deepcopy(self.bridge)
        self.bridge['entries'][0]['copy_optional_arrays'] = dict(allocation_status=8)
        with self.assertRaisesRegex(ValueError, 'numeric'):
            self.emit()
        self.bridge = original
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran'), 'GNU Fortran required')
    def test_optional_ranks_one_three_and_fifteen_compile(self):
        for rank in (1, 3, 15):
            folder = self.root/('rank'+str(rank))
            folder.mkdir()
            self.native.write_text(SOURCE.replace('(:,:)', '('+','.join(':' for _ in range(rank))+')')
                                   .replace('y(0,0)', 'y('+','.join('0' for _ in range(rank))+')'))
            shapes = {name: [prefix+str(i) for i in range(rank)]
                      for name, prefix in (('x', 'nx'), ('mask', 'nm'), ('y', 'ny'))}
            self.bridge['entries'][0]['shapes'] = shapes
            self.config['subroutines']['evaluate']['shapes'] = shapes
            dims = [d for shape in shapes.values() for d in shape]
            self.config['subroutines']['evaluate']['dimensions'] = [
                dict(name=d, minimum=0) for d in dims]
            self.config['argument_docs'] = {d: 'extent' for d in dims}
            self.config['argument_docs']['has_mask'] = 'zero absent; one present'
            self.emit()
            for path, text in generate.generate(self.config, self.root).items():
                path.write_text(text)
            run(['gfortran', '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-fsyntax-only', self.native, self.source, self.root/'adapter.f90'], folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_function_and_subroutine_clients(self):
        for variant in ('function', 'subroutine'):
            if variant == 'subroutine':
                source = SOURCE.replace('function evaluate(x,mask,status) result(y)',
                                        'subroutine evaluate(x,mask,status,y)').replace(
                    'complex(c_double),allocatable::y(:,:)',
                    'complex(c_double),intent(out)::y(:,:)').replace(
                    ' allocate(y(0,0))\n', '').replace('end function', 'end subroutine')
                self.native.write_text(source)
                self.bridge['entries'][0].pop('result_argument')
                self.emit()
            outputs = self.python_outputs()
            outputs.update(generate.generate(self.config, self.root))
            for path, text in outputs.items():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding='ascii')
            script = self.root/'check.py'
            script.write_text(PYTHON, encoding='ascii')
            params = re.findall(r'\barg_(\w+)\b', re.search(
                r'void example_evaluate\(([^;]+)\);', outputs[self.root/'adapter.h'])[1])

            def call(**overrides):
                values = dict(nx='2', mx='1', nm='2', mm='1', ny='2', my='1',
                              x='x', mask='mask', y='y', status='&status', has_mask='1')
                values.update(overrides)
                return 'example_evaluate('+','.join(values[n] for n in params)+');'

            client = '\n'.join(['#include "adapter.h"',
                'int main(void){int status=0,mask[2]={5,-2};',
                'double x[4]={1,2,3,4},y[4]={17,17,17,17};', call(),
                'if(status||y[0]!=1||y[1]!=2||y[2]!=0||y[3]!=0)return 1;',
                call(mask='0', nm='0', mm='0', has_mask='0'),
                'if(status||y[0]!=1||y[3]!=4)return 2;',
                'mask[0]=4;y[0]=17;y[3]=17;', call(),
                'if(status!=9||y[0]!=17||y[3]!=17)return 3;',
                call(has_mask='2'), 'if(status!=9||y[0]!=17||y[3]!=17)return 4;',
                call(nm='1'), 'if(status!=9||y[0]!=17||y[3]!=17)return 5;',
                'mask[0]=5;', call(nm='1'),
                'if(status!=1||y[0]!=17||y[3]!=17)return 6;',
                call(nx='0', nm='0', ny='0'), 'if(status)return 7;',
                'return 0;}'])
            (self.root/'client.c').write_text(client, encoding='ascii')
            for profile, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                                   ('optimized', ['-O3'])):
                folder = self.root/(variant+'-'+profile)
                folder.mkdir()
                library = folder/('example.dll' if os.name == 'nt' else 'example.so')
                run(['gfortran', *flags, '-std=f2018', '-fimplicit-none',
                     '-Werror=implicit-interface', '-shared', '-fPIC', self.native,
                     self.source, self.root/'adapter.f90', '-o', library], folder)
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                    if shutil.which(compiler):
                        exe = folder/(compiler+'.exe')
                        run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                             '-Werror', '-I', self.root, self.root/'client.c', library,
                             '-o', exe], folder)
                        run([exe], folder)
                run(['python', script, self.root/'python', library], folder)


PYTHON = '''import ctypes as C,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
x=np.arange(6.).reshape(2,3)+1j
mask=np.array([[5,-2,5],[-2,5,-2]],dtype='>i4')
def evaluate(x,mask):return api.evaluate(x,mask,ny=x.shape[0],my=x.shape[1])
for m in (None,mask,mask[:,::-1][:,::-1]):
 r=evaluate(x,m);assert r.status==0,r
 np.testing.assert_array_equal(r.outputs['y'],x if m is None else np.where(m==5,x,0))
for shape in ((0,2),(2,0),(0,0)):
 for m in (None,np.empty(shape,int)):
  r=evaluate(np.empty(shape,complex),m);assert r.status==0,r
  assert r.outputs['y'].shape==shape
out=np.full((2,3),17+3j,order='F')
for m,status in ((np.full((2,3),4),9),(np.full((1,3),5),1)):
 r=api.evaluate(x,m,ny=2,my=3,out={'y':out});assert r.status==status,r
 np.testing.assert_array_equal(out,17+3j)
with ThreadPoolExecutor(max_workers=4) as pool:
 for k,r in enumerate(pool.map(lambda k:evaluate(k*x,None if k%2 else mask),range(12))):
  assert r.status==0,r
  np.testing.assert_array_equal(r.outputs['y'],k*x if k%2 else np.where(mask==5,k*x,0))
'''


if __name__ == '__main__':
    unittest.main()
