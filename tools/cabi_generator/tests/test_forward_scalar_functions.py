# SPDX-License-Identifier: MIT
"""Scalar callback forwarding, nullable derivatives and foreign-call reentry."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

SOURCE = '''module callback_provider
use iso_c_binding,only:c_double
implicit none
abstract interface
 function native_function(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! evaluation point
  real(c_double) :: value !! function value
 end function
end interface
end module
module original
use iso_c_binding,only:c_double
use callback_provider,only:local_function=>native_function
implicit none
private
public :: evaluate
contains
recursive subroutine evaluate(x,f,fp,fpp,y,presence,status)
 real(c_double),intent(in) :: x(:) !! shape (n); points, n=size(x)>=0
 procedure(local_function) :: f !! required function
 procedure(local_function),optional :: fp,fpp !! optional derivative functions
 real(c_double),intent(out) :: y(:) !! shape (n); mapped values
 integer,intent(out) :: presence !! derivative presence mask
 integer,intent(out) :: status !! zero on success
 integer :: i
 presence=0
 if(present(fp))presence=presence+1
 if(present(fpp))presence=presence+2
 do i=1,size(x)
  y(i)=f(x(i))
  if(present(fp))y(i)=y(i)+10*fp(x(i))
  if(present(fpp))y(i)=y(i)+100*fpp(x(i))
 end do
 status=0
end subroutine
end module
'''


class ForwardScalarFunctionTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native = self.root/'native.f90'
        self.native.write_text(SOURCE, encoding='ascii')
        docs = dict(x='evaluation points', y='mapped values', f='required scalar function',
                    fp='optional first derivative', fpp='optional second derivative',
                    presence='native derivative presence mask', status='zero success')
        rule = dict(source='native.f90', module='callback_provider', interface='native_function',
                    category='real', rank=0, lifetime='call', mode='scalar_function')
        self.bridge = dict(schema_version=1, source='native.f90', native_module='original',
            module='example_optional', kind_module='iso_c_binding', kind_name='c_double',
            status_argument='status', invalid_status=9, output='optional.f90', entries=[dict(
                name='evaluate', target='evaluate', shapes=dict(x=['n'], y=['n']),
                description='Forward scalar functions with native optional presence.',
                argument_docs=docs, callback_adapters={n: copy.deepcopy(rule) for n in ('f','fp','fpp')})])
        self.config['argument_docs'] = dict(n='point count, >=0')
        self.config['subroutines'] = dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name='n', minimum=0)], shapes=dict(x=['n'], y=['n']),
            status_argument='status', invalid_status=9, shape_contract=True, recursive_adapter=True,
            description='Evaluate scalar callbacks.', argument_docs=dict(docs,
                f_context='borrowed function context', fp_context='borrowed derivative context',
                fpp_context='borrowed second-derivative context'), nullable_callbacks=['fp','fpp'],
            callbacks={n: dict(interface='fb_scalar_real_function', signature='real_to_real',
                               context=n+'_context') for n in ('f','fp','fpp')}))
        self.emit()

    def emit(self):
        outputs = forward_bridges.artifacts(self.bridge, self.root)
        for path, text in outputs.items():
            path.write_text(text, encoding='ascii')
        return outputs

    def test_metadata_and_rejections(self):
        self.assertEqual(self.emit(), self.emit())
        text = self.source.read_text()
        self.assertIn('nullify(fb_callback_fp)', text)
        self.assertIn('value=fb_callback_fp(x)', text)
        self.assertNotIn('=> null()', text)
        generate.generate(self.config, self.root)
        base = copy.deepcopy(self.bridge)
        for change in (dict(rank=True), dict(rank=1), dict(category='complex'),
                       dict(lifetime='persistent'), dict(interface='missing'),
                       dict(module='original'), dict(source=None), dict(mode='unknown')):
            self.bridge = copy.deepcopy(base)
            self.bridge['entries'][0]['callback_adapters']['f'].update(change)
            with self.assertRaises(ValueError):
                self.emit()
        self.bridge = base
        for source in (SOURCE.replace('function native_function', 'pure function native_function', 1),
                       SOURCE.replace('intent(in) :: x !!', 'intent(out) :: x !!'),
                       SOURCE.replace('real(c_double) :: value !!', 'integer :: value !!')):
            self.native.write_text(source, encoding='ascii')
            with self.assertRaises(ValueError):
                self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        parameters = re.search(r'void example_evaluate\(([^;]+)\);',
                               (self.root/'adapter.h').read_text())[1]
        values = dict(n='3', x='x', f='scalar', f_context='&c0', fp='p?scalar:NULL',
            fp_context='&c1', fpp='q?scalar:NULL', fpp_context='&c2', y='y',
            presence='&presence', status='&status')
        arguments = re.findall(r'\barg_(\w+)\b', parameters)
        call = 'example_evaluate('+','.join(values[n] for n in arguments)+');'
        null = dict(values, f='NULL')
        missing = 'example_evaluate('+','.join(null[n] for n in arguments)+');'
        client = CLIENT.replace('CALL', call).replace('MISSING', missing)
        (self.root/'client.c').write_text(client, encoding='ascii')
        (self.root/'check.py').write_text(PYTHON, encoding='ascii')
        for label, flags in (('checked', ['-O0','-g','-fcheck=all','-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90',
                 '-o', library], folder)
            for compiler, standard in (('gcc','c11'), ('g++','c++11')):
                if shutil.which(compiler):
                    executable = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c', library, '-o', executable], folder)
                    run([executable], folder)
            run(['python', self.root/'check.py', self.root/'python', library], folder)


CLIENT = '''#include "adapter.h"
#include <stddef.h>
struct context { double shift; int calls; };
static double scalar(double x,void *ptr){
 struct context *c=(struct context*)ptr;c->calls++;return x+c->shift;
}
int main(void){
double x[3]={1,2,4},y[3];int presence,status;
for(int p=0;p<2;p++)for(int q=0;q<2;q++){
 struct context c0={1,0},c1={2,0},c2={3,0};
 CALL
 if(status || presence!=p+2*q)return 1;
 for(int i=0;i<3;i++)if(y[i]!=x[i]+1+10*p*(x[i]+2)+100*q*(x[i]+3))return 2;
 if(c0.calls!=3 || c1.calls!=3*p || c2.calls!=3*q)return 3;
 y[0]=-99;presence=-99;
 MISSING
 if(status!=9 || y[0]!=-99 || presence!=-99)return 4;
}return 0;}
'''

PYTHON = '''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(pair):
 p,q=pair
 r=api.evaluate([1.,2.,4.],lambda x:x+1,
   (lambda x:x+2) if p else None,(lambda x:x+3) if q else None)
 assert r.status==0 and r.outputs['presence']==p+2*q
 x=np.array([1.,2.,4.])
 np.testing.assert_array_equal(r.outputs['y'],x+1+10*p*(x+2)+100*q*(x+3))
 return True
pairs=[(p,q) for p in (0,1) for q in (0,1)]
for pair in pairs:check(pair)
r=api.evaluate([],lambda x:x);assert r.status==0 and r.outputs['y'].size==0
out=np.full(3,-99.)
class Failure(BaseException):pass
error=Failure('callback');seen=[]
def broken(x):seen.append(x);raise error
try:api.evaluate([1.,2.,4.],lambda x:x,broken,out={'y':out})
except Failure as exc:assert exc is error
else:raise AssertionError('callback exception swallowed')
assert len(seen)==1;np.testing.assert_array_equal(out,-99)
def nested(x):return api.evaluate([x],lambda t:t+1).outputs['y'][0]
np.testing.assert_array_equal(api.evaluate([1.,2.],nested).outputs['y'],[2.,3.])
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,pairs*4))
'''

del _Fixture
