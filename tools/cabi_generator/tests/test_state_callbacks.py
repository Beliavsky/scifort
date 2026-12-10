# SPDX-License-Identifier: MIT
"""Independent one/two-vector callbacks with explicit state and failure transactions."""
import copy
import json
import shutil
import unittest

from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import test_state_codecs as codecs
import generate


PREFIX = codecs.SOURCE[:codecs.SOURCE.index('module example_samples')]
SOURCE = PREFIX+'''module example_optional
use iso_c_binding, only: c_double
use example_codec, only: counter_state
implicit none
private
public :: evaluate_one,evaluate_two
abstract interface
 pure function one(x) result(value)
  import c_double
  implicit none
  real(c_double), intent(in) :: x(:) !! first vector; unrestricted length
  real(c_double) :: value
 end function
 pure function two(x,y) result(value)
  import c_double
  implicit none
  real(c_double), intent(in) :: x(:) !! first vector; unrestricted length
  real(c_double), intent(in) :: y(:) !! second vector; independent unrestricted length
  real(c_double) :: value
 end function
end interface
contains
recursive subroutine evaluate_one(x,func,state,result,status)
 !! @dimension nx = size(x)
 !! @require nx >= 0
 real(c_double), intent(in) :: x(:) !! shape (nx); input values
 procedure(one) :: func !! vector statistic
 type(counter_state), intent(inout) :: state !! explicit counter
 real(c_double), allocatable, intent(out) :: result(:) !! shape (nx); prefix statistics
 integer, intent(out) :: status !! 0 success; 2 negative data after evaluation
 integer :: i
 allocate(result(size(x)))
 do i=1,size(x)
  state%value=state%value+1
  result(i)=func(x(:i))+real(state%value,c_double)
 end do
 status=0
 if(any(x<0)) status=2
end subroutine
recursive subroutine evaluate_two(x,y,func,state,result,status)
 !! @dimension nx = size(x)
 !! @dimension ny = size(y)
 !! @require nx >= 0
 !! @require ny >= 0
 real(c_double), intent(in) :: x(:) !! shape (nx); first input vector
 real(c_double), intent(in) :: y(:) !! shape (ny); independent second input vector
 procedure(two) :: func !! two-vector statistic
 type(counter_state), intent(inout) :: state !! explicit counter
 real(c_double), allocatable, intent(out) :: result(:) !! shape (nx); prefix statistics
 integer, intent(out) :: status !! 0 success; 2 negative data after evaluation
 integer :: i
 allocate(result(size(x)))
 do i=1,size(x)
  state%value=state%value+1
  result(i)=func(x(:i),y)+real(state%value,c_double)
 end do
 status=0
 if(any(x<0)) status=2
end subroutine
end module
'''


class StateCallbackTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE, encoding='ascii')
        self.config['argument_docs'] = dict(nx='first length', ny='second length', x='first values',
            y='second values', func='statistic', context='borrowed context', state='explicit counter',
            result='prefix statistics', status='call status')
        self.config['subroutines'] = {}
        for name, interface, signature in (('evaluate_one', 'one', 'real_vector_to_real'),
                                           ('evaluate_two', 'two', 'two_real_vectors_to_real')):
            dimensions = [dict(name='nx', minimum=0)]
            shapes = dict(x=['nx'], result=['nx'])
            if interface == 'two':
                dimensions.append(dict(name='ny', minimum=0))
                shapes['y'] = ['ny']
            self.config['subroutines'][name] = dict(symbol='example_'+name,
                dimensions=dimensions, shapes=shapes, status_argument='status', invalid_status=1,
                description='Evaluate explicit-state prefix statistics.', shape_contract=True,
                callbacks=dict(func=dict(interface=interface, signature=signature, context='context')),
                state_codecs=dict(state=dict(module='example_codec', type_module='example_codec',
                    type='counter_state', load='decode', store='encode', length=2, invalid_status=3)),
                allocatable_outputs=['result'], output_error_status=4)

    def test_metadata_and_rejected_signatures(self):
        outputs = generate.generate(self.config, self.root)
        self.assertEqual(outputs, generate.generate(self.config, self.root))
        header = outputs[self.root/'adapter.h']
        self.assertIn('double (*arg_func)(int, const double *, int, const double *, void *)', header)
        self.assertIn('double (*arg_func)(int, const double *, void *)', header)
        coverage = json.loads(outputs[self.root/'coverage.json'])['procedures']
        self.assertEqual(coverage[1]['callbacks']['func']['signature'], 'two_real_vectors_to_real')
        self.assertEqual(coverage[1]['state_codecs']['state']['length'], 2)
        baseline = copy.deepcopy(self.config)
        for signature in ('real_vector_to_real', 'unsupported'):
            self.config = copy.deepcopy(baseline)
            self.config['subroutines']['evaluate_two']['callbacks']['func']['signature'] = signature
            with self.assertRaises(ValueError):
                generate.generate(self.config, self.root)
        self.config = baseline
        for source in (SOURCE.replace('y(:) !! second vector', 'y(:,:) !! second vector'),
                       SOURCE.replace('pure function two', 'function two'),
                       SOURCE.replace('procedure(two) ::', 'procedure(two), pointer ::'),
                       SOURCE.replace('intent(in) :: y(:) !! second vector',
                                      'intent(out) :: y(:) !! second vector')):
            self.source.write_text(source, encoding='ascii')
            with self.assertRaises(ValueError):
                generate.generate(self.config, self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python_transactions(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        client = self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
static double statistic(int nx, const double *x, int ny, const double *y, void *ctx) {
 double value=*(const double *)ctx; int i;
 for(i=0;i<nx;i++) value+=x[i];
 for(i=0;i<ny;i++) value-=y[i];
 return value;
}
int main(void) {
 double x[2]={1,2},y[1]={10},out[2]={-77,-77},context=4;
 int64_t state[2]={10,11}; int status;
 example_evaluate_two(2,1,x,y,NULL,NULL,state,out,&status);
 if(status!=1 || state[0]!=10 || out[0]!=-77) return 1;
 example_evaluate_two(2,1,x,y,statistic,&context,state,out,&status);
 if(status || state[0]!=12 || state[1]!=13 || out[0]!=6 || out[1]!=9) return 2;
 example_evaluate_two(2,0,x,y,statistic,&context,state,out,&status);
 return status || state[0]!=14 || out[0]!=18 || out[1]!=21;
}
''', encoding='ascii')
        script = self.root/'check.py'
        script.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
from threading import Event
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import StateBuffer
lib=C.CDLL(sys.argv[2]);api=Optional(lib)
def state():return StateBuffer(lib,[10,11])
def two(x,y):
 assert not x.flags.writeable and not y.flags.writeable
 return x.sum()-y.sum()
s=state();r=api.evaluate_two(s,[1.,2.,3.],[10.,20.],two)
assert r.status==0
np.testing.assert_array_equal(r.outputs['result'],[-18,-15,-11])
np.testing.assert_array_equal(s.state,[13,14])
s=state();r=api.evaluate_two(s,[1.,2.,3.],[],two)
np.testing.assert_array_equal(r.outputs['result'],[12,15,19])
s=state();r=api.evaluate_one(s,[1.,2.,3.],np.sum)
np.testing.assert_array_equal(r.outputs['result'],[12,15,19])
assert api.evaluate_two(state(),[],[1.,2.],two).outputs['result'].shape==(0,)
retained=[]
def keep(x,y):
 retained.extend((x,y));return x.sum()-y.sum()
api.evaluate_two(state(),[1.,2.],[4.,5.,6.],keep)
np.testing.assert_array_equal(retained[1],[4,5,6])
np.testing.assert_array_equal(retained[0],[1])
class Failure(BaseException):pass
error=Failure('callback error');s=state();out=np.full(3,-77.)
def broken(x,y):
 if x.size==2:raise error
 return two(x,y)
try:api.evaluate_two(s,[1.,2.,3.],[4.],broken,out={'result':out})
except Failure as caught:assert caught is error
else:raise AssertionError('exception swallowed')
np.testing.assert_array_equal(s.state,[10,11])
np.testing.assert_array_equal(out,[-77,-77,-77])
r=api.evaluate_two(s,[1.,2.,3.],[4.],two,out={'result':out})
assert r.status==0 and r.outputs['result'] is out
np.testing.assert_array_equal(s.state,[13,14])
# Native error policy is preserved: the codec exports advancement, outputs stay staged.
s=state();out[:]=-77
r=api.evaluate_two(s,[1.,2.,-3.],[4.],two,out={'result':out})
assert r.status==2
np.testing.assert_array_equal(s.state,[13,14]);np.testing.assert_array_equal(out,[-77]*3)
invalid=StateBuffer(lib,[-1,1]);r=api.evaluate_two(invalid,[1.],[],two)
assert r.status==3;np.testing.assert_array_equal(invalid.state,[-1,1])
for bad in ([1.],1+2j,'bad'):
 s=state();out[:]=-77
 try:api.evaluate_two(s,[1.,2.,3.],[],lambda x,y:bad,out={'result':out})
 except TypeError:pass
 else:raise AssertionError('invalid result accepted')
 np.testing.assert_array_equal(s.state,[10,11]);np.testing.assert_array_equal(out,[-77]*3)
# Nested calls on independent states work; reuse of an active state is rejected atomically.
def nested(x,y):
 return api.evaluate_one(state(),[1.],np.sum).outputs['result'][0]+x.sum()-y.sum()
np.testing.assert_array_equal(api.evaluate_two(state(),[1.],[2.],nested).outputs['result'],[22])
s=state()
def reenter(x,y):return api.evaluate_one(s,[1.],np.sum).outputs['result'][0]
try:api.evaluate_two(s,[1.],[2.],reenter)
except RuntimeError:pass
else:raise AssertionError('same-state reentry accepted')
np.testing.assert_array_equal(s.state,[10,11])
assert api.evaluate_one(s,[1.],np.sum).status==0
entered,proceed=Event(),Event();s=state()
def pause(x,y):
 entered.set();assert proceed.wait(10);return two(x,y)
with ThreadPoolExecutor(max_workers=2) as pool:
 future=pool.submit(api.evaluate_two,s,[1.],[2.],pause)
 assert entered.wait(10)
 try:api.evaluate_one(s,[1.],np.sum)
 except RuntimeError:pass
 else:raise AssertionError('concurrent state reuse accepted')
 finally:proceed.set()
 assert future.result(timeout=10).status==0
with ThreadPoolExecutor(max_workers=4) as pool:
 result=list(pool.map(lambda i:api.evaluate_two(state(),[float(i)],[],two).outputs['result'][0],range(20)))
np.testing.assert_array_equal(result,np.arange(20)+11)
''', encoding='ascii')
        for index, flags in enumerate((['-O0', '-g', '-fcheck=all', '-fbacktrace'], ['-O3'])):
            folder = self.root/str(index)
            folder.mkdir()
            lib = folder/('example.dll' if __import__('os').name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.source, self.root/'adapter.f90', '-o', lib], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror',
                         '-I', self.root, client, lib, '-o', exe], folder)
                    run([exe], folder)
            run(['python', script, self.root/'python', lib], folder)


del _Fixture
