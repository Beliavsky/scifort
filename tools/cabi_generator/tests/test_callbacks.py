# SPDX-License-Identifier: MIT
"""Independent compiled synchronous callbacks, context transport and Python failures."""
import copy
import json
import shutil
import unittest

from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


SOURCE = '''module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: summarize
abstract interface
 pure function summary(values) result(value)
  import c_double
  implicit none
  real(c_double), intent(in) :: values(:) !! values to summarize; unrestricted length
  real(c_double) :: value
 end function
end interface
contains
recursive pure subroutine summarize(x,func,y,status)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double), intent(in) :: x(:) !! shape (n); observations
 procedure(summary) :: func !! synchronous vector statistic
 real(c_double), intent(out) :: y(:) !! shape (n); repeated summary including an empty vector
 integer, intent(out) :: status !! zero on success
 y=func(x)+func(x(:0))
 status=0
end subroutine
end module
'''


class CallbackTests(unittest.TestCase):
    python_outputs = _Fixture.python_outputs
    setup_fixture = _Fixture.setUp

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE, encoding='ascii')
        self.config['argument_docs'] = dict(n='count', x='observations', func='statistic',
                                           context='borrowed callback context', y='summaries', status='status')
        self.config['subroutines']['summarize'] = dict(
            symbol='example_summary', dimensions=[dict(name='n', minimum=0)],
            shapes=dict(x=['n'], y=['n']), status_argument='status', invalid_status=1,
            description='Apply a caller statistic.', shape_contract=True,
            callbacks=dict(func=dict(interface='summary', signature='real_vector_to_real', context='context')))

    def test_metadata_and_rejections(self):
        generated = generate.generate(self.config, self.root)
        self.assertEqual(generated, generate.generate(self.config, self.root))
        coverage = json.loads(generated[self.root/'coverage.json'])['procedures'][0]
        self.assertEqual(coverage['callbacks'], self.config['subroutines']['summarize']['callbacks'])
        self.assertEqual(coverage['arguments'], ['x', 'func', 'context', 'y', 'status'])
        self.assertIn('double (*arg_func)(int, const double *, void *)', generated[self.root/'adapter.h'])
        text = self.python_outputs()[self.root/'python/example/_generated.py']
        self.assertIn('def summarize(self, x, func, *, out=None):', text)
        baseline = copy.deepcopy(self.config)
        for mapping in (None, {}, [], {'other': {}},
                        {'func': dict(interface='summary', signature='unknown', context='context')},
                        {'func': dict(interface='summary', signature='real_vector_to_real', context='x')},
                        {'func': dict(interface='summary', signature='real_vector_to_real', context='cg_context')}):
            self.config = copy.deepcopy(baseline)
            self.config['subroutines']['summarize']['callbacks'] = mapping
            with self.assertRaises(ValueError):
                generate.generate(self.config, self.root)
        self.config = baseline
        for key, mapping in (('logical_inputs', {'func': {'false': 0, 'true': 1}}),
                             ('required_optional_scalars', ['func']),
                             ('allocatable_outputs', ['func'])):
            self.config = copy.deepcopy(baseline)
            self.config['subroutines']['summarize'][key] = mapping
            with self.assertRaises(ValueError):
                generate.generate(self.config, self.root)
        self.config = copy.deepcopy(baseline)
        self.config['subroutines']['summarize']['status_argument'] = 'func'
        with self.assertRaises(ValueError):
            generate.generate(self.config, self.root)
        self.config = baseline
        self.source.write_text(SOURCE.replace('procedure(summary) ::',
                                             'procedure(summary), optional ::'), encoding='ascii')
        optional = json.loads(generate.generate(self.config, self.root)[self.root/'coverage.json'])
        self.assertEqual(optional['procedures'][0]['optional_promoted_to_required'], ['func'])
        for source in (SOURCE.replace('pure function summary', 'function summary'),
                       SOURCE.replace('values(:)', 'values(:,:)'),
                       SOURCE.replace('procedure(summary) ::', 'procedure(summary), pointer ::'),
                       SOURCE.replace('real(c_double) :: value', 'integer :: value'),
                       SOURCE.replace('procedure(summary)', 'procedure(missing)'),
                       SOURCE.replace('intent(in) :: values', 'intent(inout) :: values')):
            self.source.write_text(source, encoding='ascii')
            with self.assertRaises(ValueError):
                generate.generate(self.config, self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_compiled_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        client = self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
static double statistic(int n, const double *x, void *context) {
 double value=0; int i; const double factor=*(const double *)context;
 for(i=0;i<n;i++) value+=x[i]*factor;
 return n ? value : 7;
}
int main(void) {
 double x[3]={1,2,3},y[3]={-9,-9,-9},factor=2; int status;
 example_summary(3,x,NULL,&factor,y,&status);
 if(status!=1 || y[0]!=-9) return 1;
 example_summary(-1,x,statistic,&factor,y,&status);
 if(status!=1 || y[0]!=-9) return 2;
 example_summary(3,x,statistic,&factor,y,&status);
 if(status || y[0]!=19 || y[1]!=19 || y[2]!=19) return 3;
 example_summary(0,x,statistic,&factor,y,&status);
 return status || y[0]!=19;
}
''', encoding='ascii')
        script = self.root/'check.py'
        script.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def statistic(x):
 assert not x.flags.writeable
 return 2*x.sum() if x.size else 7
r=api.summarize([1.,2.,3.],statistic)
assert r.status==0
np.testing.assert_array_equal(r.outputs['y'],[19,19,19])
assert api.summarize([],statistic).outputs['y'].shape==(0,)
saved=[]
def retain(x):
 saved.append(x)
 return x.sum()
api.summarize([1.,2.,3.],retain)
assert sorted(a.size for a in saved)==[0,3]
np.testing.assert_array_equal(next(a for a in saved if a.size),[1,2,3])
def nested(x):
 return api.summarize([1.],statistic).outputs['y'][0] if x.size else 0
np.testing.assert_array_equal(api.summarize([3.],nested).outputs['y'],[9])
out=np.full(3,-99.)
class Failure(BaseException):pass
error=Failure('callback error'); calls=[]
def broken(x):
 calls.append(1)
 raise error
try:api.summarize([1.,2.,3.],broken,out={'y':out})
except Failure as caught:assert caught is error
else:raise AssertionError('exception swallowed')
assert len(calls)==1
np.testing.assert_array_equal(out,[-99,-99,-99])
for invalid in (None,123):
 try:api.summarize([1.,2.,3.],invalid,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('noncallable accepted')
for result in ([1.],1+2j,'bad'):
 try:api.summarize([1.,2.,3.],lambda x:result,out={'y':out})
 except TypeError:pass
 else:raise AssertionError('invalid result accepted')
 np.testing.assert_array_equal(out,[-99,-99,-99])
assert api.summarize([1.,2.,3.],statistic,out={'y':out}).outputs['y'] is out
np.testing.assert_array_equal(out,[19,19,19])
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(lambda i:api.summarize([float(i)],statistic).outputs['y'][0],range(20)))
np.testing.assert_array_equal(results,2*np.arange(20)+7)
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

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_two_independent_callback_contexts(self):
        other = 'f'*63
        self.source.write_text(SOURCE.replace('x,func,y,status', 'x,func,other,y,status')
                               .replace('procedure(summary) :: func', 'procedure(summary) :: func,other')
                               .replace('func(x(:0))', 'other(x(:0))')
                               .replace('other', other), encoding='ascii')
        policy = self.config['subroutines']['summarize']
        policy['callbacks'][other] = dict(interface='summary', signature='real_vector_to_real', context='values')
        self.config['argument_docs'].update({other: 'second statistic', 'values': 'second borrowed context'})
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        client = self.root/'two.c'
        client.write_text('''#include "adapter.h"
static double reduce(int n, const double *x, void *context) {
 double total=*(const double *)context; int i;
 for(i=0;i<n;i++) total+=x[i];
 return total;
}
int main(void) {
 double x[1]={2},a=3,b=7,y[1]; int status;
 example_summary(1,x,reduce,&a,reduce,&b,y,&status);
 return status || y[0]!=12;
}
''', encoding='ascii')
        folder = self.root/'two'
        folder.mkdir()
        lib = folder/('example.dll' if __import__('os').name == 'nt' else 'example.so')
        run(['gfortran', '-O0', '-g', '-fcheck=all', '-fbacktrace', '-shared', '-fPIC',
             '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
             self.source, self.root/'adapter.f90', '-o', lib], folder)
        exe = folder/'client.exe'
        run(['gcc', '-std=c11', '-Wall', '-Wextra', '-Werror', '-I', self.root,
             client, lib, '-o', exe], folder)
        run([exe], folder)
        script = self.root/'two.py'
        script.write_text('''import ctypes as C,sys
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
r=api.summarize([2.],lambda x:x.sum()+3,lambda x:7.)
assert r.status==0 and r.outputs['y'][0]==12
''', encoding='ascii')
        run(['python', script, self.root/'python', lib], folder)
        policy['callbacks'][other]['context'] = 'context'
        with self.assertRaises(ValueError):
            generate.generate(self.config, self.root)


del _Fixture
