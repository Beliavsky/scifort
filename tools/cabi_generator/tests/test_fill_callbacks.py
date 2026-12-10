# SPDX-License-Identifier: MIT
"""Compiled state/output callbacks: codec validation, rollback and borrowed C buffers."""
import copy
import shutil
import unittest

from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import test_state_callbacks as states
import generate


SOURCE = states.PREFIX+'''module example_optional
use iso_c_binding, only: c_double
use example_codec, only: counter_state
implicit none
private
public :: produce
abstract interface
 subroutine generator(state,values)
  import counter_state,c_double
  implicit none
  type(counter_state),intent(inout) :: state !! explicit counter
  real(c_double),intent(out) :: values(:) !! generated values; unrestricted length
 end subroutine
 pure function reducer(values) result(value)
  import c_double
  implicit none
  real(c_double),intent(in) :: values(:) !! statistic inputs; unrestricted length
  real(c_double) :: value
 end function
end interface
contains
recursive subroutine produce(state,scale,rvs,statistic,result,ordinary,total,status)
 !! @dimension n = size(scale)
 !! @require n >= 0
 type(counter_state),intent(inout) :: state !! explicit state
 real(c_double),intent(in) :: scale(:) !! shape (n); output offsets
 procedure(generator) :: rvs !! stateful vector generator
 procedure(reducer) :: statistic !! scalar vector statistic
 real(c_double),allocatable,intent(out) :: result(:) !! shape (n); generated summaries
 real(c_double),intent(out) :: ordinary(:) !! shape (n); ordinary output buffer
 integer,intent(out) :: total !! generated element count
 integer,intent(out) :: status !! zero on native success
 real(c_double),allocatable :: scratch(:)
 allocate(scratch(size(scale)),result(size(scale)))
 call rvs(state,scratch)
 ordinary=scratch
 total=size(scale)
 result=scratch+scale+statistic(scratch)
 call rvs(state,scratch)
 result=result+statistic(scratch)
 status=0
end subroutine
end module
'''

# Compile two entry points with opposite callback ordinals in the same module.
# Their procedure-pointer C binding names must not conflate int/double results.
_body = SOURCE[SOURCE.index('recursive subroutine produce('):SOURCE.rindex('end subroutine')]
_body += 'end subroutine\n'
SOURCE = SOURCE.replace('public :: produce', 'public :: produce,produce_reordered')
SOURCE = SOURCE.rsplit('end module', 1)[0]+_body.replace('produce(', 'produce_reordered(')+'end module\n'


class FillCallbackTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE, encoding='ascii')
        self.config['argument_docs'] = dict(n='output length', state='explicit counter', scale='offsets',
            rvs='stateful generator', generator_context='borrowed generator context', statistic='statistic',
            statistic_context='borrowed statistic context', result='summaries', ordinary='generated values', total='element count', status='call status')
        self.config['subroutines'] = dict(produce=dict(symbol='example_produce',
            dimensions=[dict(name='n', minimum=0)], shapes=dict(scale=['n'], result=['n'], ordinary=['n']),
            status_argument='status', invalid_status=1, description='Generate stateful vectors.',
            shape_contract=True, allocatable_outputs=['result'], output_error_status=4,
            state_codecs=dict(state=dict(module='example_codec', type_module='example_codec',
                type='counter_state', load='decode', store='encode', length=2, invalid_status=3)),
            callbacks=dict(rvs=dict(interface='generator', signature='state_to_real_vector',
                context='generator_context', state_codec='state', error_status=5),
                statistic=dict(interface='reducer', signature='real_vector_to_real', context='statistic_context'))))
        reordered = copy.deepcopy(self.config['subroutines']['produce'])
        reordered['symbol'] = 'example_produce_reordered'
        reordered['callbacks'] = dict(reversed(list(reordered['callbacks'].items())))
        self.config['subroutines']['produce_reordered'] = reordered

    def test_policy_and_native_signature_validation(self):
        outputs = generate.generate(self.config, self.root)
        self.assertEqual(outputs, generate.generate(self.config, self.root))
        self.assertIn('int (*arg_rvs)(int, int64_t *, double *, void *)', outputs[self.root/'adapter.h'])
        baseline = copy.deepcopy(self.config)
        for change in (dict(state_codec='missing'), dict(error_status=0), dict(error_status=True),
                       dict(error_status=2147483648)):
            self.config = copy.deepcopy(baseline)
            self.config['subroutines']['produce']['callbacks']['rvs'].update(change)
            with self.assertRaises(ValueError): generate.generate(self.config, self.root)
        self.config = baseline
        for source in (SOURCE.replace('subroutine generator(', 'pure subroutine generator('),
                       SOURCE.replace('intent(out) :: values(:)', 'intent(inout) :: values(:)'),
                       SOURCE.replace('type(counter_state),intent(inout) :: state',
                                      'type(counter_state),intent(in) :: state'),
                       SOURCE.replace('values(:) !! generated', 'values(:,:) !! generated')):
            self.source.write_text(source, encoding='ascii')
            with self.assertRaises(ValueError): generate.generate(self.config, self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        client = self.root/'client.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
static int generator(int n,int64_t *state,double *out,void *context) {
 int i; const int fail=*(const int *)context;
 if(fail && state[0]>=14) { state[0]=999; if(n) out[0]=999; return 7; }
 for(i=0;i<n;i++) out[i]=(double)++state[0];
 state[1]=state[0]+1; return 0;
}
static int invalid(int n,int64_t *state,double *out,void *context) {
 (void)n;(void)out;(void)context;state[0]=-1;return 0;
}
static double statistic(int n,const double *x,void *context) {
 double sum=0;int i;(void)context;for(i=0;i<n;i++) sum+=x[i];return sum;
}
int main(void) {
 int64_t state[2]={10,11};double scale[4]={0,0,0,0},out[4]={-99,-99,-99,-99};
 int failure=0,status,i,total=-99;double ordinary[4]={-99,-99,-99,-99};
 example_produce(4,state,scale,generator,&failure,statistic,NULL,out,ordinary,&total,&status);
 if(status || total!=4 || ordinary[0]!=11 || state[0]!=18 || state[1]!=19) return 1;
 for(i=0;i<4;i++) if(out[i]!=127+i) return 2;
 state[0]=10;state[1]=11;failure=1;total=-99;for(i=0;i<4;i++) {out[i]=-99;ordinary[i]=-99;}
 example_produce(4,state,scale,generator,&failure,statistic,NULL,out,ordinary,&total,&status);
 if(status!=5 || state[0]!=10 || state[1]!=11) return 3;
 for(i=0;i<4;i++) if(out[i]!=-99 || ordinary[i]!=-99 || total!=-99) return 4;
 example_produce(4,state,scale,invalid,NULL,statistic,NULL,out,ordinary,&total,&status);
 return status!=5 || state[0]!=10 || state[1]!=11 || out[0]!=-99;
}
''', encoding='ascii')
        script = self.root/'check.py'
        script.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import StateBuffer
lib=C.CDLL(sys.argv[2]);api=Optional(lib)
def owner():return StateBuffer(lib,[10,11])
saved=[]
def generator(state,out):
 saved.extend((state,out))
 for i in range(out.size):state[0]+=1;out[i]=state[0]
 state[1]=state[0]+1
s=owner();r=api.produce(s,[0.,0.,0.,0.],generator,np.sum)
assert r.status==0
np.testing.assert_array_equal(r.outputs['result'],[127,128,129,130])
np.testing.assert_array_equal(s.state,[18,19])
np.testing.assert_array_equal(saved[1],[11,12,13,14])
reordered=api.produce_reordered(owner(),[0.]*4,generator,np.sum)
np.testing.assert_array_equal(reordered.outputs['result'],[127,128,129,130])
assert reordered.status==0
s=owner();out=np.full(4,-99.);ordinary=np.full(4,-99.);calls=[]
class Failure(BaseException):pass
error=Failure('generator failed')
def broken(state,values):
 calls.append(1)
 generator(state,values)
 if len(calls)==2:raise error
try:api.produce(s,[0.]*4,broken,np.sum,out={'result':out,'ordinary':ordinary})
except Failure as caught:assert caught is error
else:raise AssertionError('generator exception swallowed')
np.testing.assert_array_equal(s.state,[10,11]);np.testing.assert_array_equal(out,[-99]*4)
np.testing.assert_array_equal(ordinary,[-99]*4)
for broken in (lambda state,out:[],lambda state,out:state.resize(3,refcheck=False),
               lambda state,out:out.resize(3,refcheck=False)):
 try:api.produce(s,[0.]*4,broken,np.sum,out={'result':out,'ordinary':ordinary})
 except (TypeError,ValueError):pass
 else:raise AssertionError('bad callback result accepted')
 np.testing.assert_array_equal(s.state,[10,11]);np.testing.assert_array_equal(out,[-99]*4)
def invalid(state,values):state[0]=-1
r=api.produce(s,[0.]*4,invalid,np.sum,out={'result':out,'ordinary':ordinary})
assert r.status==5
np.testing.assert_array_equal(ordinary,[-99]*4)
np.testing.assert_array_equal(s.state,[10,11]);np.testing.assert_array_equal(out,[-99]*4)
r=api.produce(s,[],generator,np.sum);assert r.status==0 and r.outputs['result'].shape==(0,)
assert api.produce(s,[0.]*4,generator,np.sum,out={'result':out,'ordinary':ordinary}).status==0
with ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(lambda i:api.produce(owner(),[float(i)]*4,generator,np.sum).outputs['result'],range(12)))
for i,r in enumerate(results):np.testing.assert_array_equal(r,np.arange(127,131)+i)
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
