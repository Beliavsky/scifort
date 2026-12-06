# SPDX-License-Identifier: MIT
"""Allocated native results are validated before publishing caller buffers."""
import copy
import shutil
import unittest
import test_optional_arrays as fixtures
from test_generator import run
import generate

SOURCE = '''module example_optional
use iso_c_binding, only: c_double
use iso_fortran_env, only: int64
implicit none
private
public :: make
contains
subroutine make(nt,mode,a,ids,z,status)
 !! @dimension count = size(a)
 !! @require count >= 0
 integer, intent(in) :: nt !! requested count
 integer, intent(in) :: mode !! fixture failure injection
 real(c_double), allocatable, intent(out) :: a(:) !! shape (count); real values
 integer(int64), allocatable, intent(out) :: ids(:) !! shape (count); exact wide indices
 complex(c_double), allocatable, intent(out) :: z(:) !! shape (count); complex values
 integer, intent(out), optional :: status !! call status
 integer :: i
 allocate(a(nt))
 a=17
 if(mode==1) then
  status=2
  return
 end if
 if(mode==3) then
  allocate(ids(nt+1))
 else
  allocate(ids(nt))
 end if
 ids=1099511627776_int64
 status=0
 if(mode==2) return
 allocate(z(nt))
 do i=1,nt
  a(i)=real(i,c_double)
  ids(i)=1099511627776_int64+i
  z(i)=cmplx(i,-i,c_double)
 end do
end subroutine
end module
'''


class AllocatableOutputTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    def setUp(self):
        super().setUp()
        self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(count='exact output size',nt='requested count',mode='fixture mode',
            a='real result',ids='wide result',z='complex result',status='call status')
        self.config['subroutines']=dict(make=dict(symbol='example_make',
            dimensions=[dict(name='count',minimum=0)],shapes={a:['count'] for a in ('a','ids','z')},
            status_argument='status',invalid_status=1,description='Allocate known-size results.',
            shape_contract=True,optional_status=True,allocatable_outputs=['a','ids','z'],
            output_error_status=3,dimension_inputs={'count':'nt'},
            integer_kinds={'ids':dict(module='iso_fortran_env',kind='int64',bits=64)}))

    def test_contract_and_policy_rejections(self):
        outputs=generate.generate(self.config,self.root)
        self.assertIn('cg_allocated_a',outputs[self.root/'adapter.f90'])
        self.assertIn('if (count /= nt)',outputs[self.root/'adapter.f90'])
        self.assertIn('Native allocations remain inside Fortran',outputs[self.root/'adapter.h'])
        baseline=copy.deepcopy(self.config)
        cases=[dict(allocatable_outputs=[]),dict(allocatable_outputs=['a','a']),
               dict(allocatable_outputs=['missing']),dict(output_error_status=0),
               dict(dimension_inputs={'count':'a'}),dict(dimension_inputs={'missing':'nt'})]
        for change in cases:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['make'].update(change)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=copy.deepcopy(baseline)
        self.source.write_text(SOURCE.replace('allocatable, intent(out) :: a','allocatable, intent(inout) :: a'))
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.source.write_text(SOURCE)
        self.policy['array_groups']['optional']['output_dimensions']={'make':{'count':1}}
        with self.assertRaises(ValueError):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_and_optimized_c_python_transactional_outputs(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
int main(void) {
 double a[2]={99,99},z[4]={99,99,99,99}; int64_t ids[2]={99,99}; int status;
 for(int mode=1;mode<=3;mode++) {
  example_make(2,2,mode,a,ids,z,&status);
  if(status!=(mode==1?2:3) || a[0]!=99 || ids[0]!=99 || z[0]!=99) return 1;
 }
 example_make(2,3,0,a,ids,z,&status);
 if(status!=1 || a[0]!=99) return 2;
 example_make(2,2,0,a,ids,z,&status);
 return status || a[1]!=2 || ids[1]!=INT64_C(1099511627778) || z[2]!=2 || z[3]!=-2;
}
''',encoding='ascii')
        script=self.root/'check.py'
        script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
out=dict(a=np.full(3,99.),ids=np.full(3,99,dtype=np.int64),z=np.full(3,99+0j))
for mode in (1,2,3):
 r=api.make(3,mode,out=out)
 assert r.status==(2 if mode==1 else 3)
 for a in out.values():np.testing.assert_array_equal(a,99)
r=api.make(3,0,out=out)
assert r.status==0 and r.outputs['a'] is out['a']
np.testing.assert_array_equal(out['a'],[1,2,3])
np.testing.assert_array_equal(out['ids'],np.arange(1,4,dtype=np.int64)+2**40)
np.testing.assert_array_equal(out['z'],[1-1j,2-2j,3-3j])
assert api.make(0,0).outputs['a'].shape==(0,)
for count in (-1,2**31):
 try:api.make(count,0)
 except ValueError:pass
 else:raise AssertionError(count)
try:api.make(3,0,out={'a':np.empty(4)})
except ValueError:pass
else:raise AssertionError('wrong output size')
''',encoding='ascii')
        for number,flags in enumerate([['-O0','-g','-fcheck=all','-ftrapv'],['-O3']]):
            folder=self.root/str(number);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            exe=folder/'client.exe'
            run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',exe],folder)
            run([exe],folder)
            run(['python',script,self.root/'python',library],folder)
        if shutil.which('g++'):
            run(['g++','-std=c++11','-Wall','-Wextra','-Werror','-I',self.root,'-fsyntax-only',client],self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_offset_extent_guards_and_zero_based_allocations(self):
        policy=self.config['subroutines']['make']
        policy['dimensions'][0]['minimum']=1
        policy['dimension_inputs']={'count':{'argument':'nt','offset':1}}
        source=SOURCE.replace('@require count >= 0','@require count >= 1')
        source=source.replace('allocate(a(nt))','allocate(a(0:nt))')
        source=source.replace('allocate(ids(nt+1))','allocate(ids(0:nt+1))')
        source=source.replace('allocate(ids(nt))','allocate(ids(0:nt))')
        source=source.replace('allocate(z(nt))','allocate(z(0:nt))').replace('do i=1,nt','do i=0,nt')
        self.source.write_text(source,encoding='ascii')
        baseline=copy.deepcopy(policy)
        for rule in [None,[],{'argument':[],'offset':1},{'argument':'nt','offset':True},
                     {'argument':'nt','offset':-1},{'argument':'nt','offset':2**31},
                     {'argument':'nt','offset':2},{'argument':'nt','offset':1,'extra':0}]:
            policy['dimension_inputs']={'count':rule}
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        policy.update(baseline)
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        self.assertIn('count - 1_c_int /= nt',outputs[self.root/'adapter.f90'])
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'offset.c'
        client.write_text('''#include "adapter.h"
#include <limits.h>
int main(void) {
 double a[3]={99,99,99},z[6]={99,99,99,99,99,99}; int64_t ids[3]={99,99,99}; int status;
 example_make(0,-1,0,a,ids,z,&status);
 if(status!=1 || a[0]!=99) return 1;
 example_make(1,INT_MIN,0,a,ids,z,&status);
 if(status!=1 || a[0]!=99) return 2;
 example_make(INT_MAX,INT_MAX,0,a,ids,z,&status);
 if(status!=1 || a[0]!=99) return 3;
 example_make(3,2,3,a,ids,z,&status);
 if(status!=3 || a[0]!=99 || ids[0]!=99 || z[0]!=99) return 4;
 example_make(3,2,0,a,ids,z,&status);
 return status || a[2]!=2 || ids[2]!=INT64_C(1099511627778) || z[4]!=2 || z[5]!=-2;
}
''',encoding='ascii')
        script=self.root/'offset.py'
        script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
assert api.make(0,0).outputs['a'].shape==(1,)
r=api.make(2,0)
assert r.status==0
np.testing.assert_array_equal(r.outputs['a'],[0,1,2])
for n in (-1,2**31-1):
 try:api.make(n,0)
 except ValueError:pass
 else:raise AssertionError(n)
''',encoding='ascii')
        for number,flags in enumerate([['-O0','-g','-fcheck=all','-ftrapv'],['-O3']]):
            folder=self.root/('offset'+str(number));folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
            exe=folder/'client.exe'
            run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',exe],folder)
            run([exe],folder)
            run(['python',script,self.root/'python',library],folder)
