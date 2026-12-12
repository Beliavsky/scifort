# SPDX-License-Identifier: MIT
"""Native allocated records copied once into checked caller-capacity buffers."""
import copy
import os
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate

TYPES='''module record_types
use iso_c_binding,only:c_double
implicit none
private
type,public :: packet
 real(c_double),allocatable :: matrix(:,:)
 complex(c_double),allocatable :: spectrum(:)
 integer,allocatable :: trace(:)
 real(c_double) :: score=0
 integer :: status=3
end type
end module
'''
NATIVE='''module original
use iso_c_binding,only:c_double
use record_types,only:renamed_packet=>packet
implicit none
private
public :: evaluate,select_label
contains
recursive function evaluate(n,mode) result(value)
 integer,intent(in) :: n !! nonnegative sample count
 integer,optional,intent(in) :: mode !! presence-sensitive output selection
 type(renamed_packet) :: value
 integer :: i
 if(n<0)return
 allocate(value%matrix(n,2),value%spectrum(n))
 do i=1,n
  value%matrix(i,:)=[real(i,c_double),real(2*i,c_double)]
  value%spectrum(i)=cmplx(i,-i,c_double)
 end do
 value%score=17
 if(present(mode))then
  value%score=mode
  if(mode==1)then
   value%trace=[(i,i=1,n)]
  else if(mode==2)then
   deallocate(value%spectrum)
  end if
 end if
 value%status=0
end function
recursive function select_label(label) result(value)
 character(*),optional,intent(in) :: label !! absence changes the native default
 type(renamed_packet) :: value
 allocate(value%matrix(0,2),value%spectrum(0))
 value%score=17
 if(present(label))value%score=42
 value%status=0
end function
end module
'''


class ForwardRecordTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.types=self.root/'types.f90';self.types.write_text(TYPES,encoding='ascii')
        self.native=self.root/'native.f90';self.native.write_text(NATIVE,encoding='ascii')
        fields={field:dict(argument=field,sizes=sizes,allow_unallocated=field=='trace')
                for field,sizes in dict(matrix=['rows_used','cols_used'],spectrum=['spectrum_used'],
                                       trace=['trace_used'],score=[]).items()}
        record=dict(source='types.f90',module='record_types',type='packet',status='status',fields=fields)
        shapes=dict(matrix=['rows','cols'],spectrum=['ns'],trace=['nt'])
        docs={n:'reviewed '+n for n in ('n','mode','matrix','spectrum','trace','score',
                                      'rows_used','cols_used','spectrum_used','trace_used','status')}
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[
                dict(name='evaluate',target='evaluate',shapes=shapes,description='Copy one native record.',
                     argument_docs=docs,result_record=record)])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=n,minimum=0) for n in ('rows','cols','ns','nt')],
            shapes=shapes,status_argument='status',invalid_status=9,
            description='Copy a native record into caller capacities.',shape_contract=True,
            recursive_adapter=True,optional_scalars=dict(mode='has_mode'),
            argument_docs=dict(docs,has_mode='zero absent; one present')))
        self.bridge['entries'].append(dict(name='label_default',target='select_label',shapes=shapes,
            description='Preserve native optional character absence.',
            argument_docs={k:v for k,v in docs.items() if k not in ('n','mode')},
            result_record=copy.deepcopy(record),omit_optional=dict(label='retain the presence-dependent default')))
        self.config['subroutines']['label_default']=copy.deepcopy(self.config['subroutines']['evaluate'])
        self.config['subroutines']['label_default'].update(symbol='example_label_default',
            argument_docs={k:v for k,v in docs.items() if k not in ('n','mode')})
        self.config['subroutines']['label_default'].pop('optional_scalars')
        self.config['argument_docs']={n:'caller capacity' for n in ('rows','cols','ns','nt')}
        self.policy['array_groups']['optional']['output_dimensions']={method:{n:0 for n in ('rows','cols','ns','nt')}
            for method in ('evaluate','label_default')}
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_metadata_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        source=self.source.read_text()
        self.assertEqual(source.count('fb_result=fb_native_evaluate'),1)
        self.assertIn('use record_types, only: fb_type_packet => packet',source)
        self.assertLess(source.index('shape(spectrum)'),source.index('matrix(1:rows_used'))
        generate.generate(self.config,self.root)
        base=copy.deepcopy(self.bridge)
        mutations=[lambda r:r.update(type='missing'),lambda r:r.update(module='original'),
            lambda r:r.update(status='score'),lambda r:r['fields'].pop('score'),
            lambda r:r['fields']['matrix'].update(sizes=['rows_used']),
            lambda r:r['fields']['spectrum'].update(sizes=['rows_used']),
            lambda r:r['fields']['matrix'].update(argument='n'),
            lambda r:r['fields']['matrix'].update(allow_unallocated=1),
            lambda r:r['fields']['score'].update(allow_unallocated=True)]
        for mutation in mutations:
            self.bridge=copy.deepcopy(base);mutation(self.bridge['entries'][0]['result_record'])
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        for omitted in ({},{'n':'required input'},{'unknown':'missing input'},{'mode':''}):
            self.bridge=copy.deepcopy(base);self.bridge['entries'][0]['omit_optional']=omitted
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        for text in (TYPES.replace('allocatable :: matrix','pointer :: matrix'),
                     TYPES.replace('type,public :: packet','type,private :: packet'),
                     TYPES.replace(' real(c_double),allocatable :: matrix',' private\n real(c_double),allocatable :: matrix')):
            self.types.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.types.write_text(TYPES,encoding='ascii')
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'native_check.f90').write_text(NATIVE_CHECK,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            sources=[self.types,self.native,self.source,self.root/'adapter.f90']
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',*sources,'-o',lib],folder)
            executable=folder/'native.exe'
            run(['gfortran',*flags,'-std=f2008',*sources,self.root/'native_check.f90','-o',executable],folder)
            run([executable],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    executable=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',executable],folder)
                    run([executable],folder)
            run(['python',self.root/'check.py',self.root/'python',lib],folder)


CLIENT='''#include "adapter.h"
#include <math.h>
int main(void){
 double a[10],z[10],score;int trace[5],nr,nc,nz,nt,status;
 example_evaluate(5,2,5,5,3,1,1,a,&nr,&nc,z,&nz,trace,&nt,&score,&status);
 if(status || nr!=3 || nc!=2 || nz!=3 || nt!=3 || score!=1)return 1;
 for(int i=0;i<3;i++)if(a[i]!=i+1 || a[5+i]!=2*(i+1) || z[2*i]!=i+1 || z[2*i+1]!=-i-1 || trace[i]!=i+1)return 2;
 example_evaluate(5,2,5,5,3,0,99,a,&nr,&nc,z,&nz,trace,&nt,&score,&status);
 if(status || nt!=0 || score!=17)return 3;
 example_evaluate(5,2,1,5,3,0,0,a,&nr,&nc,z,&nz,trace,&nt,&score,&status);
 if(status!=9)return 4;
 example_evaluate(5,2,5,5,-1,0,0,a,&nr,&nc,z,&nz,trace,&nt,&score,&status);
 if(status!=3)return 5;
 example_label_default(0,2,0,0,a,&nr,&nc,z,&nz,trace,&nt,&score,&status);
 if(status || score!=17 || nr!=0 || nc!=2 || nz!=0 || nt!=0)return 6;
 return 0;
}
'''
NATIVE_CHECK='''program verify
use iso_c_binding,only:c_double
use example_optional,only:evaluate
use original,only:select_label
use record_types,only:packet
implicit none
real(c_double) :: a(5,2),score
complex(c_double) :: z(1)
integer :: trace(5),nr,nc,nz,nt,status
type(packet) :: direct
direct=select_label('present')
if(direct%score/=42)error stop 4
call evaluate(3,1,a,nr,nc,z,nz,trace,nt,score,status)
if(status/=9.or.nr/=3.or.nc/=2.or.nz/=3.or.nt/=3)error stop 1
if(any(a/=0).or.any(z/=0).or.any(trace/=0).or.score/=0)error stop 2
call evaluate(3,2,a,nr,nc,z,nz,trace,nt,score,status)
if(status/=9.or.any(a/=0))error stop 3
end program
'''
PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
r=api.label_default(rows=0,cols=2,ns=0,nt=0)
assert r.status==0 and r.outputs['score']==17
def evaluate(n=3,mode=None,**capacity):
 sizes=dict(rows=n,cols=2,ns=n,nt=n);sizes.update(capacity)
 return api.evaluate(n,mode,**sizes)
for mode in (None,0,1):
 r=evaluate(mode=mode,rows=5,ns=5,nt=5)
 assert r.status==0
 assert r.outputs['rows_used']==3 and r.outputs['cols_used']==2 and r.outputs['spectrum_used']==3
 assert r.outputs['trace_used']==(3 if mode==1 else 0)
 assert r.outputs['score']==(17 if mode is None else mode)
 np.testing.assert_array_equal(r.outputs['matrix'][:3],np.array([[1,2],[2,4],[3,6]]))
 np.testing.assert_array_equal(r.outputs['matrix'][3:],0)
 np.testing.assert_array_equal(r.outputs['spectrum'][:3],[1-1j,2-2j,3-3j])
for n in (0,1,7):
 r=evaluate(n,1);assert r.status==0 and r.outputs['rows_used']==n
assert evaluate(mode=2).status==9
assert evaluate(ns=2).status==9
assert evaluate(-1,rows=0,ns=0,nt=0).status==3
with ThreadPoolExecutor(max_workers=4) as pool:
 for r in pool.map(lambda n:evaluate(n,1),[0,1,3,7]*8):assert r.status==0
'''
