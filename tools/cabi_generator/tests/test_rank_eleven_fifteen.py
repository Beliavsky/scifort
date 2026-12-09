# SPDX-License-Identifier: MIT
"""Independent rank-eleven through rank-fifteen numeric transport and transactional allocations."""
import os
import shutil
import unittest

import test_optional_arrays as fixtures
from test_generator import run
import generate


class RankElevenFifteenTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),
                         'GNU Fortran/C compilers required')
    def test_flat_complex_nonallocatable_outputs_and_overflow(self):
        source = self.prepare(15, 'complex')
        source = source[:source.index(' status=0')] + ''' status=0
 if(mode==1) then
  status=2
  return
 end if
 y=2*x
 z=3*x
end subroutine
end module
'''
        source = source.replace(',allocatable,intent(out)', ',intent(out)')
        self.source.write_text(source, encoding='ascii')
        self.config['subroutines']['transform'].pop('allocatable_outputs')
        self.config['subroutines']['transform'].pop('output_error_status')
        outputs = generate.generate(self.config, self.root)
        for path, content in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding='utf-8')
        adapter = outputs[self.root/'adapter.f90']
        self.assertIn('x(*)', adapter)
        self.assertIn('y(*)', adapter)
        self.assertNotRegex(adapter, r'\(2,n1,')
        client = self.root/'client.c'
        extents = ','.join(['2'] + ['1']*14)
        too_large = ','.join(['2147483647', '2'] + ['1']*13)
        empty = ','.join(['0'] + ['1']*14)
        client.write_text(f'''#include "adapter.h"
int main(void) {{
 double x[4]={{1,2,3,4}},y[4]={{91,91,91,91}},z[4]={{92,92,92,92}};
 int status;
 example_transform({too_large},x,0,y,z,&status);
 if(status!=1 || y[0]!=91 || z[0]!=92) return 1;
 example_transform({extents},x,1,y,z,&status);
 if(status!=2 || y[0]!=91 || z[0]!=92) return 2;
 example_transform({extents},x,0,y,z,&status);
 if(status || y[3]!=8 || z[3]!=12) return 3;
 example_transform({empty},x,0,y,z,&status);
 if(status || y[3]!=8 || z[3]!=12) return 4;
 return 0;
}}
''', encoding='ascii')
        for index, flags in enumerate((['-O0', '-g', '-fcheck=all', '-ftrapv'], ['-O3'])):
            folder = self.root/f'flat-{index}'
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-shared', '-fPIC',
                 self.source, self.root/'adapter.f90', '-o', library], folder)
            exe = folder/'client.exe'
            run(['gcc', '-std=c11', '-Wall', '-Wextra', '-Werror', '-I', self.root,
                 client, library, '-o', exe], folder)
            run([exe], folder)

    def prepare(self, rank, category='real'):
        names=[f'n{i}' for i in range(1,rank+1)]
        shape=','.join(':' for _ in names)
        dtype={'real':'real(c_double)','complex':'complex(c_double)','integer':'integer'}[category]
        docs='\n'.join(f' !! @dimension {n} = size(x,{i})\n !! @require {n} >= 0'
                       for i,n in enumerate(names,1))
        bounds=', &\n  &'.join(f'0:size(x,{i})-1' for i in range(1,rank+1))
        ones=','.join('1' for _ in names)
        source=f'''module example_optional
use iso_c_binding, only: c_double
implicit none
private
public :: transform
contains
subroutine transform(x,mode,y,z,status)
{docs}
 {dtype},intent(in) :: x({shape}) !! shape ({','.join(names)}); input tensor
 integer,intent(in) :: mode !! failure injection
 {dtype},allocatable,intent(out) :: y({shape}) !! shape ({','.join(names)}); doubled tensor
 {dtype},allocatable,intent(out) :: z({shape}) !! shape ({','.join(names)}); tripled tensor
 integer,intent(out) :: status !! zero on success
 status=0
 if(mode==1) then
  status=2
  return
 end if
 if(mode==2) return
 allocate(y({bounds}))
 y=2*x
 if(mode==3) then
  allocate(z({ones}))
 else
  allocate(z({bounds}))
 end if
 z=3
 if(mode/=3) z=3*x
end subroutine
end module
'''
        self.source.write_text(source,encoding='ascii')
        self.config['argument_docs']=dict(x='input tensor',mode='failure injection',y='double',z='triple',status='status',
                                          **{n:'input extent' for n in names})
        self.config['subroutines']=dict(transform=dict(symbol='example_transform',
            dimensions=[dict(name=n,minimum=0) for n in names],
            shapes=dict(x=names,y=names,z=names),status_argument='status',invalid_status=1,
            description='Double and triple a tensor.',shape_contract=True,
            allocatable_outputs=['y','z'],output_error_status=3))
        return source

    def test_metadata_and_rejected_ranks_axes_and_intents(self):
        for rank in (11,12,13,14,15):
            source=self.prepare(rank)
            output=generate.generate(self.config,self.root)
            self.assertIn('x('+','.join(f'n{i}' for i in range(1,rank+1))+')',output[self.root/'adapter.f90'])
            for bad in (source.replace('intent(in) :: x','intent(inout) :: x'),
                        source.replace(f'size(x,{rank})',f'size(x,{rank+1})')):
                self.source.write_text(bad,encoding='ascii')
                with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.prepare(16)
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc') and shutil.which('g++'),
                         'GNU Fortran/C/C++ compilers required')
    def test_all_numeric_categories_checked_optimized_clients(self):
        for rank in (11,12,13,14,15):
            shape=(2,3)+(1,)*(rank-3)+(2,)
            total=12
            for category in ('real','integer','complex'):
                self.prepare(rank,category)
                outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
                for path,text in outputs.items():
                    path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
                scalar='int' if category=='integer' else 'double'
                count=2*total if category=='complex' else total
                extents=','.join(map(str,shape))
                negative=','.join(map(str,(-1,*shape[1:])))
                client=self.root/'client.c'
                client.write_text(f'''#include "adapter.h"
int main(void) {{
 {scalar} x[{count}],y[{count}],z[{count}]; int status;
 for(int i=0;i<{count};i++) {{x[i]=i+1;y[i]=91;z[i]=92;}}
 example_transform({extents},x,0,y,z,&status);
 if(status || y[{count-1}]!=2*{count} || z[{count-1}]!=3*{count}) return 1;
 for(int mode=1;mode<=3;mode++) {{
  y[0]=91;z[0]=92;
  example_transform({extents},x,mode,y,z,&status);
  if(status!=(mode==1?2:3) || y[0]!=91 || z[0]!=92) return 2;
 }}
 example_transform({negative},x,0,y,z,&status);
 if(status!=1 || y[0]!=91 || z[0]!=92) return 3;
 return 0;
}}
''',encoding='ascii')
                script=self.root/'check.py'
                script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
rank=int(sys.argv[3]);category=sys.argv[4]
shape=(2,3)+(1,)*(rank-3)+(2,)
dtype={'real':np.float64,'integer':np.intc,'complex':np.complex128}[category]
x=np.arange(np.prod(shape)).reshape(shape).astype(dtype)
if category=='complex':x=x+1j*(x+10)
for data in (x,np.asfortranarray(x),x[(slice(None,None,-1),)*rank],x.astype(x.dtype.newbyteorder('>'))):
 y=np.empty(shape,dtype=dtype,order='F');z=np.empty(shape,dtype=dtype,order='F')
 result=api.transform(data,0,out={'y':y,'z':z})
 assert result.status==0 and result.outputs['y'] is y and result.outputs['z'] is z
 np.testing.assert_array_equal(y,2*data);np.testing.assert_array_equal(z,3*data)
 for mode in (1,2,3):
  y.fill(91);z.fill(92)
  assert api.transform(data,mode,out={'y':y,'z':z}).status==(2 if mode==1 else 3)
  np.testing.assert_array_equal(y,91);np.testing.assert_array_equal(z,92)
for axis in range(rank):
 empty_shape=list(shape);empty_shape[axis]=0
 result=api.transform(np.empty(empty_shape,dtype=dtype),0)
 assert result.status==0 and result.outputs['y'].shape==tuple(empty_shape)
 np.testing.assert_array_equal(result.outputs['z'],np.empty(empty_shape,dtype=dtype))
shared=np.empty(shape,dtype=dtype,order='F')
try:api.transform(x,0,out={'y':shared,'z':shared})
except ValueError:pass
else:raise AssertionError('aliased outputs')
''',encoding='ascii')
                for index,flags in enumerate((['-O0','-g','-fcheck=all','-ftrapv'],['-O3'])):
                    folder=self.root/f'{rank}-{category}-{index}';folder.mkdir()
                    library=folder/('example.dll' if os.name=='nt' else 'example.so')
                    run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.source,self.root/'adapter.f90','-o',library],folder)
                    for compiler,standard in (('gcc','c11'),('g++','c++11')):
                        exe=folder/(compiler.replace('+','p')+'.exe')
                        run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                             client,library,'-o',exe],folder)
                        run([exe],folder)
                    run(['python',script,self.root/'python',library,str(rank),category],folder)
