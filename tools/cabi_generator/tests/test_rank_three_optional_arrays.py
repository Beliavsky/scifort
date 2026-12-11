# SPDX-License-Identifier: MIT
"""Presence-controlled cube inputs preserve optional semantics and column-major layouts."""
import shutil
import unittest
import test_optional_arrays as fixtures
from test_generator import run
import generate

SOURCE = fixtures.SOURCE


class RankThreeOptionalArrayTests(fixtures.OptionalArrayTests):
    test_metadata_presence_forwarding_and_python_signature = None
    test_rejects_unsupported_native_and_flag_policies = None
    test_compiled_c_and_python_all_presence_combinations = None

    def test_rejects_unsupported_optional_cube_forms(self):
        for declaration in ('real(c_double), intent(out), optional :: cov(:,:,:)',
                            'logical, intent(in), optional :: cov(:,:,:)',
                            'real(c_double), intent(in) :: cov(:,:,:)'):
            source=SOURCE.replace('real(c_double), intent(in), optional :: cov(:,:)',declaration)
            self.source.write_text(source,encoding='ascii')
            rank=declaration.count(':')
            self.config['subroutines']['summarize']['shapes']['cov']=['n']*rank
            with self.assertRaises(ValueError):
                generate.generate(self.config,self.root)

    def test_numeric_optional_cube_and_rank_four_metadata(self):
        for category,rank in (('integer',3),('real(c_double)',4),('complex(c_double)',4)):
            shape=','.join(['n']*rank)
            declaration=category+', intent(in), optional :: cov('+','.join([':']*rank)+')'
            source=SOURCE.replace('real(c_double), intent(in), optional :: cov(:,:)',declaration)
            source=source.replace('shape (n,n);','shape ('+shape+');')
            self.source.write_text(source,encoding='ascii')
            self.config['subroutines']['summarize']['shapes']['cov']=['n']*rank
            outputs=generate.generate(self.config,self.root)
            self.assertIn('cov=cg_optional_cov',outputs[self.root/'adapter.f90'])

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),
                         'Fortran/C compilers required')
    def test_rank_three_optional_array_presence_and_layout(self):
        source=SOURCE.replace('cov(:,:) !! shape (n,n)', 'cov(:,:,:) !! shape (n,n,n)')
        source=source.replace('sum(cov)', 'sum(cov)+10*cov(1,2,2)+100*cov(2,1,1)')
        self.source.write_text(source,encoding='ascii')
        self.config['subroutines']['summarize']['shapes']['cov']=['n','n','n']
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        source=outputs[self.root/'adapter.f90']
        self.assertIn('allocatable :: cg_optional_cov(:,:,:)',source)
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'rank3.c'
        client.write_text('''#include "adapter.h"
#include <math.h>
int main(void) {
 double x[2]={1,2}, mean[2]={4,5}, cov[8]={1,2,3,4,5,6,7,8}, total=99;
 int status=-1;
 for(int m=0;m<=1;m++) for(int c=0;c<=1;c++) {
   example_summary(2,x,&total,&status,m,mean,c,cov);
   if(status || total!=3+m*109+c*506) return 1;
 }
 cov[0]=NAN;
 example_summary(2,x,&total,&status,0,mean,0,cov);
 if(status || total!=3) return 2;
 total=99;
 example_summary(2,x,&total,&status,0,mean,2,cov);
 return status!=1 || total!=99;
}
''',encoding='ascii')
        script=self.root/'rank3.py'
        script.write_text('''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for mean in (None,[4.,5.]):
 for cov in (None,np.arange(1.,9.).reshape(2,2,2),np.ones((2,2,2))[:,::-1]):
  result=api.summarize([1.,2.],mean,cov)
  expected=3+109*(mean is not None)+(200+cov.sum()+10*cov[0,1,1]+100*cov[1,0,0] if cov is not None else 0)
  assert result.status==0 and result.outputs['total']==expected
assert np.isnan(api.summarize([1.,2.],cov=np.full((2,2,2),np.nan)).outputs['total'])
for cov in (np.ones((2,2)),np.ones((2,2,3)),np.ones((2,2,2,2))):
 try:api.summarize([1.,2.],cov=cov)
 except ValueError:pass
 else:raise AssertionError(cov.shape)
''',encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            library=folder/('optional.dll' if __import__('os').name=='nt' else 'optional.so')
            run(['gfortran',*flags,'-std=f2018','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',library],folder)
            exe=folder/'rank3.exe'
            run(['gcc','-std=c11','-Wall','-Wextra','-Werror','-I',self.root,client,library,'-o',exe],folder)
            run([exe],folder)
            run(['python',script,self.root/'python',library],folder)
        if shutil.which('g++'):
            run(['g++','-std=c++17','-Wall','-Wextra','-Werror','-I',self.root,'-fsyntax-only',client],self.root)
