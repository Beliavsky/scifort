# SPDX-License-Identifier: MIT
"""Input-sized automatic record arrays use caller capacities and lane statuses."""
import copy
import os
import re
import shutil
import unittest
import test_forward_lane_records as fixture
from test_generator import run
import generate


class AutomaticRecordTests(unittest.TestCase):
    result_extent='size(x)'
    setup_fixture=fixture.LaneRecordTests.setup_fixture
    python_outputs=fixture.LaneRecordTests.python_outputs
    emit=fixture.LaneRecordTests.emit

    def setUp(self):
        fixture.LaneRecordTests.setUp(self)
        text=self.native.read_text()
        text=text.replace('public::packet,grid,evaluate,layout',
                          'public::packet,grid,evaluate,layout,automatic')
        text=text.replace('end module',NATIVE+'\nend module')
        text=text.replace('values(size(x))','values('+self.result_extent+')')
        self.native.write_text(text,encoding='ascii')
        entry=self.bridge['entries'][0]
        entry.update(name='automatic',target='automatic')
        entry['result_record']['automatic_array']={'argument':'x'}
        entry['shapes']['x']=['nx']
        entry['argument_docs'].pop('n')
        entry['argument_docs']['x']='input values; unrestricted vector length'
        policy=self.config['subroutines'].pop('evaluate')
        policy.update(symbol='example_automatic')
        policy['shapes']['x']=['nx']
        policy['dimensions'].insert(0,dict(name='nx',minimum=0))
        policy['argument_docs']=copy.deepcopy(entry['argument_docs'])
        self.config['subroutines']['automatic']=policy
        self.config['argument_docs']['nx']='input length, >=0'
        settings=self.policy['array_groups']['optional']['output_dimensions']
        settings['automatic']=settings.pop('evaluate')

    def test_extent_review_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        original=copy.deepcopy(self.bridge)
        for value in (None,{},dict(argument='missing'),dict(argument='mode'),dict(argument='x',axis=1)):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['result_record']['automatic_array']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        text=self.native.read_text()
        declaration='values('+self.result_extent+')'
        for changed in (text.replace(declaration,'values(size(x)+1)'),
                        text.replace(declaration,'values(3)'),
                        text.replace(declaration,'values(size(x,0))'),
                        text.replace(declaration,'values(size(x,2))'),
                        text.replace(declaration,'values(size(x,1)+1)'),
                        text.replace('intent(in) :: x(:)','intent(in),optional :: x(:)')):
            self.native.write_text(changed,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(text,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        outputs=self.emit()
        outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        parameters=re.search(r'void example_automatic\(([^;]+)\);',
                             (self.root/'adapter.h').read_text())[1]
        values=dict(nx='3',p='3',q='3',r='3',s='3',t='3',x='x',mode='0',indices='indices',
            values='values',waves='waves',codes='codes',accepted='accepted',used='&used',status='&status')
        call='example_automatic('+','.join(values[n] for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
        client=self.root/'client.c';client.write_text(CLIENT.replace('CALL',call),encoding='ascii')
        script=self.root/'check.py';script.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            directory=self.root/label;directory.mkdir()
            library=directory/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],directory)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=directory/(compiler+'.exe')
                run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                     client,library,'-o',executable],directory)
                run([executable],directory)
            run(['python',script,self.root/'python',library],directory)


class DimensionOneRecordTests(AutomaticRecordTests):
    result_extent='size(x,1)'


NATIVE='''recursive function automatic(x,mode) result(values)
real(c_double),intent(in) :: x(:) !! input values
integer,intent(in) :: mode !! failure selection
type(packet) :: values(size(x))
integer :: i
do i=1,size(x)
 values(i)%index=i
 values(i)%value=2*x(i)
 values(i)%wave=cmplx(x(i),-x(i),c_double)
 values(i)%code=merge(0,-2,x(i)>=0)
 if(mode==1)values(i)%code=-5
 values(i)%ok=values(i)%code==0
end do
end function
'''

CLIENT='''#include "adapter.h"
int main(void){
double x[3]={2,-3,4},values[3],waves[6];int indices[3],codes[3],accepted[3],used,status;
CALL
if(status || used!=3 || codes[0]!=0 || codes[1]!=-2 || codes[2]!=0)return 1;
if(accepted[0]!=7 || accepted[1]!=-3 || accepted[2]!=7)return 2;
for(int i=0;i<3;i++)if(values[i]!=2*x[i] || waves[2*i]!=x[i] || waves[2*i+1]!=-x[i])return 3;
return 0;}
'''

PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(x):
 n=len(x)
 r=api.automatic(x,0,p=n,q=n,r=n,s=n,t=n)
 assert r.status==0 and r.outputs['used']==n
 np.testing.assert_array_equal(r.outputs['values'],2*np.asarray(x))
 np.testing.assert_array_equal(r.outputs['codes'],np.where(np.asarray(x)>=0,0,-2))
 return True
for x in ([],[2.,-3.,4.]):check(x)
r=api.automatic([2.,-3.,4.],1,p=3,q=3,r=3,s=3,t=3)
assert r.status==0;np.testing.assert_array_equal(r.outputs['codes'],-5)
r=api.automatic([2.,-3.,4.],0,p=3,q=3,r=3,s=3,t=2)
assert r.status==9 and r.outputs['used']==3
for name in ('indices','values','codes','accepted'):np.testing.assert_array_equal(r.outputs[name],0)
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,[[],[1.,-2.]]*8))
'''
