# SPDX-License-Identifier: MIT
"""Shape-preserving automatic record results project in Fortran element order."""
import copy
import os
import re
import shutil
import unittest
import test_forward_automatic_records as fixture
from test_generator import run
import generate


class MultidimensionalRecordTests(unittest.TestCase):
    result_extent='size(x)'
    setup_fixture=fixture.AutomaticRecordTests.setup_fixture
    python_outputs=fixture.AutomaticRecordTests.python_outputs
    emit=fixture.AutomaticRecordTests.emit

    def setUp(self):
        fixture.AutomaticRecordTests.setUp(self)
        self.original=(self.native.read_text(),copy.deepcopy(self.bridge),
                       copy.deepcopy(self.config),copy.deepcopy(self.policy))

    def configure(self,rank):
        text,bridge,config,policy=self.original
        self.bridge=copy.deepcopy(bridge)
        self.config=copy.deepcopy(config)
        self.policy=copy.deepcopy(policy)
        dims=['nx'+str(axis) for axis in range(1,rank+1)]
        colons=','.join(':' for _ in dims)
        axes=['size(x,'+str(axis)+')' for axis in range(1,rank+1)]
        extents=', &\n    '.join(','.join(axes[start:start+6])
                                 for start in range(0,rank,6))
        native=fixture.NATIVE.replace('x(:)','x('+colons+')')
        native=native.replace('type(packet) :: values(size(x))',
            'type(packet) :: values('+extents+'), flat(size(x))\n'
            'real(c_double) :: flat_x(size(x))')
        native=native.replace('do i=1,size(x)',
            'flat_x=reshape(x,[size(x)])\ndo i=1,size(x)')
        native=native.replace('values(i)','flat(i)').replace('x(i)','flat_x(i)')
        # The replacement above also sees the new flat_x name; normalize once.
        native=native.replace('flat_flat_x(i)','flat_x(i)')
        native=native.replace('end do','end do\nvalues=reshape(flat,shape(values))')
        self.native.write_text(text.replace(fixture.NATIVE,native),encoding='ascii')
        entry=self.bridge['entries'][0]
        entry['shapes']['x']=dims
        entry['argument_docs']['x']='input grid; unrestricted extents, including empty axes'
        abi=self.config['subroutines']['automatic']
        abi['shapes']['x']=dims
        abi['dimensions']=[dict(name=d,minimum=0) for d in dims]+[
            d for d in abi['dimensions'] if d['name']!='nx']
        abi['argument_docs']=copy.deepcopy(entry['argument_docs'])
        self.config['argument_docs'].pop('nx')
        self.config['argument_docs'].update({d:'input extent, >=0' for d in dims})
        return dims

    def test_reviewed_ranks_and_extent_rejections(self):
        for rank in range(2,16):
            with self.subTest(rank=rank):
                self.configure(rank)
                self.assertEqual(self.emit(),self.emit())
                text=self.native.read_text()
                for changed in (
                        text.replace('size(x,1),size(x,2)','size(x,2),size(x,1)'),
                        text.replace('size(x,2)','size(x,2)+1'),
                        text.replace('size(x,2)','size(x,16)'),
                        text.replace('intent(in) :: x(', 'intent(in),optional :: x(')):
                    self.native.write_text(changed,encoding='ascii')
                    with self.assertRaises(ValueError):self.emit()
                self.native.write_text(text,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        for rank in (2,3,15):
            with self.subTest(rank=rank):
                dims=self.configure(rank)
                outputs=self.emit()
                outputs.update(generate.generate(self.config,self.root))
                outputs.update(self.python_outputs())
                for path,text in outputs.items():
                    path.parent.mkdir(parents=True,exist_ok=True)
                    path.write_text(text,encoding='utf-8')
                parameters=re.search(r'void example_automatic\(([^;]+)\);',
                                     (self.root/'adapter.h').read_text())[1]
                values=dict(p='6',q='6',r='6',s='6',t='6',x='x',mode='0',indices='indices',
                    values='values',waves='waves',codes='codes',accepted='accepted',
                    used='&used',status='&status')
                values.update({d:str(2 if axis==0 else 3 if axis==1 else 1)
                               for axis,d in enumerate(dims)})
                call='example_automatic('+','.join(
                    values[n] for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
                client=self.root/'client.c'
                client.write_text(CLIENT.replace('CALL',call),encoding='ascii')
                script=self.root/'check.py'
                script.write_text(PYTHON.replace('RANK',str(rank)),encoding='ascii')
                for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),
                                    ('optimized',['-O3'])):
                    directory=self.root/(str(rank)+'-'+label)
                    directory.mkdir()
                    library=directory/('example.dll' if os.name=='nt' else 'example.so')
                    run(['gfortran',*flags,'-std=f2018','-fimplicit-none',
                         '-Werror=implicit-interface','-shared','-fPIC',self.native,
                         self.source,self.root/'adapter.f90','-o',library],directory)
                    for compiler,standard in (('gcc','c11'),('g++','c++11')):
                        if not shutil.which(compiler):continue
                        executable=directory/(compiler+'.exe')
                        run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra',
                             '-Werror','-I',self.root,client,library,'-o',executable],directory)
                        run([executable],directory)
                    run(['python',script,self.root/'python',library],directory)


CLIENT='''#include "adapter.h"
int main(void){
double x[6]={2,-3,4,-5,6,-7},values[6],waves[12];
int indices[6],codes[6],accepted[6],used,status;
CALL
if(status || used!=6)return 1;
for(int i=0;i<6;i++){
 if(indices[i]!=i+1 || values[i]!=2*x[i])return 2;
 if(waves[2*i]!=x[i] || waves[2*i+1]!=-x[i])return 3;
 if(codes[i]!=(x[i]>=0?0:-2) || accepted[i]!=(x[i]>=0?7:-3))return 4;
}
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
rank=RANK
shape=(2,3)+(1,)*(rank-2)
def check(x):
 n=x.size
 r=api.automatic(x,0,p=n,q=n,r=n,s=n,t=n)
 assert r.status==0 and r.outputs['used']==n
 flat=x.ravel(order='F')
 np.testing.assert_array_equal(r.outputs['indices'],np.arange(1,n+1))
 np.testing.assert_array_equal(r.outputs['values'],2*flat)
 np.testing.assert_array_equal(r.outputs['waves'],(1-1j)*flat)
 np.testing.assert_array_equal(r.outputs['codes'],np.where(flat>=0,0,-2))
 np.testing.assert_array_equal(r.outputs['accepted'],np.where(flat>=0,7,-3))
 return True
x=np.array([2.,-3.,4.,-5.,6.,-7.]).reshape(shape,order='F')
for a in (x,np.array(x,order='C'),x[::-1],x.astype('>f8')):check(a)
x.flags.writeable=False
check(x)
for axis in range(rank):
 empty=list(shape);empty[axis]=0;check(np.empty(empty))
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,[x]*16))
for short in ('p','q','r','s','t'):
 sizes=dict(p=6,q=6,r=6,s=6,t=6);sizes[short]=5
 r=api.automatic(x,0,**sizes)
 assert r.status==9 and r.outputs['used']==6
 for name in ('indices','values','codes','accepted'):
  np.testing.assert_array_equal(r.outputs[name],0)
r=api.automatic(x,1,p=6,q=6,r=6,s=6,t=6)
assert r.status==0
np.testing.assert_array_equal(r.outputs['codes'],-5)
np.testing.assert_array_equal(r.outputs['accepted'],-3)
'''
