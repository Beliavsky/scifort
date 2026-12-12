# SPDX-License-Identifier: MIT
"""Original F2018 providers compiled with generated F2008 forwarding bridges."""
import copy
import json
import os
import shutil
import subprocess
import sys
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


def native_source():
    lines=['module original','use iso_c_binding,only:c_double,c_loc,c_f_pointer',
        'implicit none','private','public :: evaluate,grow,choose,shift',
        'interface evaluate','module procedure apply_real,apply_complex','end interface','contains']
    for cat in ('real','complex'):
        lines += [f'recursive subroutine apply_{cat}(x,y,flip,status)',
            f'{cat}(c_double),contiguous,target,intent(in) :: x(..) !! arbitrary-rank input',
            f'{cat}(c_double),contiguous,target,intent(out) :: y(..) !! same rank and shape as x',
            'logical,optional,intent(in) :: flip !! presence-sensitive coefficient',
            'integer,optional,intent(out) :: status !! zero success; 3 incompatible shapes',
            f'{cat}(c_double),pointer :: xp(:),yp(:)','integer :: k',
            'if(present(status))status=3','if(rank(x)/=rank(y))return',
            'if(any(shape(x)/=shape(y)))return','if(present(status))status=0',
            'if(size(x)==0)return','k=rank(x)+1','if(present(flip))then',
            'if(flip)then','k=k+20','else','k=k+10','end if','end if',
            'call c_f_pointer(c_loc(x),xp,[size(x)])','call c_f_pointer(c_loc(y),yp,[size(y)])',
            'yp=k*xp','end subroutine']
    lines += ['recursive function grow(x,status) result(y)',
        'real(c_double),intent(in) :: x(:) !! unrestricted input vector',
        'integer,optional,intent(out) :: status !! zero success',
        'real(c_double),allocatable :: y(:)','y=2*x','if(present(status))status=0','end function',
        'recursive function choose(n,status) result(value)',
        'integer,intent(in) :: n !! unrestricted input integer',
        'integer,optional,intent(out) :: status !! zero success','integer :: value',
        'value=n+3','if(present(status))status=0','end function',
        'recursive function shift(x) result(y)',
        'complex(c_double),intent(in) :: x(:) !! unrestricted vector',
        'complex(c_double),allocatable :: y(:)','y=cshift(x,1)','end function','end module']
    return '\n'.join(lines)+'\n'


class ForwardBridgeTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(native_source(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output=self.source.relative_to(self.root).as_posix())
        self.config['subroutines']={};self.config['argument_docs']={}
        for cat in ('real','complex'):
            name='dispatch_'+cat
            shapes=dict(x_shape=['r'],y_shape=['r'],x=['nx'],y=['ny'])
            docs=dict(x_shape='input dimensions',y_shape='output dimensions',x='input',y='output',
                      flip='optional coefficient',status='status')
            self.bridge['entries'].append(dict(name=name,target='evaluate',specific='apply_'+cat,
                rank_dispatch=dict(arrays=dict(x='x_shape',y='y_shape'),minimum_rank=0,maximum_rank=15),
                shapes=shapes,description='Dispatch a flat buffer to its reviewed native rank.',argument_docs=docs))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in ('r','nx','ny')],shapes=shapes,
                status_argument='status',invalid_status=9,description='Dispatch a native rank.',shape_contract=True,
                recursive_adapter=True,optional_scalars=dict(flip='has_flip'),
                logical_inputs=dict(flip=dict(false=-2,true=5)),
                native_array_attributes=dict(x=['contiguous','target'],y=['contiguous','target']),
                argument_docs=dict(docs,has_flip='zero absent; one present'))
        for method,specific in (('fixed','apply_real'),):
            docs=dict(x='input matrix',y='output matrix',flip='optional coefficient',status='status')
            self.bridge['entries'].append(dict(name=method,target='evaluate',specific=specific,ranks=dict(x=2,y=2),
                shapes=dict(x=['rows','cols'],y=['rows','cols']),description='Forward a reviewed rank.',argument_docs=docs))
            self.config['subroutines'][method]=dict(symbol='example_'+method,
                dimensions=[dict(name=d,minimum=0) for d in ('rows','cols')],
                shapes=dict(x=['rows','cols'],y=['rows','cols']),status_argument='status',invalid_status=9,
                description='Forward a reviewed rank.',shape_contract=True,recursive_adapter=True,
                logical_inputs=dict(flip=dict(false=0,true=1)),optional_scalars=dict(flip='has_flip'),
                argument_docs=dict(docs,has_flip='presence'))
        for name,shapes,docs in (
                ('grow',dict(x=['n'],value=['m']),dict(x='values',value='doubled values',status='status')),
                ('shift',dict(x=['n'],value=['m']),dict(x='values',value='shifted values',status='status')),
                ('choose',{},dict(n='integer',value='incremented value',status='status'))):
            self.bridge['entries'].append(dict(name=name,target=name,shapes=shapes,
                description='Copy a native result.',argument_docs=docs))
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0)
                for d in dict.fromkeys(d for dims in shapes.values() for d in dims)],
                shapes=shapes,status_argument='status',invalid_status=9,description='Copy a native result.',
                shape_contract=True,recursive_adapter=True,argument_docs=docs)
            if not shapes:policy['scalar_only']=True
            self.config['subroutines'][name]=policy
        for d in ('r','nx','ny','rows','cols','n','m'):self.config['argument_docs'][d]='extent'
        self.policy['array_groups']['optional']['output_dimensions']={
            'dispatch_real':{'ny':0},'dispatch_complex':{'ny':0},'grow':{'m':0},'shift':{'m':0}}
        self.emit()

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in output.items():path.write_text(text,encoding='ascii')
        return output

    def test_reviewed_interface_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        outputs=generate.generate(self.config,self.root)
        report=json.loads(outputs[self.root/'coverage.json'])
        self.assertTrue(any(row.get('native_array_attributes')==dict(x=['contiguous','target'],y=['contiguous','target'])
                            for row in report['procedures']))
        self.assertIn('fb_x_15',self.source.read_text())
        self.assertIn('fb_x_0',self.source.read_text())
        original=self.native.read_bytes()
        baseline=copy.deepcopy(self.bridge)
        for change in (dict(minimum_rank=-1),dict(maximum_rank=16),dict(minimum_rank=True),
                       dict(arrays=dict(x='x_shape')),dict(arrays=dict(x='x_shape',y='x_shape'))):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['rank_dispatch'].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][0]['ranks']=dict(x=1)
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['specific']='missing'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['argument_docs']['x']='bad\nstatement'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['shapes']['x']=['one','two']
        with self.assertRaises(ValueError):self.emit()
        self.assertEqual(self.native.read_bytes(),original)
        self.bridge=baseline;self.emit()
        with self.assertRaises(generate.FortranSyntaxError):generate.public_api(self.native,'original')
        self.config['subroutines']['dispatch_real'].pop('native_array_attributes')
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    def test_cli_checks_are_nonwriting_and_reject_drift(self):
        path=self.root/'bridges.json';path.write_text(json.dumps(self.bridge),encoding='ascii')
        command=[sys.executable,forward_bridges.__file__,path,'--root',self.root,'--check']
        before={p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()}
        run(command,self.root)
        self.assertEqual(before,{p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()})
        self.source.write_text(self.source.read_text()+'! stale\n',encoding='ascii')
        result=subprocess.run(command,capture_output=True,text=True)
        self.assertNotEqual(result.returncode,0)
        self.assertIn('stale forwarding',result.stderr)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c';client.write_text(CLIENT,encoding='ascii')
        check=self.root/'check.py';check.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',target],folder)
                    run([target],folder)
            run(['python',check,self.root/'python',lib],folder)


CLIENT='''#include "adapter.h"
#include <math.h>
#include <limits.h>
int main(void){
 int a[16],b[16],status;double x[4]={2,.5,3,.25},y[4];
 for(int r=0;r<=15;r++){
  for(int i=0;i<16;i++){a[i]=1;b[i]=1;}
  if(r){a[0]=2;b[0]=2;}
  int n=r?2:1;
  for(int z=1;z<=2;z++)for(int present=0;present<=1;present++)for(int truth=0;truth<=1;truth++){
   int flag=truth?5:-2;double coefficient=r+1+(present?(truth?20:10):0);
   if(z==1)example_dispatch_real(r,n,n,a,b,x,y,present,flag,&status);
   else example_dispatch_complex(r,n,n,a,b,x,y,present,flag,&status);
   if(status)return 1;
   for(int i=0;i<n*z;i++)if(y[i]!=coefficient*x[i])return 2;
  }
 }
 a[0]=2;b[0]=3;y[0]=-71;
 example_dispatch_real(1,2,2,a,b,x,y,0,99,&status);
 if(status!=9 || y[0]!=-71)return 3;
 b[0]=2;example_dispatch_real(1,2,2,a,b,x,y,1,99,&status);
 if(status!=9 || y[0]!=-71)return 4;
 example_dispatch_real(1,2,2,a,b,x,y,0,99,&status);
 if(status || y[0]!=4)return 5;
 a[0]=0;b[0]=0;a[1]=3;b[1]=3;
 example_dispatch_real(2,0,0,a,b,x,y,0,99,&status);
 if(status)return 6;
 a[0]=INT_MAX;b[0]=INT_MAX;a[1]=INT_MAX;b[1]=INT_MAX;a[2]=0;b[2]=0;
 example_dispatch_complex(3,0,0,a,b,x,y,0,99,&status);
 if(status!=9)return 7;
 example_grow(2,1,x,&status,y);
 if(status!=9 || y[0]!=0)return 8;
 example_grow(2,2,x,&status,y);
 if(status || y[0]!=4 || y[1]!=1)return 9;
 int value=0;example_choose(7,&status,&value);
 if(status || value!=10)return 10;
 double zx[4]={1,.5,2,.25},zy[4]={-71,-71,-71,-71};
 example_shift(2,1,zx,zy,&status);
 if(status!=9 || zy[0]!=-71)return 11;
 example_shift(2,2,zx,zy,&status);
 if(status || zy[0]!=2 || zy[1]!=.25 || zy[2]!=1 || zy[3]!=.5)return 12;
 return 0;
}
'''

PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for r in range(16):
 shape=[2]+[1]*(r-1) if r else []
 n=2 if r else 1
 for z in (False,True):
  method=api.dispatch_complex if z else api.dispatch_real
  x=np.arange(1,n+1,dtype=float)
  if z:x=x+.25j
  for flip in (None,False,True):
   result=method(np.array(shape,dtype=np.int32),np.array(shape,dtype=np.int32),x,flip,ny=n)
   assert result.status==0
   np.testing.assert_array_equal(result.outputs['y'],x*(r+1+(0 if flip is None else 20 if flip else 10)))
np.testing.assert_array_equal(api.fixed(np.ones((2,3)),False).outputs['y'],13)
for bad in (0,1,2,'false'):
 try:api.dispatch_real([2],[2],[1.,2.],bad,ny=2)
 except TypeError:pass
 else:raise AssertionError('nonboolean accepted')
assert api.choose(7).outputs['value']==10
np.testing.assert_array_equal(api.grow([1.,2.],m=2).outputs['value'],[2,4])
np.testing.assert_array_equal(api.shift([1+.5j,2+.25j],m=2).outputs['value'],[2+.25j,1+.5j])
def work(k):return api.dispatch_real([2],[2],[k,k],ny=2).outputs['y']
with ThreadPoolExecutor(max_workers=4) as pool:
 for k,result in enumerate(pool.map(work,range(12))):np.testing.assert_array_equal(result,2*k)
'''


del _Fixture
