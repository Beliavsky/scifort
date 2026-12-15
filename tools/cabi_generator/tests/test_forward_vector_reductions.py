# SPDX-License-Identifier: MIT
"""Reviewed vector-reduction callbacks, native rank dispatch and exception frames."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
        'public::evaluate_pure,evaluate_impure','abstract interface']
    for pure in (False,True):
        name='reduce_'+('pure' if pure else 'impure')
        lines+=[('pure ' if pure else '')+'function '+name+'(values) result(value)',
            'import c_double','implicit none','real(c_double),intent(in)::values(:)',
            'real(c_double)::value','end function']
    lines+=['end interface','contains']
    for pure in (False,True):
        category='pure' if pure else 'impure'
        lines+=['recursive subroutine evaluate_'+category+'(x,func,y,status)',
            'real(c_double),intent(in)::x(..)','procedure(reduce_'+category+')::func',
            'real(c_double),intent(out)::y(:)','integer,intent(out)::status',
            'real(c_double),allocatable::flat(:)','status=1','if(size(y)/=2)return','select rank(x)']
        for rank in range(16):
            lines+=['rank('+str(rank)+')','flat=[x]' if rank==0 else 'flat=reshape(x,[size(x)])']
        lines+=['end select','y(1)=func(flat)','y(2)=func(flat(size(flat):1:-1))',
            'status=0','end subroutine']
    return '\n'.join(lines+['end module',''])


class VectorReductionTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        shapes=dict(x=['nx'],y=['ny'],x_shape=['r'])
        docs=dict(x='packed input values',y='two reduction results',x_shape='source extents',
                  func='synchronous caller reduction',status='completion')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']={d:'buffer extent' for d in ('nx','ny','r')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        for pure in (False,True):
            category='pure' if pure else 'impure';name='evaluate_'+category
            rule=dict(source='native.f90',module='original',interface='reduce_'+category,
                mode='vector_reduction',pure=pure,lifetime='call')
            self.bridge['entries'].append(dict(name=name,target=name,description='Forward a vector reduction.',
                shapes=shapes,argument_docs=docs,rank_dispatch=dict(arrays=dict(x='x_shape'),minimum_rank=0,maximum_rank=15),
                callback_adapters=dict(func=rule)))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in ('nx','ny','r')],shapes=shapes,
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Forward a vector reduction.',argument_docs=dict(docs,context='borrowed read-only context'),
                native_array_attributes=dict(x=['contiguous','target']),callbacks=dict(func=dict(
                    interface='fb_reduce_real_1_'+category,signature='real_vector_to_real' if pure else
                    'real_vector_to_real_impure',context='context')))
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(ny=2)

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t)
        return outputs

    def test_declarations_purity_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        base=copy.deepcopy(self.bridge)
        for field,value in (('pure',True),('pure',0),('lifetime','retained'),('interface','missing')):
            self.bridge=copy.deepcopy(base);self.bridge['entries'][0]['callback_adapters']['func'][field]=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        for before,after in (('values(:)','values(:,:)'),('intent(in)::values','intent(inout)::values'),
                             ('real(c_double)::value','real(c_double)::value(1)'),
                             ('procedure(reduce_impure)::func','procedure(reduce_impure),optional::func')):
            self.native.write_text(provider().replace(before,after))
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        calls=[]
        for category in ('pure','impure'):
            symbol='example_evaluate_'+category
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',output[self.root/'adapter.h'])[1])
            values=dict(nx='3',ny='2',r='1',x_shape='shape',x='x',y='y',func='reduce',context='&shift',status='&status')
            calls+=[symbol+'('+','.join(values[n] for n in params)+');',
                    'if(status || fabs(y[0]-14.5)>1e-12 || fabs(y[1]-10.5)>1e-12)return 1;']
        (self.root/'client.c').write_text('''#include "adapter.h"
#include <math.h>
static double reduce(int n,const double *x,void *context){
 double value=*(const double *)context;for(int i=0;i<n;i++)value+=(i+1)*x[i];return value;
}
int main(void){int status,shape[1]={3};double x[3]={1,2,3},y[2],shift=.5;
'''+ '\n'.join(calls)+'\nreturn 0;}\n')
        (self.root/'check.py').write_text(PYTHON)
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import ctypes as C,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def reduce(x):
 assert not x.flags.writeable
 return np.dot(np.arange(1,x.size+1),x)
for rank in range(16):
 for empty in (False,True):
  if rank==0 and empty:continue
  dims=np.ones(rank,np.intc)
  if rank:dims[0]=0 if empty else 3
  x=np.arange(int(np.prod(dims)),dtype=float)+1
  for category in ('pure','impure'):
   result=getattr(api,'evaluate_'+category)(dims,x,reduce)
   assert result.status==0
   weights=np.arange(1,x.size+1)
   np.testing.assert_allclose(result.outputs['y'],[np.dot(weights,x),np.dot(weights,x[::-1])])
marker=RuntimeError('callback identity')
def failed(x):raise marker
out=np.full(2,19.)
try:api.evaluate_impure([3],[1.,2.,3.],failed,out={'y':out})
except RuntimeError as error:assert error is marker
else:raise AssertionError('lost exception')
np.testing.assert_array_equal(out,19.)
def nested(x):return api.evaluate_impure([x.size],x,np.sum).outputs['y'][0]
np.testing.assert_allclose(api.evaluate_impure([3],[1.,2.,3.],nested).outputs['y'],[6.,6.])
with ThreadPoolExecutor(max_workers=4) as pool:
 for result in pool.map(lambda i:api.evaluate_impure([3],[i,2.,3.],np.sum),range(20)):
  assert result.status==0
'''

del _Fixture

if __name__=='__main__':unittest.main()
