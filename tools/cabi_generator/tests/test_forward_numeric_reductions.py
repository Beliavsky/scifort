# SPDX-License-Identifier: MIT
"""Paired real/complex vector reductions reuse descriptor-free array callbacks."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

CASES=tuple((a,b) for a in ('real','complex') for b in ('real','complex'))


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private']
    lines+=['public::evaluate_'+a[0]+b[0] for a,b in CASES]
    lines+=['abstract interface']
    for a,b in CASES:
        lines+=['function reduce_'+a[0]+b[0]+'(values) result(value)',
            'import c_double','implicit none',a+'(c_double),intent(in)::values(:)',
            b+'(c_double)::value','end function']
    lines+=['end interface','contains']
    for a,b in CASES:
        code=a[0]+b[0]
        lines+=['recursive subroutine evaluate_'+code+'(x,func,y,status)',
            a+'(c_double),intent(in)::x(..)','procedure(reduce_'+code+')::func',
            b+'(c_double),intent(out)::y(:)','integer,intent(out)::status',
            a+'(c_double),allocatable::flat(:)','status=1','if(size(y)/=2)return','select rank(x)']
        for rank in range(16):
            lines+=['rank('+str(rank)+')','flat=[x]' if rank==0 else 'flat=reshape(x,[size(x)])']
        lines+=['end select','y(1)=func(flat)','y(2)=func(flat(size(flat):1:-1))',
            'status=0','end subroutine']
    return '\n'.join(lines+['end module',''])


class NumericReductionTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        shapes=dict(x=['nx'],y=['ny'],x_shape=['r'])
        docs=dict(x='packed input values',y='two reduction results',x_shape='source extents',
                  func='synchronous paired reduction',status='completion')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={}
        self.config['argument_docs']={d:'buffer extent' for d in ('nx','ny','r')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        for a,b in CASES:
            code=a[0]+b[0];name='evaluate_'+code
            rule=dict(source='native.f90',module='original',interface='reduce_'+code,
                mode='vector_reduction',pure=False,lifetime='call',category=a,result_category=b)
            self.bridge['entries'].append(dict(name=name,target=name,description='Forward a numeric reduction.',
                shapes=shapes,argument_docs=docs,
                rank_dispatch=dict(arrays=dict(x='x_shape'),minimum_rank=0,maximum_rank=15),
                callback_adapters=dict(func=rule)))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in ('nx','ny','r')],shapes=shapes,
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Forward a numeric reduction.',argument_docs=dict(docs,context='borrowed context'),
                native_array_attributes=dict(x=['contiguous','target']),callbacks=dict(func=dict(
                    interface='fb_reduce_pair_'+a+'_'+b+'_1',signature='arrays_to_arrays',context='context',
                    error_status=8,arguments=[dict(category=a,rank=1,intent='in'),
                                              dict(category=b,rank=1,intent='out')])) )
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(ny=2)

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t)
        return outputs

    def test_categories_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        base=copy.deepcopy(self.bridge)
        for key,value in (('category','integer'),('result_category','logical'),('pure',True),
                          ('category',None),('result_category',False)):
            self.bridge=copy.deepcopy(base)
            self.bridge['entries'][0]['callback_adapters']['func'][key]=value
            with self.assertRaises(ValueError):self.emit()
        for missing in ('category','result_category'):
            self.bridge=copy.deepcopy(base)
            del self.bridge['entries'][0]['callback_adapters']['func'][missing]
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        for before,after in (('values(:)','values(:,:)'),('intent(in)::values','intent(inout)::values'),
                             ('complex(c_double)::value','real(c_double)::value'),
                             ('real(c_double)::value','real(c_double)::value(1)'),
                             ('procedure(reduce_rr)::func','procedure(reduce_rr),optional::func')):
            self.native.write_text(provider().replace(before,after))
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        calls=[]
        for a,b in CASES:
            code=a[0]+b[0];symbol='example_evaluate_'+code
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
            vals=dict(nx='3',ny='2',r='1',x_shape='shape',x='x_'+a[0],y='y',func='reduce_'+code,
                      context='&ctx',status='&status')
            calls += ['ctx.calls=0;ctx.fail=0;',symbol+'('+','.join(vals[n] for n in params)+');',
                'if(status || ctx.calls!=2 || fabs(y[0]-14.5)>1e-12)return 1;',
                ('if(fabs(y[1]+14)>1e-12 || fabs(y[2]-10.5)>1e-12 || fabs(y[3]+10)>1e-12)return 2;'
                 if b=='complex' else 'if(fabs(y[1]-10.5)>1e-12)return 2;'),
                'ctx.calls=0;ctx.fail=1;for(int i=0;i<4;i++)y[i]=73;',
                symbol+'('+','.join(vals[n] for n in params)+');',
                'if(status!=8 || ctx.calls!=1)return 3;',
                'for(int i=0;i<4;i++)if(y[i]!=73)return 4;']
        functions=[]
        for a,b in CASES:
            expression='x[i]' if a=='real' else 'x[2*i]+x[2*i+1]'
            functions += ['static int reduce_'+a[0]+b[0]+'(int n,const double *x,int m,double *y,void *context){',
                'struct Context *ctx=(struct Context *)context;ctx->calls++;',
                'if(ctx->fail)return 19;', 'if(m!=1)return 20;',
                'double value=0;for(int i=0;i<n;i++)value+=(i+1)*('+expression+');',
                'y[0]=value+.5;'+('y[1]=-value;' if b=='complex' else ''),'return 0;}']
        (self.root/'client.c').write_text('#include "adapter.h"\n#include <math.h>\n'
            'struct Context{int calls,fail;};\n'+'\n'.join(functions)+
            '\nint main(void){int status,shape[1]={3};struct Context ctx={0,0};'
            'double x_r[3]={1,2,3},x_c[6]={.5,.5,1,1,1.5,1.5},y[4];\n'+
            '\n'.join(calls)+'\nreturn 0;}\n')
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


PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))

def reducer(a,b):
 def f(x):
  assert not x.flags.writeable
  assert np.iscomplexobj(x)==(a=='c')
  values=x.real+x.imag if a=='c' else x
  value=np.dot(np.arange(1,x.size+1),values)
  return np.array([value+.5-1j*value if b=='c' else value+.5])
 return f

for rank in range(16):
 for empty in (False,True):
  if rank==0 and empty:continue
  dims=np.ones(rank,np.intc)
  if rank:dims[0]=0 if empty else 3
  real=np.arange(int(np.prod(dims)),dtype=float)+1
  for a in 'rc':
   x=real/2+1j*real/2 if a=='c' else real
   for b in 'rc':
    f=reducer(a,b);result=getattr(api,'evaluate_'+a+b)(dims,x,f)
    assert result.status==0
    weights=np.arange(1,x.size+1)
    v=np.array([np.dot(weights,real),np.dot(weights,real[::-1])])
    expected=v+.5-1j*v if b=='c' else v+.5
    np.testing.assert_allclose(result.outputs['y'],expected)

marker=RuntimeError('callback identity')
def failed(x):raise marker
out=np.full(2,19.+7j)
try:api.evaluate_cc([3],[1j,2j,3j],failed,out={'y':out})
except RuntimeError as error:assert error is marker
else:raise AssertionError('lost exception')
np.testing.assert_array_equal(out,19.+7j)
for bad in (lambda x:1j,lambda x:np.ones(2),lambda x:['not numeric']):
 try:api.evaluate_cc([1],[1j],bad,out={'y':out})
 except (TypeError,ValueError):pass
 else:raise AssertionError('accepted invalid callback result')
 np.testing.assert_array_equal(out,19.+7j)
real_out=np.full(2,23.)
try:api.evaluate_cr([1],[1j],lambda x:np.array([1j]),out={'y':real_out})
except ValueError:pass
else:raise AssertionError('accepted a complex result for a real reduction')
np.testing.assert_array_equal(real_out,23.)

def nested(x):
 return api.evaluate_cc([x.size],x,lambda v:np.array([np.sum(v)])).outputs['y'][:1]
np.testing.assert_allclose(api.evaluate_cc([3],[1j,2j,3j],nested).outputs['y'],[6j,6j])
with ThreadPoolExecutor(max_workers=4) as pool:
 for i,result in enumerate(pool.map(lambda i:api.evaluate_cc([3],[i+1j,2j,3j],nested),range(20))):
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['y'],[i+6j,i+6j])
'''

del _Fixture

if __name__=='__main__':unittest.main()
