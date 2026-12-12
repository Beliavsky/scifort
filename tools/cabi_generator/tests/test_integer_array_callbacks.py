# SPDX-License-Identifier: MIT
"""Integer coordinate inputs with independently shaped real/complex callback results."""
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
    cases=[(cat,r) for cat in ('real','complex') for r in (1,2,3)]
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
           'public::'+','.join('apply_'+cat+'_'+str(r) for cat,r in cases),'abstract interface']
    for cat,r in cases:
        dims=','.join(':' for _ in range(r))
        lines+=['subroutine map_'+cat+'_'+str(r)+'(indices,values)','import c_double','implicit none',
            'integer,intent(in)::indices('+dims+')',cat+'(c_double),intent(out)::values('+dims+')','end subroutine']
    lines+=['end interface','contains']
    for cat,r in cases:
        name='apply_'+cat+'_'+str(r);dims=','.join(':' for _ in range(r))
        rev=lambda n:','.join('size('+n+','+str(i+1)+'):1:-1' for i in range(r))
        lines+=['recursive subroutine '+name+'(indices,mapping,values,status)',
            'integer,intent(in)::indices('+dims+') !! integer callback arguments',
            'procedure(map_'+cat+'_'+str(r)+')::mapping !! synchronous mapping',
            cat+'(c_double),intent(out)::values('+dims+') !! independently shaped results',
            'integer,intent(out)::status !! native completion',
            'call mapping( &','indices('+rev('indices')+'), &','values('+rev('values')+'))',
            'status=0','end subroutine']
    return '\n'.join(lines+['end module'])+'\n'


class IntegerCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']={};outputs={}
        for cat in ('real','complex'):
            for r in (1,2,3):
                name='apply_'+cat+'_'+str(r)
                records=[dict(category='integer',rank=r,intent='in'),dict(category=cat,rank=r,intent='out')]
                shapes=dict(indices=['nx'+str(i+1) for i in range(r)],values=['ny'+str(i+1) for i in range(r)])
                docs=dict(indices='integer indices',values='independent destination',mapping='synchronous coordinate map',status='completion')
                rule=dict(source='native.f90',module='original',interface='map_'+cat+'_'+str(r),
                          mode='array_subroutine',arguments=records,lifetime='call')
                self.bridge['entries'].append(dict(name=name,target=name,description='Map integer coordinates.',
                    shapes=shapes,argument_docs=docs,callback_adapters=dict(mapping=rule)))
                self.config['subroutines'][name]=dict(symbol='example_'+name,
                    dimensions=[dict(name=d,minimum=0) for ds in shapes.values() for d in ds],shapes=shapes,
                    status_argument='status',invalid_status=9,description='Map integer coordinates.',
                    shape_contract=True,recursive_adapter=True,argument_docs=dict(docs,context='borrowed context'),
                    callbacks=dict(mapping=dict(interface='fb_arrays_multi'+'i'+str(r)+'n'+cat[0]+str(r)+'t',
                        signature='arrays_to_arrays',arguments=records,error_status=8,context='context')))
                self.config['argument_docs'].update({d:'independent extent' for ds in shapes.values() for d in ds})
                outputs[name]={d:0 for d in shapes['values']}
        self.policy['array_groups']['optional']['output_dimensions']=outputs
        self.emit()

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t)
        return output

    def test_policy_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for field,value in (('lifetime','retained'),('interface','missing'),('arguments',[]),
                            ('arguments',[dict(category='integer',rank=1,intent='out'),dict(category='real',rank=1,intent='in')]),
                            ('arguments',[dict(category='integer',rank=2,intent='in'),dict(category='real',rank=1,intent='out')])):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['mapping'][field]=value
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        (self.root/'check.py').write_text(PYTHON)
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_apply_complex_1\(([^;]+)\);',output[self.root/'adapter.h'])[1])
        values=dict(nx1='2',ny1='3',indices='x',mapping='map',values='y',context='&fail',status='&status')
        call='example_apply_complex_1('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
static int map(int nx,const int *x,int ny,double *y,void *context){
int i;if(nx!=2 || x[0]!=5 || x[1]!=4)return 1;
if(*(int *)context)return 1;
for(i=0;i<ny;i++){y[2*i]=9+i;y[2*i+1]=-9-i;}
return 0;}
int main(void){int status=0,fail=0,x[2]={4,5};double y[6]={0};
'''+call+'''
if(status || y[0]!=11 || y[1]!=-11 || y[4]!=9)return 1;
fail=1;y[0]=17;y[5]=17;
'''+call+'''
if(status!=8 || y[0]!=17 || y[5]!=17)return 2;
return 0;}
''')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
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
def evaluate(cat,rank,empty=False):
 shape=(2,)*rank;destination=(3,)+(2,)*(rank-1)
 indices=np.arange(2**rank,dtype='>i4').reshape(shape)+1
 if empty:indices=np.empty((0,)*rank,dtype=np.intc)
 reverse=tuple(slice(None,None,-1) for _ in range(rank))
 seen=[]
 def mapping(x):
  assert x.dtype==np.dtype(np.intc) and not x.flags.writeable
  np.testing.assert_array_equal(x,indices[reverse]);seen.append(x.copy())
  y=x.sum()+np.arange(np.prod(destination)).reshape(destination,order='F')
  return y*(1-1j) if cat=='complex' else y
 method=getattr(api,'apply_'+cat+'_'+str(rank))
 options={'ny'+str(i+1):n for i,n in enumerate(destination)}
 r=method(indices,mapping,**options);assert r.status==0
 expected=(indices.sum()+np.arange(np.prod(destination)).reshape(destination,order='F'))[reverse]
 if cat=='complex':expected=expected*(1-1j)
 np.testing.assert_array_equal(r.outputs['values'],expected);assert len(seen)==1
 return method,indices,options
for cat in ('real','complex'):
 for rank in (1,2,3):evaluate(cat,rank);evaluate(cat,rank,empty=True)
method,x,options=evaluate('complex',2)
out=np.full((3,2),17+3j,order='F')
def failure(x):raise RuntimeError('coordinate failure')
for callback in (failure,lambda x:np.zeros((2,3)),lambda x:None):
 try:method(x,callback,out={'values':out},**options)
 except (RuntimeError,ValueError):pass
 else:raise AssertionError('callback failure was not re-raised')
 np.testing.assert_array_equal(out,17+3j)
def mutation(x):x.flat[0]=0;return np.zeros((3,2))
try:method(x,mutation,**options)
except ValueError:pass
else:raise AssertionError('integer inputs were mutable')
def reenter(x):
 evaluate('real',1)
 return np.zeros((3,2),dtype=complex)
assert method(x,reenter,**options).status==0
with ThreadPoolExecutor(max_workers=4) as pool:
 list(pool.map(lambda k:evaluate('complex' if k%2 else 'real',k%3+1),range(24)))
'''


if __name__=='__main__':unittest.main()
