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
    def test_callbacks_with_independent_rank_dispatch(self):
        source=provider().replace('abstract interface','public::independent_map\nabstract interface',1)
        body='''recursive subroutine independent_map(x,y,mapping,status)
real(c_double),contiguous,target,intent(in)::x(..)
complex(c_double),contiguous,target,intent(out)::y(..)
procedure(map_real_1)::mapping
integer,intent(out)::status
integer,allocatable::indices(:)
real(c_double),allocatable::coordinates(:)
complex(c_double),pointer::yp(:)
integer::i
allocate(indices(rank(y)),coordinates(rank(x)))
do i=1,rank(y)
indices(i)=i
end do
call mapping(indices,coordinates)
if(size(y)>0)then
call c_f_pointer(c_loc(y),yp,[size(y)])
yp=cmplx(sum(coordinates),-sum(coordinates),c_double)
end if
status=0
end subroutine independent_map
'''
        source=source.replace('only:c_double','only:c_double,c_loc,c_f_pointer',1)
        source=source.rsplit('end module',1)[0]+body+'end module\n';self.native.write_text(source)
        entry=copy.deepcopy(self.bridge['entries'][0])
        entry.update(name='independent_map',target='independent_map',
            shapes=dict(y_shape=['ry'],x_shape=['rx'],x=['nx'],y=['ny']),
            argument_docs=dict(y_shape='destination extents',x_shape='source extents',x='source',
                y='destination',mapping='coordinate callback',status='completion'),
            rank_dispatch=dict(arrays=dict(y='y_shape',x='x_shape'),minimum_rank=1,maximum_rank=15,
                independent_arrays=dict(x=dict(minimum_rank=1,maximum_rank=15))))
        self.bridge['entries'].append(entry);self.emit()
        policy=copy.deepcopy(self.config['subroutines']['apply_real_1'])
        policy.update(symbol='example_independent_map',shapes=entry['shapes'],
            dimensions=[dict(name=n,minimum=0) for n in ('rx','ry','nx','ny')],
            native_array_attributes={n:['contiguous','target'] for n in ('x','y')},
            argument_docs=dict(entry['argument_docs'],context='borrowed context'))
        self.config['subroutines']['independent_map']=policy
        self.config['argument_docs'].update({n:'extent' for n in ('rx','ry','nx','ny')})
        self.config['omit_internal_implementations']=['independent_map']
        self.policy['array_groups']['optional']['output_dimensions']['independent_map']=dict(ny=0)
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        (self.root/'combined.py').write_text(COMBINED)
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/('combined-'+label);folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'combined.py',self.root/'python',library],folder)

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


COMBINED='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def evaluate(rx,ry):
 def mapping(indices):
  assert indices.dtype==np.dtype(np.intc) and not indices.flags.writeable
  np.testing.assert_array_equal(indices,np.arange(1,ry+1))
  return np.full(rx,indices.sum(),dtype=float)
 r=api.independent_map(y_shape=np.ones(ry,np.intc),x_shape=np.ones(rx,np.intc),
                       x=[1.],mapping=mapping,ny=1)
 assert r.status==0
 expected=rx*ry*(ry+1)/2
 np.testing.assert_array_equal(r.outputs['y'],expected-1j*expected)
for rx in range(1,16):
 for ry in range(1,16):evaluate(rx,ry)
def fail(indices):raise RuntimeError('combined callback failure')
out=np.full(1,17+3j)
try:api.independent_map(y_shape=np.ones(2,np.intc),x_shape=np.ones(3,np.intc),
                       x=[1.],mapping=fail,ny=1,out={'y':out})
except RuntimeError as e:assert str(e)=='combined callback failure'
else:raise AssertionError('failure not propagated')
np.testing.assert_array_equal(out,17+3j)
with ThreadPoolExecutor(max_workers=4) as pool:
 list(pool.map(lambda k:evaluate(k%15+1,(2*k)%15+1),range(32)))
'''


if __name__=='__main__':unittest.main()
