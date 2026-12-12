# SPDX-License-Identifier: MIT
"""Optional native assumed-rank inputs/outputs and fixed packed-state ranks."""
import copy
import os
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double,c_loc,c_f_pointer',
           'implicit none','private']
    variants=[(cat,packed,False) for cat in ('real','complex','integer') for packed in (False,True)]
    variants.append(('real',False,True))
    names=[('lift_' if lift else 'packed_' if packed else 'step_')+cat for cat,packed,lift in variants]
    lines+=['public :: '+name for name in names]+['contains']
    for (cat,packed,lift),name in zip(variants,names):
        typ=cat+'(c_double)' if cat!='integer' else cat
        xshape='d1,...,dr';yshape=xshape+',1' if lift else xshape
        lines+=['recursive subroutine '+name+'(x,y,mode,seed,last,status)',
            '!! r=rank(x), d_j=size(x,j); empty extents are permitted; r=0 denotes a scalar.',
            '!! n=product(shape(x)); all arrays have n storage elements, including scalar n=1.',
            typ+',contiguous,target,intent(in) :: x(..) !! shape ('+xshape+'); input array',
            typ+',contiguous,target,intent(out) :: y(..) !! shape ('+yshape+'); corresponding output',
            typ+',contiguous,target,intent(in),optional :: seed(..) !! shape ('+
                ('n' if packed else xshape)+'); initial state',
            typ+',contiguous,target,intent(out),optional :: last(..) !! shape ('+
                ('n' if packed else yshape)+'); final state',
            'integer,intent(in) :: mode !! one fails after writes; otherwise success',
            'integer,intent(out) :: status !! zero success; two shape; three requested failure',
            typ+',pointer :: xp(:),yp(:),sp(:),lp(:)','integer :: n','status=2',
            'n=size(x)','if(rank(y)/=rank(x)'+('+1' if lift else '')+')return',
            'if(any(shape(y)/='+('[shape(x),1]' if lift else 'shape(x)')+'))return',
            'if(present(seed))then',
            ' if(rank(seed)/='+('1' if packed else 'rank(x)')+')return',
            ' if(size(seed)/=n)return']
        if not packed:lines+=[' if(any(shape(seed)/=shape(x)))return']
        lines+=['end if','if(present(last))then',
            ' if(rank(last)/='+('1' if packed else 'rank(y)')+')return',' if(size(last)/=n)return']
        if not packed:lines+=[' if(any(shape(last)/=shape(y)))return']
        lines+=['end if','if(n>0)then',' call c_f_pointer(c_loc(x),xp,[n])',
            ' call c_f_pointer(c_loc(y),yp,[n])',' yp=xp+rank(x)+1',
            ' if(present(seed))then','  call c_f_pointer(c_loc(seed),sp,[n])','  yp=yp+sp',' end if',
            ' if(present(last))then','  call c_f_pointer(c_loc(last),lp,[n])','  lp=yp+100',' end if',
            'end if','status=0','if(mode==1)status=3','end subroutine '+name]
    return '\n'.join(lines+['end module'])+'\n'


class OptionalRankDispatchTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={}
        defaults={};outputs={};fallbacks={}
        variants=[(cat,packed,False) for cat in ('real','complex','integer') for packed in (False,True)]
        variants.append(('real',False,True))
        variants.extend((cat,2,False) for cat in ('real','complex','integer'))
        for cat,packed,lift in variants:
            name=('scalar_' if packed==2 else 'lift_' if lift else 'packed_' if packed else 'step_')+cat
            shapes=dict(x_shape=['rx'],y_shape=['ry'],seed_shape=['rs'],last_shape=['rl'],
                        x=['nx'],y=['ny'],seed=['ns'],last=['nl'])
            docs=dict(x_shape='input extents',y_shape='output extents',seed_shape='optional state extents',
                last_shape='optional result extents',x='input',y='output',seed='initial state',last='final state',
                mode='one requests native failure',status='completion')
            dispatch=dict(arrays={n:n+'_shape' for n in ('x','y','seed','last')},
                          minimum_rank=0,maximum_rank=0 if packed==2 else 14 if lift else 15,
                          optional_arrays=['seed','last'])
            if packed:dispatch['fixed_ranks']=dict(seed=0 if packed==2 else 1,last=0 if packed==2 else 1)
            if lift:dispatch['rank_offsets']=dict(y=1,last=1)
            self.bridge['entries'].append(dict(name=name,target='step_'+cat if packed==2 else name,shapes=shapes,
                description='Dispatch reviewed optional rank members.',argument_docs=docs,rank_dispatch=dispatch))
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0)
                for d in ('rx','ry','rs','rl','nx','ny','ns','nl')],shapes=shapes,status_argument='status',
                invalid_status=9,description='Dispatch optional rank members.',shape_contract=True,
                recursive_adapter=True,optional_arrays=dict(seed='has_seed'),
                optional_outputs=dict(last='want_last'),output_error_status=11,
                native_array_attributes={n:['contiguous','target'] for n in ('x','y','seed','last')},
                argument_docs=dict(docs,has_seed='zero absent; one present',want_last='zero absent; one present'))
            defaults[name]=dict(want_last=0);outputs[name]=dict(ny=0,nl=0);fallbacks[name]=dict(ns=0)
        self.config['argument_docs']={d:'buffer extent' for d in ('rx','ry','rs','rl','nx','ny','ns','nl')}
        self.policy['array_groups']['optional'].update(defaults=defaults,output_dimensions=outputs,
                                                     dimension_defaults=fallbacks)
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_reconstructed_array_views_are_contiguous(self):
        source=next(iter(self.emit().values()))
        arrays=[line for line in source.splitlines() if 'pointer :: fb_' in line and '(' in line.split('::')[1]]
        scalars=[line for line in source.splitlines() if 'pointer :: fb_' in line and '(' not in line.split('::')[1]]
        self.assertTrue(arrays)
        self.assertTrue(scalars)
        self.assertTrue(all(', contiguous, pointer ::' in line for line in arrays))
        self.assertTrue(all(', contiguous' not in line for line in scalars))

    def test_metadata_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        before=self.native.read_bytes();baseline=copy.deepcopy(self.bridge)
        bad=[dict(optional_arrays=[]),dict(optional_arrays=['seed']),dict(optional_arrays=['seed','seed','last']),
             dict(optional_arrays=['x','last']),dict(optional_arrays='seed'),dict(fixed_ranks={}),
             dict(fixed_ranks=dict(unknown=1)),dict(fixed_ranks=dict(seed=True)),dict(fixed_ranks=dict(seed=16)),
             dict(fixed_ranks=dict(seed=-1)),dict(fixed_ranks=dict(seed=1),rank_offsets=dict(seed=1)),
             dict(fixed_ranks=dict(x=1)),dict(arrays={n:n+'_shape' for n in ('seed','x','y','last')})]
        for update in bad:
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['rank_dispatch'].update(update)
            with self.subTest(update=update),self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][0]['rank_dispatch'].pop('optional_arrays')
        with self.assertRaises(ValueError):self.emit()
        self.assertEqual(self.native.read_bytes(),before)
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        client=self.root/'client.c';client.write_text(CLIENT,encoding='ascii')
        check=self.root/'check.py';check.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
            run(['python',check,self.root/'python',lib],folder)


CLIENT='''#include "adapter.h"
int main(void){
 int dims[1]={2},bad[1]={-1},status;
 double x[2]={1,2},y[2],seed[2]={3,4},last[2]={-71,-71};
 for(int r=0;r<=1;r++)for(int s=0;s<=1;s++)for(int t=0;t<=1;t++){
  int n=r?2:1;
  example_step_real(r,r,r,r,n,n,s?n:0,t?n:0,dims,dims,s?dims:bad,t?dims:bad,
                    x,y,0,s,seed,t,last,&status);
  if(status)return 1;
  for(int i=0;i<n;i++)if(y[i]!=x[i]+r+1+(s?seed[i]:0))return 2;
  if(t)for(int i=0;i<n;i++)if(last[i]!=y[i]+100)return 3;
 }
 last[0]=-71;last[1]=-71;
 example_step_real(1,1,1,1,2,2,2,2,dims,dims,dims,dims,x,y,1,1,seed,1,last,&status);
 if(status!=3 || last[0]!=-71 || last[1]!=-71)return 4;
 return 0;
}
'''

PYTHON='''import ctypes as C,itertools,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def dims(value):return np.asarray(value,dtype=np.int32)
for cat in ('real','complex','integer'):
 for packed in (False,True):
  method=getattr(api,('packed_' if packed else 'step_')+cat)
  for rank in range(16):
   for empty in ((False,True) if rank else (False,)):
    shape=[0 if empty else 2]+[1]*(rank-1) if rank else []
    n=int(np.prod(shape));x=np.arange(1,n+1,dtype=np.int32 if cat=='integer' else float)
    if cat=='complex':x=x+.25j*x
    state_shape=[n] if packed else shape
    for s,t in itertools.product((False,True),repeat=2):
     out=method(dims(shape),dims(shape),dims(state_shape if s else [-99]),dims(state_shape if t else [-98]),x,0,
         seed=x+3 if s else None,want_last=int(t),ny=n,nl=n if t else 0)
     assert out.status==0,(cat,packed,rank,empty,s,t,out.status)
     expected=x+rank+1+(x+3 if s else 0)
     np.testing.assert_array_equal(out.outputs['y'],expected)
     if t:np.testing.assert_array_equal(out.outputs['last'],expected+100)
     else:assert out.outputs['last'] is None
  canary=np.full(2,-71,dtype=np.complex128 if cat=='complex' else np.int32 if cat=='integer' else float)
  result=method([2],[2],[2],[2],np.array([1,2],dtype=x.dtype),1,
      seed=np.array([3,4],dtype=x.dtype),want_last=1,ny=2,nl=2,out={'last':canary})
  assert result.status==3 and result.outputs['last'] is None
  np.testing.assert_array_equal(canary,-71)
  assert method([2],[2],[1],[2],[1,2],0,seed=[3,4],ny=2).status==9
  assert method([2],[2],[-1],[-1],[1,2],0,ny=2).status==0
for rank in range(15):
 shape=[2]+[1]*(rank-1) if rank else [];out_shape=shape+[1];n=int(np.prod(shape))
 out=api.lift_real(dims(shape),dims(out_shape),dims(shape),dims(out_shape),np.arange(n,dtype=float),0,
     seed=np.ones(n),want_last=1,ny=n,nl=n)
 assert out.status==0,(rank,out.status)
 np.testing.assert_array_equal(out.outputs['y'],np.arange(n)+rank+2)
 np.testing.assert_array_equal(out.outputs['last'],np.arange(n)+rank+102)
for cat in ('real','complex','integer'):
 method=getattr(api,'scalar_'+cat)
 x=np.array([2],dtype=np.int32 if cat=='integer' else np.complex128 if cat=='complex' else float)
 for s,t in itertools.product((False,True),repeat=2):
  result=method(dims([]),dims([]),dims([]),dims([]),x,0,
      seed=x.copy() if s else None,want_last=int(t),ny=1,nl=1 if t else 0)
  assert result.status==0,(cat,s,t,result.status)
  np.testing.assert_array_equal(result.outputs['y'],x+1+(x if s else 0))
  if t:np.testing.assert_array_equal(result.outputs['last'],x+101+(x if s else 0))
def work(k):return api.packed_real([2],[2],[2],[2],[k,k],0,seed=[1,1],want_last=1,ny=2,nl=2).outputs['last']
with ThreadPoolExecutor(max_workers=4) as pool:
 for k,value in enumerate(pool.map(work,range(12))):np.testing.assert_array_equal(value,k+103)
'''

del _Fixture
