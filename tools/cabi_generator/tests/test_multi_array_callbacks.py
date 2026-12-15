# SPDX-License-Identifier: MIT
"""Independent multiple-array callbacks, layouts, output transactions and errors."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


def record(category,rank,intent):return dict(category=category,rank=rank,intent=intent)


CASES={
    'real':[record('real',r,i) for i,rs in (('in',(1,2,3)),('out',(3,2,1))) for r in rs],
    'complex':[record('complex',r,i) for i,rs in (('in',(3,1,2)),('out',(2,3,1))) for r in rs],
    'mixed':[record('real',1,'in'),record('complex',2,'in'),record('complex',1,'in'),
             record('complex',3,'out'),record('real',2,'out'),record('complex',1,'out')],
    'single':[record('complex',3,'out'),record('real',1,'in'),record('complex',2,'in')],
}


def source():
    lines=['module example_optional','use iso_c_binding,only:c_double,c_int64_t',
           'implicit none','private','public :: '+','.join('apply_'+c for c in CASES),
           'public :: wide_empty','abstract interface']
    for case,records in CASES.items():
        args=['a'+str(i+1) for i in range(len(records))]
        lines += [f"subroutine callback_{case}({','.join(args)})",'import c_double','implicit none']
        for arg,r in zip(args,records):
            lines += [f"{r['category']}(c_double),intent({r['intent']}) :: {arg}({','.join([':']*r['rank'])}) "
                      '!! unrestricted callback extents']
        lines += ['end subroutine']
    lines += ['end interface','contains']
    for case,records in CASES.items():
        args=['a'+str(i+1) for i in range(len(records))]
        first=next(arg for arg,r in zip(args,records) if r['intent']=='in')
        lines += [f"recursive subroutine apply_{case}({','.join(args)},func,total,status)",
                  f'!! @dimension n = size({first},1)','!! @require n >= 0']
        for arg,r in zip(args,records):
            lines += [f"{r['category']}(c_double),intent({r['intent']}) :: {arg}({','.join([':']*r['rank'])}) "
                      f"!! shape ({','.join(['n']*r['rank'])}); fixture array"]
        lines += [f'procedure(callback_{case}) :: func !! reviewed mapping',
                  'real(c_double),intent(out) :: total !! sum of all output components over two calls',
                  'integer,intent(out) :: status !! native call status','integer :: j','total=0', 'do j=1,2']
        sections=[arg+'('+','.join(f'size({arg},{i+1}):1:-1' for i in range(r['rank']))+')'
                  for arg,r in zip(args,records)]
        lines += ['call func( &',*['    '+s+(',' if i<len(sections)-1 else ')')+' &' if i<len(sections)-1
                  else '    '+s+')' for i,s in enumerate(sections)]]
        for arg,r in zip(args,records):
            if r['intent']=='out':
                metric=f'sum({arg})' if r['category']=='real' else f'sum(real({arg},c_double))+sum(aimag({arg}))'
                lines += [f'total=total+{metric}']
        lines += ['end do','status=0','end subroutine']
    lines += ['recursive subroutine wide_empty(func,total,status)',
              'procedure(callback_single) :: func !! must not receive oversized extents',
              'real(c_double),intent(out) :: total !! unused sum','integer,intent(out) :: status !! call status',
              'complex(c_double),allocatable :: wide(:,:,:)','real(c_double) :: x(0)',
              'complex(c_double) :: y(0,0)',
              'allocate(wide(0,1,int(huge(0),c_int64_t)+1_c_int64_t))',
              'call func(wide,x,y)','total=0','status=0','end subroutine','end module']
    return '\n'.join(lines)+'\n'


class MultiArrayCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(source(),encoding='ascii')
        self.config['argument_docs']=dict(n='common fixture extent',func='reviewed mapping',
            total='output component sum',status='call status',context='borrowed context',
            **{'a'+str(i+1):'fixture array' for i in range(8)})
        self.config['subroutines']={}
        for case,records in CASES.items():
            self.config['subroutines']['apply_'+case]=dict(symbol='example_apply_'+case,
                dimensions=[dict(name='n',minimum=0)],
                shapes={'a'+str(i+1):['n']*r['rank'] for i,r in enumerate(records)},
                status_argument='status',invalid_status=1,shape_contract=True,description='Map fixture arrays.',
                callbacks=dict(func=dict(interface='callback_'+case,signature='arrays_to_arrays',
                    context='context',error_status=8,arguments=records)))
        self.config['subroutines']['wide_empty']=copy.deepcopy(self.config['subroutines']['apply_single'])
        self.config['subroutines']['wide_empty'].update(symbol='example_wide_empty',dimensions=[],shapes={},scalar_only=True)

    def test_metadata_and_rejected_schemas(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        self.assertTrue(all(len(line)<=132 for line in outputs[self.root/'adapter.f90'].splitlines()))
        baseline=copy.deepcopy(self.config)
        rule=baseline['subroutines']['apply_real']['callbacks']['func']
        bad=[dict(arguments=v) for v in (None,[],[{}],rule['arguments']*2,
            [dict(r,intent='in') for r in rule['arguments']])]
        for key,value in (('rank',True),('rank',4),('intent','inout'),('category','integer'),('unknown',1)):
            values=copy.deepcopy(rule['arguments']);values[0][key]=value;bad.append(dict(arguments=values))
        bad += [dict(error_status=0),dict(error_status=True)]
        for update in bad:
            self.config=copy.deepcopy(baseline)
            self.config['subroutines']['apply_real']['callbacks']['func'].update(update)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        for value in (source().replace('subroutine callback_real','pure subroutine callback_real',1),
                      source().replace('intent(in) :: a1(:)','intent(inout) :: a1(:)',1),
                      source().replace('real(c_double),intent(in) :: a1','complex(c_double),intent(in) :: a1',1)):
            self.source.write_text(value,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_transactions(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'cases.json').write_text(json.dumps(CASES))
        (self.root/'check.py').write_text(PYTHON_CLIENT,encoding='ascii')
        (self.root/'client.c').write_text(c_client(),encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',exe],folder);run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',lib,self.root/'cases.json'],folder)


def c_client():
    lines=['/* SPDX-License-Identifier: MIT */','#include "adapter.h"','#include <stddef.h>',
           'struct context {int fail,calls;};']
    main=['int main(void){','struct context c={0,0};int status;double total;']
    for case,records in CASES.items():
        params=[];body=['struct context *c=(struct context *)context;int j;double sum=0;c->calls++;']
        calls=[];callnames=[]
        for i,r in enumerate(records):
            arg='a'+str(i+1);dims=[arg+'n'+str(j+1) for j in range(r['rank'])]
            params += ['int '+d for d in dims]+[('const double *' if r['intent']=='in' else 'double *')+arg]
            count='*'.join(dims+(['2'] if r['category']=='complex' else []))
            if r['intent']=='in':body += [f'for(j=0;j<{count};j++)sum+={arg}[j];']
            else:calls += [f'for(j=0;j<{count};j++){arg}[j]=sum;']
            size=2**r['rank']*(2 if r['category']=='complex' else 1)
            main += [f'double {case}_{arg}[{size}]={{0}};']
            callnames.append(case+'_'+arg)
        body += calls+['return c->fail?17:0;']
        lines += [f"static int callback_{case}({','.join(params+['void *context'])}){{",*body,'}']
        call=f"example_apply_{case}(2,{','.join(callnames)},callback_{case},&c,&total,&status);"
        main += ['c.fail=0;c.calls=0;',call,'if(status || total!=0 || c.calls!=2)return 1;',
                 'c.fail=1;c.calls=0;total=-77;',call,'if(status!=8 || total!=-77 || c.calls!=1)return 2;']
        main += [f"example_apply_{case}(2,{','.join(callnames)},NULL,NULL,&total,&status);",
                 'if(status!=1)return 3;']
    return '\n'.join(lines+main+['return 0;}'])+'\n'


PYTHON_CLIENT='''import ctypes as C,json,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import CallbackFrame
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]));cases=json.load(open(sys.argv[3]));saved=[]
for case,records in cases.items():
 for n in (2,0):
  inputs=[];expected=0;out={};spec=[r for r in records if r['intent']=='out']
  for i,r in enumerate(records):
   shape=(n,)*r['rank']
   value=np.arange(n**r['rank'],dtype=float).reshape(shape,order='F')
   if r['category']=='complex':value=value+2j
   if r['intent']=='in':inputs.append(value);expected+=value.real.sum()+value.imag.sum()
   else:out['a'+str(i+1)]=np.full(shape,-71,dtype=complex if r['category']=='complex' else float,order='F')
  def mapping(*args):
   for arg,original in zip(args,inputs):
    assert not arg.flags.writeable and arg.flags.f_contiguous
    np.testing.assert_array_equal(arg,original[tuple(slice(None,None,-1) for _ in original.shape)])
    saved.append(arg)
   values=[np.full((n,)*r['rank'],expected+(3j if r['category']=='complex' else 0)) for r in spec]
   return values[0] if len(values)==1 else tuple(values)
  method=getattr(api,'apply_'+case)
  result=method(*inputs,mapping,out=out)
  assert result.status==0
  want=0
  for r in spec:want+=2*n**r['rank']*(expected+(3 if r['category']=='complex' else 0))
  assert result.outputs['total']==want,(case,result.outputs['total'],want)
  error=KeyboardInterrupt('multi-array')
  def broken(*args):raise error
  for value in out.values():value.fill(-71)
  try:method(*inputs,broken,out=out)
  except KeyboardInterrupt as caught:assert caught is error
  else:raise AssertionError('lost exception')
  for value in out.values():np.testing.assert_array_equal(value,-71)
  def bad(*args):
   values=[np.zeros((n,)*r['rank']) for r in spec]
   values[-1]=np.zeros((9,))
   return values[0] if len(values)==1 else values
  try:method(*inputs,bad,out=out)
  except ValueError:pass
  else:raise AssertionError('bad output accepted')
  for value in out.values():np.testing.assert_array_equal(value,-71)
calls=[]
assert api.wide_empty(lambda *args:calls.append(args)).status==8 and not calls
# Test direct runtime atomic output publication independently of outer staging.
records=[dict(category='real',rank=1,intent='in')]+[dict(category='real',rank=1,intent='out')]*2
frame=CallbackFrame();x=(C.c_double*1)(2);first=(C.c_double*1)(-71);last=(C.c_double*1)(-72)
cb=frame.wrap(lambda x:(np.ones(1),np.zeros(3)),'map','arrays_to_arrays',arguments=records)
assert cb(1,x,1,first,1,last,None)==1 and isinstance(frame.error,ValueError)
assert first[0]==-71 and last[0]==-72
def work(k):
 return api.apply_single(np.array([k]),np.full((1,1),1j),lambda x,y:np.full((1,1,1),x[0]+y[0,0])).outputs['a1'][0,0,0]
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(12))),np.arange(12)+1j)
def nested(x,y):return np.full((1,1,1),work(3))
assert api.apply_single(np.ones(1),np.ones((1,1))*1j,nested).status==0
'''

del _Fixture
