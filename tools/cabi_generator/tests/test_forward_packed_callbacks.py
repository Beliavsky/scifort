# SPDX-License-Identifier: MIT
"""Mixed scalar metadata and independent runtime arrays share the existing C protocol."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import forward_packed_callbacks
import generate

CASES=(('r','r'),('r','c'),('c','r'),('c','c'),('i','r'),('restricted','r'))


def category(code):return 'integer' if code=='i' else 'complex' if code=='c' else 'real'


def typename(code):return 'integer' if code=='i' else category(code)+'(c_double)'


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private']
    lines+=['public::apply_'+a+b for a,b in CASES]
    lines+=['abstract interface']
    for a,b in CASES:
        lines+=['subroutine map_'+a+b+'(x,axis,y,mode,fill,status)',
            'import c_double','implicit none',typename(a)+',intent(in)::x(..)',
            'integer,intent(in)::axis',typename(b)+',intent(out)::y(..)',
            'character(len=*),intent(in)::mode',typename(a)+',intent(in)::fill',
            'integer,intent(out)::status','end subroutine']
    lines+=['end interface','contains']
    for a,b in CASES:
        lines+=['recursive subroutine apply_'+a+b+'(x,y,func,scenario,status)',
            typename(a)+',intent(in)::x(..)',typename(b)+',intent(out)::y(..)',
            'procedure(map_'+a+b+')::func','integer,intent(in)::scenario','integer,intent(out)::status',
            typename(a)+'::fill','character(len=16)::mode','integer::axis',
            'fill='+('cmplx(.5_c_double,.25_c_double,c_double)' if a=='c' else '1' if a=='i' else '.5_c_double')]
        for phase,mode in ((2,'reflect'),(3,'wrap')):
            lines+=['axis='+str(phase),"mode='"+mode+"'"]
            if phase==2:lines+=["if(scenario==1)mode='unknown'"]
            else:lines+=['fill=-fill']
            lines+=['if(scenario==3)then','select rank(x)','rank(1)',
                'call func(x(size(x):1:-1),axis,y,trim(mode),fill,status)','rank default',
                'call func(x,axis,y,trim(mode),fill,status)','end select',
                'else if(scenario==4)then','select rank(y)','rank(1)',
                'call func(x,axis,y(size(y):1:-1),trim(mode),fill,status)','rank default',
                'call func(x,axis,y,trim(mode),fill,status)','end select','else',
                'call func(x,axis,y,trim(mode),fill,status)','end if']
            if phase==2:lines+=['if(status/=0.and.scenario/=2)return']
        lines+=['end subroutine']
    return '\n'.join(lines+['end module',''])


class PackedCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']={}
        self.config['omit_internal_implementations']=[]
        self.policy['array_groups']['optional']['output_dimensions']={}
        for a,b in CASES:
            name='apply_'+a+b
            records=[dict(category=category(a),rank='runtime',intent='in'),
                dict(category='integer',rank=0,intent='in'),
                dict(category=category(b),rank='runtime',intent='out'),
                dict(category='character',rank=0,intent='in',choices={'reflect':-2,'wrap':5}),
                dict(category=category(a),rank=0,intent='in')]
            rule=dict(mode='packed_array_subroutine',source='native.f90',module='original',
                interface='map_'+a+b,arguments=records,status_argument='status',lifetime='call',
                minimum_rank=1 if a=='restricted' else 0,maximum_rank=1 if a=='restricted' else 15)
            shapes=dict(x_shape=['rx'],y_shape=['ry'],x=['nx'],y=['ny'])
            docs={n:'reviewed packed input, output or native extents' for n in shapes}
            docs.update(func='synchronous packed callback',scenario='native calling pattern',status='completion')
            maximum=1 if a=='restricted' else 15
            entry=dict(name=name,target=name,description='Forward a mixed runtime-array callback.',
                shapes=shapes,argument_docs=docs,callback_adapters=dict(func=rule),
                rank_dispatch=dict(arrays=dict(x='x_shape',y='y_shape'),minimum_rank=0,maximum_rank=maximum,
                    independent_arrays=dict(y=dict(minimum_rank=0,maximum_rank=maximum))))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=n,minimum=0) for n in ('rx','ry','nx','ny')],shapes=shapes,
                status_argument='status',invalid_status=9,recursive_adapter=True,shape_contract=True,
                description=entry['description'],argument_docs=dict(docs,context='borrowed caller context'),
                native_array_attributes={n:['contiguous','target'] for n in ('x','y')},
                callbacks=dict(func=dict(interface=forward_packed_callbacks.interface_name(records),
                    signature='arrays_to_arrays',context='context',error_status=8,
                    arguments=forward_packed_callbacks.layout(records),native_status_argument='status')))
            self.config['omit_internal_implementations'].append(name)
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(ny=0)
        self.config['argument_docs']={n:'buffer extent or native rank-vector length' for n in ('rx','ry','nx','ny')}

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t)
        return outputs

    def test_review_reproducibility_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        original=copy.deepcopy(self.bridge)
        for changes in (dict(minimum_rank=True),dict(maximum_rank=16),dict(status_argument='missing'),
                        dict(lifetime='retained'),dict(interface='missing'),dict(arguments=[])):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['callback_adapters']['func'].update(changes)
            with self.assertRaises(ValueError):self.emit()
        for position,changes in ((0,dict(rank=1)),(2,dict(category='integer')),
                (1,dict(intent='out')),(3,dict(choices={'a':1,'b':1})),
                (3,dict(choices={'a\n':0})),(1,dict(rank=False))):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['callback_adapters']['func']['arguments'][position].update(changes)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        for before,after in (('::x(..)','::x(:)'),('integer,intent(in)::axis','integer,intent(out)::axis'),
                ('character(len=*),intent(in)::mode','character(len=8),intent(in)::mode'),
                ('integer,intent(out)::status','integer,intent(out),optional::status'),
                ('procedure(map_rr)::func','procedure(map_rr),optional::func')):
            self.native.write_text(provider().replace(before,after))
            with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        calls=[];functions=[]
        for a,b in CASES[:4]:
            code=a+b;symbol='example_apply_'+code
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
            vals=dict(rx='1',ry='2',nx='3',ny='2',x_shape='xs',y_shape='ys',x='x_'+a,y='y',
                func='map_'+code,scenario='0',context='&ctx',status='&status')
            call=symbol+'('+','.join(vals[n] for n in params)+');'
            zr='21.5' if a=='r' or b=='c' else '35.25'
            zi='13.75' if a=='c' else '0'
            calls+=['ctx.calls=0;ctx.fail=0;',call,
                'if(status || ctx.calls!=2 || fabs(y[0]-'+zr+')>1e-12)return 1;',
                ('if(fabs(y[1]-'+zi+')>1e-12 || fabs(y[2]-('+zr+'+1))>1e-12)return 2;'
                 if b=='c' else 'if(fabs(y[1]-('+zr+'+1))>1e-12)return 2;'),
                'ctx.calls=0;ctx.fail=1;for(int i=0;i<4;i++)y[i]=73;',
                symbol+'('+','.join('2' if n=='scenario' else vals[n] for n in params)+');',
                'if(status!=8 || ctx.calls!=1)return 3;',
                'for(int i=0;i<4;i++)if(y[i]!=73)return 4;',
                'ctx.calls=0;ctx.fail=0;',
                symbol+'('+','.join('1' if n=='scenario' else vals[n] for n in params)+');',
                'if(status!=9 || ctx.calls!=0)return 5;']
            functions+=['static int map_'+code+'(int nsx,const int *sx,int nx,const double *x,',
                'int na,const int *axis,int nsy,const int *sy,int ny,double *y,',
                'int nm,const int *mode,int nf,const double *fill,void *context){',
                'struct Context *ctx=(struct Context *)context;ctx->calls++;',
                'if(ctx->fail){y[0]=777;return 19;}',
                'if(nsx!=1 || sx[0]!=3 || nx!=3 || na!=1 || nsy!=2 || sy[0]!=1 || sy[1]!=2 || ny!=2 || nm!=1 || nf!=1)return 20;',
                'double zr=axis[0]+mode[0]+fill[0],zi='+('fill[1]' if a=='c' else '0')+';',
                'for(int i=0;i<nx;i++){zr+=(i+1)*x['+('2*i' if a=='c' else 'i')+'];'+
                    ('zi+=(i+1)*x[2*i+1];' if a=='c' else '')+'}',
                ('for(int i=0;i<ny;i++){y[2*i]=zr+i;y[2*i+1]=zi;}' if b=='c' else
                 'for(int i=0;i<ny;i++)y[i]=zr+zi+i;'), 'return 0;}']
        (self.root/'client.c').write_text('#include "adapter.h"\n#include <math.h>\n'
            'struct Context{int calls,fail;};\n'+'\n'.join(functions)+
            '\nint main(void){int status,xs[1]={3},ys[2]={1,2};struct Context ctx={0,0};'
            'double x_r[3]={1,2,3},x_c[6]={1,1,2,2,3,3},y[4];\n'+'\n'.join(calls)+'\nreturn 0;}\n')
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


PYTHON='''import ctypes as C,itertools,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
if os.name=='nt':_dll=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def shape(rank,empty=False):
 s=np.ones(rank,np.intc)
 if rank:s[0]=0 if empty else 2
 return s
def callback(a,b):
 def f(xs,x,axis,ys,mode,fill):
  for v in (xs,x,axis,ys,mode,fill):assert not v.flags.writeable
  assert x.dtype.kind==('i' if a=='i' else 'c' if a=='c' else 'f')
  assert xs.size<=15 and ys.size<=15
  assert x.size==np.prod(xs) and axis.shape==mode.shape==fill.shape==(1,)
  assert mode[0] in (-2,5)
  value=np.dot(np.arange(1,x.size+1),x)+axis[0]+mode[0]+fill[0]
  if b=='r':value=value.real+value.imag
  return value+np.arange(int(np.prod(ys)))
 return f
for a,b in [*itertools.product('rc',repeat=2),('i','r')]:
 f=getattr(api,'apply_'+a+b);cb=callback(a,b)
 for rx,ry in itertools.product(range(16),repeat=2):
  for empty in (False,True) if rx and ry else (False,):
   xs,ys=shape(rx,empty),shape(ry,empty)
   x=np.arange(int(np.prod(xs)),dtype=np.intc if a=='i' else float)+1
   if a=='c':x=x+1j*x
   n=int(np.prod(ys));r=f(xs,ys,x,cb,0,ny=n)
   assert r.status==0
   fill=-.5-.25j if a=='c' else -1 if a=='i' else -.5
   v=np.dot(np.arange(1,x.size+1),x)+8+fill
   if b=='r':v=v.real+v.imag
   np.testing.assert_allclose(r.outputs['y'],v+np.arange(n))
 for scenario in (3,4):
  x=np.array([1,2,3],dtype=np.intc if a=='i' else float)
  if a=='c':x=x+1j*x
  r=f([3],[3],x,cb,scenario,ny=3)
  xx=x[::-1] if scenario==3 else x
  v=np.dot([1,2,3],xx)+8+(-.5-.25j if a=='c' else -1 if a=='i' else -.5)
  if b=='r':v=v.real+v.imag
  expected=v+np.arange(3)
  if scenario==4:expected=expected[::-1]
  np.testing.assert_allclose(r.outputs['y'],expected)
marker=RuntimeError('original callback failure')
def failed(*args):raise marker
out=np.full(2,19.+7j)
try:api.apply_cc([3],[2],[1j,2j,3j],failed,2,ny=2,out={'y':out})
except RuntimeError as error:assert error is marker
else:raise AssertionError('lost callback exception')
np.testing.assert_array_equal(out,19.+7j)
for cb in (lambda *args:1.,lambda *args:np.ones(7)):
 try:api.apply_cc([3],[2],[1j,2j,3j],cb,0,ny=2,out={'y':out})
 except ValueError:pass
 else:raise AssertionError('accepted wrong callback result shape')
 np.testing.assert_array_equal(out,19.+7j)
for rx,ry in itertools.product((0,1),repeat=2):
 r=api.apply_restrictedr(shape(rx),shape(ry),np.ones(int(np.prod(shape(rx)))),callback('r','r'),0,ny=int(np.prod(shape(ry))))
 assert r.status==(0 if rx==ry==1 else 9)
def nested(xs,x,axis,ys,mode,fill):
 return api.apply_cc(xs,ys,x,callback('c','c'),0,ny=int(np.prod(ys))).outputs['y']
np.testing.assert_allclose(api.apply_cc([2],[2],[1j,2j],nested,0,ny=2).outputs['y'],[7.5+4.75j,8.5+4.75j])
with ThreadPoolExecutor(max_workers=4) as pool:
 for i,r in enumerate(pool.map(lambda i:api.apply_cc([2],[2],[i+1j,2j],callback('c','c'),0,ny=2),range(24))):
  assert r.status==0
  np.testing.assert_allclose(r.outputs['y'],[i+7.5+4.75j,i+8.5+4.75j])
'''

del _Fixture

if __name__=='__main__':unittest.main()
