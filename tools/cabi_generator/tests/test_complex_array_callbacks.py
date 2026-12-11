# SPDX-License-Identifier: MIT
"""Independent real/complex callback transport, packing and failure ownership."""
import copy
import itertools
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
from test_callback_handles import CallbackHandleTests as _OwnerFixture, SOURCE as OWNER_SOURCE
import generate


KINDS = (('r','r'),('r','c'),('c','r'),('c','c'))
CASES = tuple(itertools.product(KINDS,(1,2),(1,2)))
SIGNATURES = dict(rr='real_and_array_to_real_array',rc='real_and_array_to_complex_array',
    cr='real_and_complex_array_to_real_array',cc='real_and_complex_array_to_complex_array')


def source():
    lines=['module example_optional','use iso_c_binding,only:c_double,c_int64_t',
           'implicit none','private',*['public :: map'+''.join(k)+str(i)+str(o) for k,i,o in CASES],
           'public :: wide_empty','abstract interface']
    for kinds,ir,orr in CASES:
        name=''.join(kinds)+str(ir)+str(orr)
        lines += [f'subroutine callback{name}(scalar,x,y)','import c_double','implicit none',
                  'real(c_double),intent(in) :: scalar !! scalar input']
        for arg,rank,kind,intent in (('x',ir,kinds[0],'in'),('y',orr,kinds[1],'out')):
            category='real' if kind=='r' else 'complex'
            lines += [f"{category}(c_double),intent({intent}) :: {arg}({','.join([':']*rank)}) "
                      '!! values with unrestricted extents']
        lines += ['end subroutine']
    lines += ['end interface','contains']
    for kinds,ir,orr in CASES:
        name=''.join(kinds)+str(ir)+str(orr)
        lines += [f'recursive subroutine map{name}(scalar,x,func,y,total,status)']
        for arg,rank in (('x',ir),('y',orr)):
            for axis in range(rank):
                lines += [f'!! @dimension {arg}{axis+1} = size({arg},{axis+1})',
                          f'!! @require {arg}{axis+1} >= 0']
        lines += ['real(c_double),intent(in) :: scalar !! scalar input',
                  f'procedure(callback{name}) :: func !! caller mapping']
        for arg,rank,kind,intent in (('x',ir,kinds[0],'in'),('y',orr,kinds[1],'out')):
            category='real' if kind=='r' else 'complex'
            dims=','.join(arg+str(j+1) for j in range(rank))
            lines += [f"{category}(c_double),intent({intent}) :: {arg}({','.join([':']*rank)}) "
                      f'!! shape ({dims}); fixture values']
        lines += ['real(c_double),intent(out) :: total !! sum of real and imaginary output components',
                  'integer,intent(out) :: status !! call status']
        xs,ys=('x(size(x,1):1:-1,size(x,2):1:-1)',
               'y(size(y,1):1:-1,size(y,2):1:-1)') if ir==orr==2 else ('x','y')
        metric='sum(y)' if kinds[1]=='r' else 'sum(real(y,c_double))+sum(aimag(y))'
        lines += [f'call func(scalar,{xs},{ys})',f'total={metric}',
                  f'call func(scalar+1,{xs},{ys})',f'total=total+{metric}',
                  'status=0','end subroutine']
    lines += ['recursive subroutine wide_empty(scalar,func,total,status)',
              'real(c_double),intent(in) :: scalar !! scalar input',
              'procedure(callbackcc22) :: func !! must not receive oversized extents',
              'real(c_double),intent(out) :: total !! empty output sum',
              'integer,intent(out) :: status !! call status',
              'complex(c_double),allocatable :: wide(:,:)', 'complex(c_double) :: empty(0,1)',
              'allocate(wide(0,int(huge(0),c_int64_t)+1_c_int64_t))',
              'call func(scalar,wide,empty)','total=sum(real(empty,c_double))',
              'status=0','end subroutine','end module']
    return '\n'.join(lines)+'\n'


class ComplexArrayCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(source(),encoding='ascii')
        self.config['argument_docs']=dict(scalar='scalar input',x='input values',y='output values',
            total='component sum',status='call status',func='caller mapping',context='borrowed context',
            x1='first input extent',x2='second input extent',y1='first output extent',y2='second output extent')
        self.config['subroutines']={}
        defaults={}
        for kinds,ir,orr in CASES:
            code=''.join(kinds)
            name='map'+code+str(ir)+str(orr)
            dims=['x'+str(i+1) for i in range(ir)]+['y'+str(i+1) for i in range(orr)]
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in dims],
                shapes=dict(x=dims[:ir],y=dims[ir:]),status_argument='status',invalid_status=1,
                description='Map real/complex fixture arrays.',shape_contract=True,
                callbacks=dict(func=dict(interface='callback'+code+str(ir)+str(orr),
                    signature=SIGNATURES[code],input_rank=ir,output_rank=orr,context='context',error_status=8)))
            defaults[name]=dict(y1=2,**(dict(y2=3) if orr==2 else {}))
        self.config['subroutines']['wide_empty']=dict(symbol='example_wide_empty',dimensions=[],
            shapes={},scalar_only=True,status_argument='status',invalid_status=1,
            description='Guard oversized empty complex extents.',shape_contract=True,
            callbacks=dict(func=dict(interface='callbackcc22',signature=SIGNATURES['cc'],
                input_rank=2,output_rank=2,context='context',error_status=8)))
        self.policy['array_groups']['optional']['output_dimensions']=defaults

    def test_generation_validation_and_explicit_packing(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        text=outputs[self.root/'adapter.f90']
        self.assertIn('cg_x_pairs(1,:)=real(cg_x,kind=c_double)',text)
        self.assertIn('cg_y=cmplx(cg_y_pairs(1,:,:),cg_y_pairs(2,:,:),kind=cg_kind)',text)
        self.assertIn('stat=cg_allocation_status',text)
        self.assertIn('int(huge(0_c_int),c_size_t)/2_c_size_t',text)
        self.assertNotIn('transfer(',text)
        baseline=copy.deepcopy(self.config)
        for code in ('rc','cr','cc'):
            for key,value in (('input_rank',0),('output_rank',3),('error_status',True),
                              *[('signature',value) for value in
                                ('unknown_complex_callback',None,[],{},True)]):
                self.config=copy.deepcopy(baseline)
                self.config['subroutines']['map'+code+'11']['callbacks']['func'][key]=value
                with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=baseline
        self.config['subroutines']['mapcc11']['callbacks']['func']['signature']=SIGNATURES['cr']
        with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        self.write_clients()
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'],['-O3'])):
            folder=self.root/str(index)
            folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',lib],folder)

    def write_clients(self):
        declarations=[]
        cases=[]
        for kinds,ir,orr in CASES:
            code=''.join(kinds)+str(ir)+str(orr)
            params=['double t',*[f'int nx{i+1}' for i in range(ir)],'const double *x',
                    *[f'int ny{i+1}' for i in range(orr)],'double *y','void *context']
            nx='*'.join(f'nx{i+1}' for i in range(ir))
            ny='*'.join(f'ny{i+1}' for i in range(orr))
            wx,wy=(2 if kinds[0]=='c' else 1),(2 if kinds[1]=='c' else 1)
            declarations += [f'static int cb{code}('+','.join(params)+') {',
                f' int i,nx={nx},ny={ny};double re=0,im=0;struct context *c=(struct context *)context;',
                f' c->calls++;for(i=0;i<nx;i++){{re+=x[{wx}*i];'+('im+=x[2*i+1];' if wx==2 else '')+'}',
                ' if(c->fail){if(ny)y[0]=12345;return 17;}',
                f' for(i=0;i<ny;i++){{y[{wy}*i]=t+re+im+i;'+('y[2*i+1]=im-i;' if wy==2 else '')+'}',
                ' return 0;','}']
            dims=([3] if ir==1 else [2,3])+([2] if orr==1 else [2,3])
            call='example_map'+code+'('+','.join(map(str,dims))+f',2,x,cb{code},&c,y,&total,&status);'
            nxv,nyv=(3 if ir==1 else 6),(2 if orr==1 else 6)
            re=nxv*(nxv+1)/2
            im=nxv if wx==2 else 0
            first=2+re+im
            total=nyv*(2*first+1)+(2*nyv*im if wy==2 else nyv*(nyv-1))
            target=f'{nyv}-1-i' if ir==orr==2 else 'i'
            cases += [f' for(i=0;i<{wx*nxv};i++)x[i]=0;',
                f' for(i=0;i<{nxv};i++){{x[{wx}*i]=i+1;'+('x[2*i+1]=1;' if wx==2 else '')+'}',
                ' c.calls=0;c.fail=0;',call,f' if(status || c.calls!=2 || total!={total})return 1;',
                f' for(i=0;i<{nyv};i++){{int j={target};if(y[{wy}*i]!={first+1}+j)return 2;'+
                    (f'if(y[2*i+1]!={im}-j)return 3;' if wy==2 else '')+'}',
                ' c.calls=0;c.fail=1;for(i=0;i<12;i++)y[i]=-77;total=-88;',call,
                ' if(status!=8 || c.calls!=1 || total!=-88)return 4;',
                ' for(i=0;i<12;i++)if(y[i]!=-77)return 5;']
        (self.root/'client.c').write_text('#include "adapter.h"\n#include <stddef.h>\n'
            'struct context {int calls,fail;};\n'+'\n'.join(declarations)+
            '\nint main(void){double x[12],y[12],total;int i,status;struct context c={0,0};\n'+
            '\n'.join(cases)+'\nreturn 0;}\n',encoding='ascii')
        (self.root/'check.py').write_text(PYTHON_CLIENT,encoding='ascii')


PYTHON_CLIENT='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import CallbackFrame
api=Optional(C.CDLL(sys.argv[2]))
saved=[]
for code in ('rr','rc','cr','cc'):
 for ir in (1,2):
  for orr in (1,2):
   shape=(2,) if orr==1 else (2,3)
   x=np.arange(1,7,dtype=float).reshape((2,3),order='F') if ir==2 else np.arange(1,4,dtype=float)
   if code[0]=='c':x=x.astype(complex)+1j
   def mapping(t,y):
    assert y.flags.f_contiguous and not y.flags.writeable
    assert (y.dtype.kind=='c')==(code[0]=='c')
    saved.append(y)
    offsets=np.arange(np.prod(shape)).reshape(shape,order='F')
    values=t+y.real.sum()+y.imag.sum()+offsets
    if code[1]=='c':values=values+1j*(y.imag.sum()-offsets)
    return np.repeat(values.astype('>c16' if code[1]=='c' else '>f8'),2,axis=0)[::2]
   method=getattr(api,'map'+code+str(ir)+str(orr))
   result=method(2,x,mapping)
   offsets=np.arange(np.prod(shape)).reshape(shape,order='F')
   expected=3+x.real.sum()+x.imag.sum()+offsets
   if code[1]=='c':expected=expected+1j*(x.imag.sum()-offsets)
   if ir==orr==2:expected=expected[::-1,::-1]
   assert result.status==0
   np.testing.assert_array_equal(result.outputs['y'],expected)
   assert result.outputs['total']==2*(expected.real.sum()+expected.imag.sum())-expected.size
   np.testing.assert_array_equal(saved[-1],x[::-1,::-1] if ir==orr==2 else x)
   out={'y':np.full(shape,-71.,dtype=complex if code[1]=='c' else float,order='F')}
   error=KeyboardInterrupt('complex callback')
   def broken(t,y):raise error
   try:method(2,x,broken,out=out)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('lost exception')
   np.testing.assert_array_equal(out['y'],-71.)
   for bad in (lambda t,y:1,lambda t,y:np.zeros((9,)),lambda t,y:np.full(shape,'bad')):
    try:method(2,x,bad)
    except TypeError:pass
    else:raise AssertionError('invalid return accepted')
   if code[1]=='r':
    try:method(2,x,lambda t,y:np.full(shape,1j))
    except TypeError:pass
    else:raise AssertionError('complex to real narrowing accepted')
   empty=np.empty((0,3) if ir==2 else (0,),dtype=x.dtype)
   dims={'y1':0,'y2':3} if orr==2 else {'y1':0}
   r=method(2,empty,lambda t,y:np.empty((0,3) if orr==2 else (0,)),**dims)
   assert r.status==0 and r.outputs['y'].size==0 and r.outputs['total']==0

def nested(t,y):
 r=api.mapcc22(t,np.ones((2,3))*1j,lambda s,x:np.full((2,3),s+x.sum()))
 return np.full(2,r.outputs['y'].sum())
assert api.mapcc11(2,[1+2j],nested).status==0
def work(k):
 return api.mapcc12(k,[1+2j],lambda t,y:np.full((2,3),t+y.sum())).outputs['y'][0,0]
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(12))),np.arange(12)+2+2j)
calls=[]
r=api.wide_empty(2,lambda t,x:calls.append(x) or x)
assert r.status==8 and not calls
# Assign components independently, including non-finite values and signed zeros.
values=np.empty(2,dtype=complex)
for re,im in ((np.inf,-np.inf),(np.nan,np.nan)):
 values.real=[re,-0.];values.imag=[im,-0.]
 with np.errstate(invalid='ignore'):
  result=api.mapcc11(0,values,lambda t,x:x.copy())
 np.testing.assert_array_equal(result.outputs['y'].real,values.real)
 np.testing.assert_array_equal(result.outputs['y'].imag,values.imag)
 assert np.signbit(result.outputs['y'].real[1]) and np.signbit(result.outputs['y'].imag[1])
calls=[]
element=C.c_double(0)
pointer=C.pointer(element)
null=C.POINTER(C.c_double)()
for nx,ny,x,y in ((2**30,0,pointer,null),(0,2**30,null,pointer),
                  (-1,0,null,null),(1,0,null,null),(0,1,null,null)):
 frame=CallbackFrame()
 callback=frame.wrap(lambda t,x:calls.append(x),'guard','real_and_complex_array_to_complex_array',
                     input_rank=1,output_rank=1)
 assert callback(0,nx,x,ny,y,None)==1 and isinstance(frame.error,ValueError)
 first=frame.error
 assert callback(0,0,null,0,null,None)==1 and frame.error is first
assert not calls
frame=CallbackFrame()
callback=frame.wrap(lambda t,x:calls.append(x),'guard','real_and_complex_array_to_complex_array',
                    input_rank=2,output_rank=2)
assert callback(0,2**30,2**30,pointer,0,0,null,None)==1
assert isinstance(frame.error,ValueError) and not calls
'''

class ComplexCallbackOwnerTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    setup_owner=_OwnerFixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_owner()
        text=OWNER_SOURCE
        for start,end in ((' subroutine array_mapping',' end subroutine'),
                          ('recursive subroutine make_array','end subroutine')):
            first=text.index(start)
            last=text.index(end,first)+len(end)
            block=text[first:last]
            for entity in ('state(:)','values(:)','seed(:)','values(size(seed))'):
                block=block.replace('real(c_double),intent(in) :: '+entity,
                                    'complex(c_double),intent(in) :: '+entity)
                block=block.replace('real(c_double),intent(out) :: '+entity,
                                    'complex(c_double),intent(out) :: '+entity)
                block=block.replace('real(c_double) :: '+entity,'complex(c_double) :: '+entity)
            block=block.replace('value=sum(values)','value=sum(real(values,c_double))+sum(aimag(values))')
            text=text[:first]+block+text[last:]
        self.source.write_text(text,encoding='ascii')
        self.config['subroutines']['make_array']['callbacks']['func']['signature']=SIGNATURES['cc']

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_complex_callback_owned_result_cleanup(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        client=self.root/'owner.c'
        client.write_text('''#include "adapter.h"
#include <stddef.h>
static int map(double t,int nx,const double *x,int ny,double *y,void *context){
 int i;if(nx!=ny)return 1;
 if(context){if(ny)y[0]=12345;return 17;}
 for(i=0;i<ny;i++){y[2*i]=t+x[2*i];y[2*i+1]=x[2*i+1];}return 0;
}
int main(void){
 double seed[4]={1,2,3,4},value;int count,status;
 void *first=NULL,*second=NULL,*old_first,*old_second;
 example_make_array(2,2,seed,map,NULL,&value,&first,&second,&status);
 if(status || value!=14 || !first || !second || first==second)return 1;
 old_first=first;old_second=second;value=-77;
 example_make_array(2,2,seed,map,&count,&value,&first,&second,&status);
 if(status!=8 || value!=-77 || first!=old_first || second!=old_second)return 2;
 example_live_count(&count,&status);if(status || count!=2)return 3;
 example_release(&first,&status);example_release(&second,&status);
 example_live_count(&count,&status);return status || count;
}
''',encoding='ascii')
        script=self.root/'owner.py'
        script.write_text('''import ctypes as C,gc,sys
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def live():return api.live_count().outputs['count']
error=KeyboardInterrupt('owned complex callback')
def broken(t,x):raise error
for _ in range(20):
 r=api.make_array(2,[1+2j,3+4j],lambda t,x:t+x)
 assert r.status==0 and r.outputs['value']==14 and live()==2
 r.outputs['first'].close();r.outputs['second'].close();assert live()==0
 try:api.make_array(2,[1+2j,3+4j],broken)
 except KeyboardInterrupt as caught:assert caught is error
 else:raise AssertionError('lost complex constructor error')
 assert live()==0
try:api.make_array(2,[1+2j,3+4j],lambda t,x:[1j])
except TypeError:pass
else:raise AssertionError('wrong shape accepted')
assert live()==0
r=api.make_array(2,[1+2j,3+4j],lambda t,x:x);assert live()==2
del r;gc.collect();assert live()==0
''',encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(index)
            folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture, _OwnerFixture
