# SPDX-License-Identifier: MIT
"""Project-independent scalar/array callback ranks, layouts and failure staging."""
import copy
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate


PAIRS = ((1,1),(1,2),(2,1),(2,2))


def source():
    lines = ['module example_optional', 'use iso_c_binding,only:c_double,c_int64_t',
             'implicit none', 'private', 'public :: wide_empty,'+','.join(f'map{i}{o}' for i,o in PAIRS),
             'abstract interface']
    for ir,orr in PAIRS:
        lines += [f'subroutine callback{ir}{orr}(scalar,x,y)', 'import c_double', 'implicit none',
                  'real(c_double),intent(in) :: scalar !! scalar input',
                  f"real(c_double),intent(in) :: x({','.join([':']*ir)}) !! unrestricted input extents",
                  f"real(c_double),intent(out) :: y({','.join([':']*orr)}) !! unrestricted output extents",
                  'end subroutine']
    lines += ['end interface', 'contains']
    for ir,orr in PAIRS:
        lines += [f'recursive subroutine map{ir}{orr}(scalar,x,func,y,total,status)']
        for array,rank in (('x',ir),('y',orr)):
            for axis in range(rank):
                lines += [f'!! @dimension {array}{axis+1} = size({array},{axis+1})',
                          f'!! @require {array}{axis+1} >= 0']
        calls = (['call func(scalar,x(size(x,1):1:-1,size(x,2):1:-1), &',
                  '    y(size(y,1):1:-1,size(y,2):1:-1))',
                  'total=sum(y)',
                  'call func(scalar+1,x(size(x,1):1:-1,size(x,2):1:-1), &',
                  '    y(size(y,1):1:-1,size(y,2):1:-1))'] if (ir,orr)==(2,2) else
                 ['call func(scalar,x,y)', 'total=sum(y)', 'call func(scalar+1,x,y)'])
        lines += ['real(c_double),intent(in) :: scalar !! scalar input',
                  f"real(c_double),intent(in) :: x({','.join([':']*ir)}) "
                  f"!! shape ({','.join('x'+str(j+1) for j in range(ir))}); input values",
                  f'procedure(callback{ir}{orr}) :: func !! caller mapping',
                  f"real(c_double),intent(out) :: y({','.join([':']*orr)}) "
                  f"!! shape ({','.join('y'+str(j+1) for j in range(orr))}); mapped values",
                  'real(c_double),intent(out) :: total !! sum across two callback outputs',
                  'integer,intent(out) :: status !! call status', *calls,
                  'total=total+sum(y)', 'status=0', 'end subroutine']
    lines += ['recursive subroutine wide_empty(scalar,func,total,status)',
              'real(c_double),intent(in) :: scalar !! scalar input',
              'procedure(callback22) :: func !! must not be called with oversized extents',
              'real(c_double),intent(out) :: total !! empty output sum',
              'integer,intent(out) :: status !! call status',
              'real(c_double),allocatable :: wide(:,:)', 'real(c_double) :: empty(0,1)',
              'allocate(wide(0,int(huge(0),c_int64_t)+1_c_int64_t))',
              'call func(scalar,wide,empty)', 'total=sum(empty)', 'status=0', 'end subroutine']
    return '\n'.join(lines+['end module'])+'\n'


class ScalarArrayCallbackTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(source(),encoding='ascii')
        self.config['argument_docs'] = dict(scalar='scalar input',x='input values',y='mapped values',
            func='caller mapping',context='borrowed context',total='sum',status='call status',
            x1='first input extent',x2='second input extent',y1='first output extent',y2='second output extent')
        self.config['subroutines'] = {}
        defaults = {}
        for ir,orr in PAIRS:
            name = f'map{ir}{orr}'
            dims = ['x'+str(j+1) for j in range(ir)]+['y'+str(j+1) for j in range(orr)]
            self.config['subroutines'][name] = dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in dims],
                shapes=dict(x=dims[:ir],y=dims[ir:]),status_argument='status',invalid_status=1,
                description='Evaluate scalar/array callbacks.',shape_contract=True,
                callbacks=dict(func=dict(interface=f'callback{ir}{orr}',
                    signature='real_and_array_to_real_array',input_rank=ir,output_rank=orr,
                    context='context',error_status=8)))
            defaults[name] = dict(y1=2,**(dict(y2=3) if orr==2 else {}))
        self.policy['array_groups']['optional']['output_dimensions'] = defaults
        self.config['subroutines']['wide_empty'] = dict(symbol='example_wide_empty',
            dimensions=[],shapes={},scalar_only=True,status_argument='status',invalid_status=1,
            description='Guard an oversized extent of a genuinely empty native array.',shape_contract=True,
            callbacks=dict(func=dict(interface='callback22',signature='real_and_array_to_real_array',
                input_rank=2,output_rank=2,context='context',error_status=8)))

    def test_metadata_and_rank_rejections(self):
        outputs = generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        text = outputs[self.root/'adapter.f90']
        for rank in (1,2):
            for axis in range(rank):
                self.assertIn(f'size(cg_x,dim={axis+1},kind=c_size_t)',text)
                self.assertIn(f'size(cg_y,dim={axis+1},kind=c_size_t)',text)
        baseline = copy.deepcopy(self.config)
        for key in ('input_rank','output_rank'):
            for value in (0,3,True,1.,'1',None):
                self.config = copy.deepcopy(baseline)
                self.config['subroutines']['map11']['callbacks']['func'][key] = value
                with self.assertRaises(ValueError):
                    generate.generate(self.config,self.root)
        for value in (0,-1,True,2**31):
            self.config = copy.deepcopy(baseline)
            self.config['subroutines']['map11']['callbacks']['func']['error_status'] = value
            with self.assertRaises(ValueError):
                generate.generate(self.config,self.root)
        self.config = baseline
        for text in (source().replace('subroutine callback11','pure subroutine callback11',1),
                     source().replace('intent(in) :: x(:)','intent(inout) :: x(:)',1),
                     source().replace('intent(out) :: y(:)','intent(out) :: y(:,:)',1),
                     source().replace('intent(in) :: scalar','intent(in) :: scalar(:)',1),
                     source().replace('intent(in) :: x(:)','intent(in) :: x(*)',1)):
            self.source.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):
                generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        client = self.root/'client.c'
        declarations = []
        cases = []
        for ir,orr in PAIRS:
            ins = [f'int nx{i+1}' for i in range(ir)]
            outs = [f'int ny{i+1}' for i in range(orr)]
            params = ','.join(['double scalar',*ins,'const double *x',*outs,'double *y','void *context'])
            nx = '*'.join(f'nx{i+1}' for i in range(ir))
            ny = '*'.join(f'ny{i+1}' for i in range(orr))
            declarations += [f'static int callback{ir}{orr}({params}) {{',
                f' struct context *c=(struct context *)context;int i,nx={nx},ny={ny};double s=scalar;',
                ' c->calls++;for(i=0;i<nx;i++)s+=x[i];',
                ' if(c->fail){if(ny)y[0]=12345;return 17;}',
                ' for(i=0;i<ny;i++)y[i]=s+i;', ' return 0;', '}']
            dims = ([3] if ir==1 else [2,3])+([2] if orr==1 else [2,3])
            call = f'example_map{ir}{orr}('+','.join(str(x) for x in dims)
            call += f',2,x,callback{ir}{orr},&c,y,&total,&status);'
            nx_value,ny_value = (3 if ir==1 else 6),(2 if orr==1 else 6)
            first = 2+sum(range(1,nx_value+1))
            expected = ny_value*(2*first+1)+ny_value*(ny_value-1)
            index = f'{ny_value}-1-i' if (ir,orr)==(2,2) else 'i'
            cases += [' c.calls=0;c.fail=0;', ' '+call,
                f' if(status || c.calls!=2 || total!={expected})return 1;',
                f' for(i=0;i<{ny_value};i++)if(y[i]!={first+1}+({index}))return 2;',
                ' c.calls=0;c.fail=1;for(i=0;i<6;i++)y[i]=-77;total=-88;', ' '+call,
                ' if(status!=8 || c.calls!=1 || total!=-88)return 3;',
                ' for(i=0;i<6;i++)if(y[i]!=-77)return 4;']
        client.write_text('#include "adapter.h"\nstruct context {int calls,fail;};\n'+
            '\n'.join(declarations)+'\nint main(void){\nstruct context c={0,0};\n'
            'double x[6]={1,2,3,4,5,6},y[6],total;int status,i;\n'+
            '\n'.join(cases)+'\nc.calls=0;c.fail=0;total=-88;\n'
            'example_wide_empty(2,callback22,&c,&total,&status);\n'
            'if(status!=8 || c.calls || total!=-88)return 5;\nreturn 0;\n}\n',encoding='ascii')
        script = self.root/'check.py'
        script.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
saved=[]
for ir,orr in ((1,1),(1,2),(2,1),(2,2)):
 shape=(2,) if orr==1 else (2,3)
 x=np.arange(1,7,dtype=float).reshape((2,3),order='F') if ir==2 else np.arange(1,4,dtype=float)
 def mapping(t,y):
  assert type(t) is float and y.flags.f_contiguous and not y.flags.writeable
  saved.append(y)
  # Return a non-contiguous, non-native-endian result to check output conversion.
  values=t+y.sum()+np.arange(np.prod(shape)).reshape(shape,order='F')
  return np.repeat(values.astype('>f8'),2,axis=0)[::2]
 result=getattr(api,f'map{ir}{orr}')(2,x,mapping)
 assert result.status==0
 expected=3+x.sum()+np.arange(np.prod(shape)).reshape(shape,order='F')
 if (ir,orr)==(2,2):expected=expected[::-1,::-1]
 np.testing.assert_array_equal(result.outputs['y'],expected)
 assert result.outputs['total']==2*expected.sum()-expected.size
 np.testing.assert_array_equal(saved[-1],x[::-1,::-1] if (ir,orr)==(2,2) else x)
 out={'y':np.full(shape,-71.,order='F')}
 error=KeyboardInterrupt('array callback')
 def broken(t,y):raise error
 try:getattr(api,f'map{ir}{orr}')(2,x,broken,out=out)
 except KeyboardInterrupt as caught:assert caught is error
 else:raise AssertionError('lost exception')
 np.testing.assert_array_equal(out['y'],-71.)
 for bad in (lambda t,y:1,lambda t,y:np.zeros((9,)),lambda t,y:np.full(shape,1j),
             lambda t,y:np.full(shape,'bad')):
  try:getattr(api,f'map{ir}{orr}')(2,x,bad)
  except TypeError:pass
  else:raise AssertionError('invalid result accepted')
 empty=np.empty((0,3)) if ir==2 else np.empty(0)
 dims={'y1':0,'y2':3} if orr==2 else {'y1':0}
 emptyshape=(0,3) if orr==2 else (0,)
 r=getattr(api,f'map{ir}{orr}')(2,empty,lambda t,y:np.empty(emptyshape),**dims)
 assert r.status==0 and r.outputs['y'].shape==emptyshape and r.outputs['total']==0
def nested(t,y):
 result=api.map22(t,np.ones((2,3)),lambda s,x:np.full((2,3),s+x.sum()))
 return np.full(2,result.outputs['y'].sum())
assert api.map11(2,[1],nested).status==0
def work(k):
 return api.map12(k,[1,2],lambda t,y:np.full((2,3),t+y.sum())).outputs['y'][0,0]
with ThreadPoolExecutor(max_workers=4) as pool:
 np.testing.assert_array_equal(list(pool.map(work,range(12))),np.arange(12)+4)
calls=[]
r=api.wide_empty(2,lambda t,x:calls.append(x) or x)
assert r.status==8 and not calls
''',encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder = self.root/str(index)
            folder.mkdir()
            lib = folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder)
                    run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
