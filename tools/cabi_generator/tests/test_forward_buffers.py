# SPDX-License-Identifier: MIT
"""Reviewed initialized, allocated and rank-offset forwarding protocols."""
import copy,os,re,shutil,sys,unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double,c_loc,c_f_pointer',
        'implicit none','private','public :: evaluate','interface evaluate',
        'module procedure evaluate_real,evaluate_complex','end interface','abstract interface']
    for cat in ('real','complex'):
        lines+=['subroutine transform_'+cat+'(a)','import c_double',
            cat+'(c_double),intent(inout)::a(:) !! mutable values','end subroutine']
    lines+=['end interface','contains']
    for cat in ('real','complex'):
        lines+=['recursive subroutine evaluate_'+cat+'(x,y,grid,func,status)',
            cat+'(c_double),contiguous,target,intent(in)::x(..) !! arbitrary-rank input',
            cat+'(c_double),contiguous,target,intent(inout)::y(..) !! input rank plus one',
            'real(c_double),allocatable,optional,intent(out)::grid(:) !! two labels',
            'procedure(transform_'+cat+'),optional::func !! synchronous transform',
            'integer,optional,intent(out)::status !! call status',
            cat+'(c_double),pointer::xp(:),yp(:)',cat+'(c_double),allocatable::a(:)',
            'integer::n','if(present(status))status=1',
            'if(rank(y)/=rank(x)+1.or.size(y)/=2*size(x))return',
            'if(present(grid))grid=[1.0_c_double,2.0_c_double]',
            'if(present(status))status=0','n=size(x)','if(n==0)return',
            'call c_f_pointer(c_loc(x),xp,[n])','call c_f_pointer(c_loc(y),yp,[2*n])',
            'a=xp','if(present(func))call func(a)',
            'yp(:n)=a+yp(:n)','yp(n+1:)=2*a+yp(n+1:)','end subroutine']
    return '\n'.join(lines+['end module',''])


class ForwardBufferTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']={n:'extent' for n in ('r','s','nx','ny','nf')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        for cat in ('real','complex'):
            name='dispatch_'+cat
            shapes=dict(x_shape=['r'],y_shape=['s'],x=['nx'],y=['ny'],grid=['nf'])
            docs=dict(x_shape='input dimensions',y_shape='output dimensions',x='input',
                y='zero-initialized native inout result',grid='labels',func='paired transform',status='call status')
            self.bridge['entries'].append(dict(name=name,target='evaluate',specific='evaluate_'+cat,
                description='Dispatch initialized outputs and allocated coordinate results.',
                shapes=shapes,argument_docs=docs,allocatable_outputs=['grid'],
                initialize_inout=dict(y='this entry selects zero as the native initial buffer'),
                rank_dispatch=dict(arrays=dict(x='x_shape',y='y_shape'),minimum_rank=1,maximum_rank=14,
                    rank_offsets=dict(y=1)),callback_adapters=dict(func=dict(source='native.f90',
                        module='original',interface='transform_'+cat,category=cat,rank=1,lifetime='call'))))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=n,minimum=0) for n in ('r','s','nx','ny','nf')],shapes=shapes,
                status_argument='status',invalid_status=9,description='Dispatch native shapes.',
                shape_contract=True,recursive_adapter=True,allocatable_outputs=['grid'],output_error_status=7,
                native_array_attributes=dict(x=['contiguous','target'],y=['contiguous','target']),
                callbacks=dict(func=dict(interface='fb_pair_'+cat+'_1',signature='arrays_to_arrays',
                    context='context',error_status=8,arguments=[dict(category=cat,rank=1,intent=i) for i in ('in','out')])),
                nullable_callbacks=['func'],argument_docs=dict(docs,context='borrowed context'))
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(ny=0,nf=0)
        self.emit()

    def emit(self):
        result=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in result.items():path.write_text(text,encoding='ascii')
        return result

    def test_contract_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        for changes in (dict(allocatable_outputs=[]),dict(allocatable_outputs=[{}]),dict(allocatable_outputs=[True]),
                        dict(allocatable_outputs=['x']),dict(allocatable_outputs=['unknown']),
                        dict(initialize_inout={}),dict(initialize_inout=dict(x='invalid input')),
                        dict(initialize_inout=dict(y='bad\nreason'))):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0].update(changes)
            with self.assertRaises(ValueError):self.emit()
        for offsets in ({},{'y':True},{'y':2},{'x':-2},{'unknown':1}):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['rank_dispatch']['rank_offsets']=offsets
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit();generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        lines=['#include "adapter.h"',
            'static int triple(int n,const double*x,int m,double*y,void*p){',
            'int width=*(int*)p;if(n!=m)return 1;',
            'for(int i=0;i<n*width;i++){y[i]=3*x[i];}return 0;}',
            'static int fail(int n,const double*x,int m,double*y,void*p){',
            '(void)n;(void)x;(void)m;(void)y;(void)p;return 1;}',
            'int main(void){int a[15],b[15],status,width=1;',
            'double x[4]={1,.25,2,-.5},y[8],grid[2];',
            'for(int rank=1;rank<=14;rank++){int sr=rank+1;',
            'for(int i=0;i<15;i++){a[i]=1;b[i]=1;}a[0]=2;b[0]=2;b[rank]=2;']
        header=(self.root/'adapter.h').read_text()
        for cat,width in (('real',1),('complex',2)):
            symbol='example_dispatch_'+cat
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',header).group(1)
            names=re.findall(r'\barg_(\w+)\b',parameters)
            mapping=dict(r='rank',s='sr',nx='2',ny='4',nf='2',x_shape='a',y_shape='b',
                         x='x',y='y',grid='grid',func='NULL',context='&width',status='&status')
            def call():return symbol+'('+','.join(mapping[n] for n in names)+');'
            lines+=['width='+str(width)+';',call(),'if(status)return 1;',
                'for(int i=0;i<2*width;i++){if(y[i]!=x[i]||y[i+2*width]!=2*x[i])return 2;}',
                'if(grid[0]!=1||grid[1]!=2)return 3;']
            mapping['func']='triple'
            lines+=[call(),'if(status)return 4;',
                'for(int i=0;i<2*width;i++){if(y[i]!=3*x[i]||y[i+2*width]!=6*x[i])return 5;}']
            mapping['func']='fail'
            lines+=['y[0]=-71;grid[0]=-72;',call(),
                    'if(status!=8||y[0]!=-71||grid[0]!=-72)return 6;']
        lines+=['}return 0;}']
        (self.root/'client.c').write_text('\n'.join(lines)+'\n',encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                     self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_negative_base_rank_offset(self):
        for entry in self.bridge['entries']:
            entry['rank_dispatch'].update(minimum_rank=2,maximum_rank=15,
                                          rank_offsets=dict(x=-1,y=0))
        self.emit()
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_typed_prefix_results(self):
        source=self.native.read_text()
        specs=(('real(c_double)','real','sum(x)'),('complex(c_double)','complex','cmplx(sum(x),-sum(x),c_double)'),
               ('integer','integer','int(sum(x))'),('logical','logical','all(x>0)'))
        names=['typed_'+name for _,name,_ in specs]
        source=source.replace('public :: evaluate','public :: evaluate,'+','.join(names))
        bodies=[]
        for typ,name,expression in specs:
            bodies+=['recursive '+typ+' function typed_'+name+'(x,status) result(value)',
                'real(c_double),intent(in)::x(:) !! observations',
                'integer,optional,intent(out)::status !! status',
                'value='+expression,'if(present(status))status=0','end function']
            docs=dict(x='observations',value='typed prefix result',status='call status')
            self.bridge['entries'].append(dict(name='typed_'+name,target='typed_'+name,
                shapes=dict(x=['n']),argument_docs=docs,description='Forward an intrinsic typed-prefix result.'))
            policy=dict(symbol='example_typed_'+name,dimensions=[dict(name='n',minimum=0)],
                shapes=dict(x=['n']),status_argument='status',invalid_status=9,
                description='Forward an intrinsic scalar.',shape_contract=True,argument_docs=docs)
            if name=='logical':policy['logical_outputs']=dict(value=dict(false=0,true=1))
            self.config['subroutines']['typed_'+name]=policy
        source=source.removesuffix('end module\n')+'\n'.join(bodies)+'\nend module\n'
        self.native.write_text(source,encoding='ascii');self.config['argument_docs']['n']='count';self.emit()
        for stmt in ('pointer :: value','allocatable :: value','dimension :: value(1)'):
            self.native.write_text(source.replace('value=all(x>0)',stmt+'\nvalue=all(x>0)'),encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(source,encoding='ascii');self.emit()
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        extra='''
for name,wanted in [('real',3.),('complex',3.-3j),('integer',3),('logical',True)]:
 result=getattr(api,'typed_'+name)([1.,2.])
 assert result.status==0 and result.outputs['value']==wanted,(name,result)
'''
        (self.root/'check.py').write_text(PYTHON+extra,encoding='ascii')
        for label,flags in (('checked',['-O0','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_native_completion_status_channel(self):
        self.native.write_text(provider().replace('if(present(status))status=0',
            'if(present(status))status=2'),encoding='ascii')
        for entry in self.bridge['entries']:
            entry['native_status_output']=dict(argument='native_status',completed=[0,2])
            entry['argument_docs']['native_status']='original completion status; read on call success'
            self.config['subroutines'][entry['name']]['argument_docs']['native_status']='native completion'
        self.emit()
        baseline=copy.deepcopy(self.bridge)
        for rule in (None,{},dict(argument='x',completed=[0,2]),dict(argument='fb_bad',completed=[0,2]),
                     dict(argument='native_status',completed=[]),dict(argument='native_status',completed=[2]),
                     dict(argument='native_status',completed=[0,True]),dict(argument='native_status',completed=[0,0]),
                     dict(argument='native_status',completed=[0,-1]),dict(argument='native_status',completed=[0,2**31])):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['native_status_output']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        extra='''
for name in ('dispatch_real','dispatch_complex'):
 result=getattr(api,name)([2],[2,2],[1.,2.],ny=4,nf=2)
 assert result.status==0 and result.outputs['native_status']==2,result
 assert getattr(api,name)([2],[3,2],[1.,2.],ny=6,nf=2).status==1
 result=getattr(api,name)([2],[2],[1.,2.],ny=2,nf=2)
 assert result.status==9 and result.outputs['native_status']==-1,result
 if name=='dispatch_real':np.testing.assert_array_equal(result.outputs['y'],0)
'''
        (self.root/'check.py').write_text(PYTHON+extra,encoding='ascii')
        for label,flags in (('checked',['-O0','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import os,sys,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1])
from example import _generated
if os.name=='nt':
 import shutil
 handle=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
for cat in ('real','complex'):
 method=getattr(api,'dispatch_'+cat)
 x=np.array([1.,2.]) if cat=='real' else np.array([1.+.25j,2.-.5j])
 def check(rank,func=None):
  shape=[2]+[1]*(rank-1)
  result=method(shape,shape+[2],x,func,ny=4,nf=2)
  assert result.status==0,result.status
  scale=1 if func is None else 3
  np.testing.assert_array_equal(result.outputs['y'],np.concatenate((scale*x,2*scale*x)))
  np.testing.assert_array_equal(result.outputs['grid'],[1,2])
 for rank in range(1,15):check(rank)
 def transform(a):return 3*a
 for rank in (1,2,14):check(rank,transform)
 result=method([0],[0,2],x[:0],ny=0,nf=2)
 assert result.status==0
 assert method([2],[2],x,ny=2,nf=2).status==9
 assert method([2],[2,2],x,ny=4,nf=1).status==7
 error=RuntimeError('identity')
 def fail(a):raise error
 try:method([2],[2,2],x,fail,ny=4,nf=2)
 except RuntimeError as caught:assert caught is error
 else:raise AssertionError('missing callback error')
 def nested(a):
  assert method([2],[2,2],x,ny=4,nf=2).status==0
  return 3*a
 check(2,nested)
 with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda r:check(r,transform),[1,2,14]*4))
'''


if __name__=='__main__':unittest.main()
