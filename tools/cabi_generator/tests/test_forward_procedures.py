# SPDX-License-Identifier: MIT
"""Synchronous native in-place callbacks, optional enums and record results."""
import copy
import os
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
           'public :: map_real,map_complex,packet_real,packet_complex']
    for category in ('real','complex'):
        lines+=['type :: packet_'+category,category+'(c_double),allocatable :: values(:)',
                'integer :: status=1','end type']
    lines+=['abstract interface']
    for category in ('real','complex'):
        lines+=['subroutine native_'+category+'(values)','import c_double','implicit none',
                category+'(c_double),intent(inout) :: values(:) !! mutable vector','end subroutine']
    lines+=['end interface','contains']
    for category in ('real','complex'):
        lines+=['recursive function map_'+category+'(x,label,func) result(value)',
                category+'(c_double),intent(in) :: x(:) !! unrestricted input vector',
                'character(*),optional,intent(in) :: label !! presence-sensitive mode',
                'procedure(native_'+category+'),optional :: func !! synchronous in-place transform',
                'type(packet_'+category+') :: value','value%values=x',
                'if(present(label))then','if(present(func))return',
                "if(label=='twice')value%values=2*value%values",
                'else if(present(func))then','call func(value%values)',
                'else','value%values=value%values+3','end if',
                'value%status=0','end function']
    return '\n'.join(lines+['end module',''])


class ForwardProcedureTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={n:'extent' for n in ('n_input','n_capacity')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        for category in ('real','complex'):
            for callback in (False,True):
                name='map_'+category+('' if callback else '_default')
                docs=dict(x='input vector',label='optional mode',y='caller-capacity output',
                          n_used='result count',status='status')
                entry=dict(name=name,target='map_'+category,
                    shapes=dict(x=['n_input'],y=['n_capacity']),description='Forward an in-place callback.',
                    argument_docs=docs,result_record=dict(source='native.f90',module='original',
                        type='packet_'+category,status='status',fields=dict(values=dict(
                            argument='y',sizes=['n_used'],allow_unallocated=False))))
                policy=dict(symbol='example_'+name,
                    dimensions=[dict(name=n,minimum=0) for n in ('n_input','n_capacity')],
                    shapes=entry['shapes'],status_argument='status',invalid_status=9,
                    description=entry['description'],shape_contract=True,recursive_adapter=True,
                    argument_docs=dict(docs,has_label='presence'),character_inputs=dict(label=dict(same=0,twice=1)),
                    optional_scalars=dict(label='has_label'))
                if callback:
                    docs['func']='paired transform'
                    entry['callback_adapters']=dict(func=dict(source='native.f90',module='original',
                        interface='native_'+category,category=category,rank=1,lifetime='call'))
                    policy['nullable_callbacks']=['func']
                    policy['callbacks']=dict(func=dict(interface='fb_pair_'+category+'_1',
                        signature='arrays_to_arrays',context='context',error_status=8,
                        arguments=[dict(category=category,rank=1,intent=i) for i in ('in','out')]))
                    policy['argument_docs'].update(func='paired transform',context='borrowed context')
                else:entry['omit_optional']=dict(func='retain native absence')
                self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
                self.policy['array_groups']['optional']['output_dimensions'][name]=dict(n_capacity=0)
        self.emit()

    def emit(self):
        result=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in result.items():path.write_text(text,encoding='ascii')
        return result

    def test_metadata_and_rejected_callback_contracts(self):
        self.assertEqual(self.emit(),self.emit())
        text=self.source.read_text()
        self.assertIn('procedure(fb_pair_real_1), optional :: func',text)
        self.assertIn('nullify(fb_proc_func)',text)
        self.assertIn('procedure(fb_pair_real_1), pointer :: fb_callback_func',text)
        self.assertIn('nullify(fb_callback_func)',text)
        self.assertIn('fb_callback_func => func',text)
        self.assertIn('call fb_callback_func(fb_values,fb_output)',text)
        self.assertNotIn('call func(fb_values,fb_output)',text)
        self.assertIn('func=fb_proc_func',text)
        self.assertIn('shape (n1); output',text)
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for changes in (dict(rank=0),dict(rank=True),dict(rank=4),dict(category='integer'),
                        dict(category='complex'),dict(lifetime='escape'),dict(source=None),
                        dict(interface='missing'),dict(module='elsewhere')):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][1]['callback_adapters']['func'].update(changes)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        original=provider()
        for text in (original.replace('intent(inout) :: values','intent(in) :: values'),
                     original.replace('procedure(native_real),optional','procedure(native_real),pointer,optional')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        # Local procedure-pointer variables are not interface dummy arguments.
        text=original.replace('type(packet_real) :: value',
            'type(packet_real) :: value\nprocedure(native_real),pointer :: local_callback')
        self.native.write_text(text,encoding='ascii');self.emit()
        self.native.write_text(original,encoding='ascii');self.emit()

    def test_presence_defaults_are_not_silently_overridden(self):
        self.python_outputs()
        self.policy['array_groups']['optional']['defaults']={'map_real':dict(label='same')}
        with self.assertRaisesRegex(ValueError,'presence-controlled'):self.python_outputs()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_higher_rank_nullable_callbacks(self):
        self.native.write_text(provider().replace('values(:)','values(:,:,:)').replace('x(:)','x(:,:,:)'),encoding='ascii')
        for entry in self.bridge['entries']:
            entry['shapes']=dict(x=['n1','n2','n3'],y=['c1','c2','c3'])
            entry['result_record']['fields']['values']['sizes']=['used1','used2','used3']
            entry['argument_docs'].pop('n_used')
            entry['argument_docs'].update({n:'used extent' for n in ('used1','used2','used3')})
            for rule in entry.get('callback_adapters',{}).values():rule['rank']=3
            policy=self.config['subroutines'][entry['name']]
            policy['shapes']=entry['shapes']
            policy['dimensions']=[dict(name=n,minimum=0) for n in ('n1','n2','n3','c1','c2','c3')]
            policy['argument_docs'].pop('n_used')
            policy['argument_docs'].update({n:'used extent' for n in ('used1','used2','used3')})
            for rule in policy.get('callbacks',{}).values():
                rule['interface']=rule['interface'].removesuffix('_1')+'_3'
                for argument in rule['arguments']:argument['rank']=3
            self.policy['array_groups']['optional']['output_dimensions'][entry['name']]=dict(c1=0,c2=0,c3=0)
        self.config['argument_docs']={n:'capacity or input extent' for n in ('n1','n2','n3','c1','c2','c3')}
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(HIGHER_RANK_PYTHON,encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/profile;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    executable=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         self.root/'client.c',library,'-o',executable],folder)
                    run([executable],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


CLIENT='''#include "adapter.h"
typedef struct {int width;int calls;} context;
static int twice(int n,const double*x,int m,double*y,void*p){
 context*c=(context*)p;if(n!=m)return 1;c->calls++;
 for(int i=0;i<n*c->width;i++){y[i]=2*x[i];}
 return 0;
}
static int fail(int n,const double*x,int m,double*y,void*p){
 (void)n;(void)x;(void)m;(void)y;(void)p;return 1;
}
int main(void){
 double x[6]={1,.5,2,.25,3,.125},y[8];int used,status;context r={1,0},z={2,0};
 example_map_real(3,4,x,0,99,0,0,y,&used,&status);
 if(status||used!=3||y[0]!=4||y[1]!=3.5||y[3]!=0)return 1;
 example_map_complex(3,4,x,0,99,0,0,y,&used,&status);
 if(status||used!=3||y[0]!=4||y[1]!=.5||y[4]!=6||y[5]!=.125)return 2;
 example_map_real(3,4,x,1,1,0,0,y,&used,&status);
 if(status||y[0]!=2||y[1]!=1)return 3;
 example_map_real(3,4,x,0,99,twice,&r,y,&used,&status);
 if(status||r.calls!=1||y[0]!=2||y[1]!=1)return 4;
 example_map_complex(3,4,x,0,99,twice,&z,y,&used,&status);
 if(status||z.calls!=1||y[0]!=2||y[1]!=1||y[5]!=.25)return 5;
 example_map_real(3,4,x,1,0,twice,&r,y,&used,&status);
 if(status!=1||r.calls!=1)return 6;
 y[0]=-71;used=-72;
 example_map_real(3,4,x,0,0,fail,&r,y,&used,&status);
 if(status!=8||y[0]!=-71||used!=-72)return 7;
 y[0]=-71;used=-72;
 example_map_complex(3,4,x,0,0,fail,&z,y,&used,&status);
 if(status!=8||y[0]!=-71||used!=-72)return 8;
 example_map_real(3,4,x,1,99,0,0,y,&used,&status);
 if(status!=9)return 9;
 example_map_real(3,4,x,2,0,0,0,y,&used,&status);
 if(status!=9)return 10;
 return 0;
}
'''
PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for category in ('real','complex'):
 method=getattr(api,'map_'+category)
 for n in (0,1,7):
  x=np.arange(n,dtype=float)
  if category=='complex':x=x+.25j
  for mode in (None,'same','twice',0,1):
   r=method(x,label=mode,n_capacity=n+1)
   expected=x+3 if mode is None else 2*x if mode in ('twice',1) else x
   assert r.status==0 and r.outputs['n_used']==n
   np.testing.assert_array_equal(r.outputs['y'][:n],expected)
   np.testing.assert_array_equal(r.outputs['y'][n:],0)
  r=method(x,func=lambda a:2*a,n_capacity=n)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['y'],2*x)
  assert method(x,label='same',func=lambda a:a,n_capacity=n).status==1
 x=np.ones(3,dtype=complex if category=='complex' else float)
 marker=RuntimeError('callback identity')
 def fail(a):raise marker
 out=np.full(4,-71,dtype=x.dtype)
 try:method(x,func=fail,n_capacity=4,out={'y':out})
 except RuntimeError as error:assert error is marker
 else:raise AssertionError('exception lost')
 np.testing.assert_array_equal(out,-71)
 def nested(a):return method(a,label='twice',n_capacity=a.size).outputs['y']
 np.testing.assert_array_equal(method(x,func=nested,n_capacity=3).outputs['y'],2*x)
 with ThreadPoolExecutor(max_workers=4) as pool:
  values=list(pool.map(lambda i:method(x,func=lambda a:(i+1)*a,n_capacity=3).outputs['y'],range(16)))
 for i,value in enumerate(values):np.testing.assert_array_equal(value,(i+1)*x)
'''

HIGHER_RANK_PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for category in ('real','complex'):
 method=getattr(api,'map_'+category)
 for shape in ((2,3,4),(2,0,3)):
  x=np.arange(np.prod(shape),dtype=float).reshape(shape)
  if category=='complex':x=x+.25j
  for f in (None,lambda a:2*a):
   r=method(x,func=f,c1=shape[0],c2=shape[1],c3=shape[2])
   assert r.status==0
   assert tuple(r.outputs[n] for n in ('used1','used2','used3'))==shape
   np.testing.assert_array_equal(r.outputs['y'],x+3 if f is None else 2*x)
'''
