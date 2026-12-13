# SPDX-License-Identifier: MIT
"""Scalar-driven allocated callbacks through standard paired-array transport."""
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
    lines=['module original','use iso_c_binding, only:c_double','implicit none','private',
           'public :: apply_real,apply_complex','abstract interface']
    for category in ('real','complex'):
        lines+=['function callback_'+category+'(count,scale) result(y)','import c_double',
                'real(c_double),intent(in)::count,scale',
                category+'(c_double),allocatable::y(:)','end function']
    lines+=['end interface','contains']
    for category in ('real','complex'):
        lines+=['recursive function apply_'+category+'(count,scale,func,status) result(y)',
                'real(c_double),intent(in)::count,scale',
                'procedure(callback_'+category+'),optional::func',
                'integer,intent(out)::status',category+'(c_double),allocatable::y(:)',
                'if(present(func))then','y=func(count,scale)','else',
                'allocate(y(ceiling(count)))','y=scale','end if','status=0','end function']
    return '\n'.join(lines+['end module',''])


class ForwardAllocatedCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={'n':'output extent'}
        for category in ('real','complex'):
            name='apply_'+category
            docs=dict(count='unrounded output length',scale='callback input',func='synchronous mapping',
                      y='result vector',status='completion')
            rule=dict(source='native.f90',module='original',interface='callback_'+category,
                mode='allocated_array_function',scalar_count=2,result_category=category,
                extent_argument='count',extent_rounding='ceiling',lifetime='call')
            self.bridge['entries'].append(dict(name=name,target=name,description='Allocate a mapped vector.',
                shapes={'y':['n']},result_argument='y',argument_docs=docs,callback_adapters={'func':rule}))
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[{'name':'n','minimum':0}],
                shapes={'y':['n']},status_argument='status',invalid_status=9,
                description='Allocate a mapped vector.',shape_contract=True,recursive_adapter=True,
                nullable_callbacks=['func'],argument_docs=dict(docs,context='borrowed callback context'),
                callbacks={'func':dict(interface='fb_alloc_pair_real_2_'+category,
                    signature='arrays_to_arrays',context='context',error_status=8,
                    arguments=[dict(category='real',rank=1,intent='in'),
                               dict(category=category,rank=1,intent='out')])})
        self.policy['array_groups']['optional']['output_dimensions']={
            'apply_real':{'n':0},'apply_complex':{'n':0}}
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_review_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        text=self.source.read_text(encoding='ascii')
        self.assertIn('procedure(fb_alloc_pair_real_2_real), pointer :: fb_callback_func',text)
        self.assertIn('nullify(fb_callback_func)',text)
        self.assertIn('fb_callback_func => func',text)
        self.assertIn('call fb_callback_func([fb_x1,fb_x2],fb_result)',text)
        self.assertNotIn('call func([fb_x1,fb_x2],fb_result)',text)
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for change in (dict(scalar_count=True),dict(scalar_count=0),dict(scalar_count=9),
                       dict(scalar_count=1),dict(extent_argument='absent'),dict(extent_rounding='floor'),
                       dict(result_category='integer'),dict(result_category='complex'),
                       dict(lifetime='escape'),dict(interface='missing'),dict(source=None)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['func'].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (provider().replace('function callback_real','pure function callback_real'),
                     provider().replace('intent(in)::count,scale','intent(inout)::count,scale'),
                     provider().replace('allocatable::y(:)','pointer::y(:)'),
                     provider().replace('procedure(callback_real),optional','procedure(callback_real),pointer,optional')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(provider(),encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_capacity_result_callback_interaction(self):
        for entry in self.bridge['entries']:
            entry['result_capacity']=dict(sizes=['used'],allow_unallocated=False)
            entry['argument_docs']['used']='native result length'
            self.config['subroutines'][entry['name']]['argument_docs']['used']='native result length'
        self.emit()
        self.test_checked_optimized_c_cpp_python()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        params={symbol:re.findall(r'\barg_(\w+)\b',args)
                for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)}
        values=dict(count='2.5',scale='4',func='map',context='&calls',n='3',y='y',used='&used',status='&status')
        call='example_apply_real('+','.join(values[n] for n in params['example_apply_real'])+');'
        values.update(func='fail')
        fail='example_apply_real('+','.join(values[n] for n in params['example_apply_real'])+');'
        text='''#include "adapter.h"
static int map(int n,const double*x,int m,double*y,void*p){
 int i; (*(int*)p)++; if(n!=2 || m!=3 || x[0]!=2.5) return 1;
 for(i=0;i<m;i++) y[i]=x[1]*(i+1);
 return 0;
}
static int fail(int n,const double*x,int m,double*y,void*p){
 (*(int*)p)++; if(n && m) y[0]=x[1]; return 1;
}
int main(void){int calls=0,status=0;double y[3]={0};
'''+('int used=0;\n' if 'used' in params['example_apply_real'] else '')+'''
'''+call+'''
if(status || calls!=1 || y[0]!=4 || y[2]!=12) return 1;
y[0]=-7;y[1]=-7;y[2]=-7;
'''+fail+'''
if(status!=8 || calls!=2 || y[0]!=-7 || y[2]!=-7) return 2;
return 0;}
'''
        (self.root/'client.c').write_text(text,encoding='ascii')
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
for cat in ('real','complex'):
 method=getattr(api,'apply_'+cat)
 for count in (0.,.1,2.,2.5):
  n=int(np.ceil(count));seen=[]
  def callback(v):
   assert not v.flags.writeable
   seen.append(v)
   return np.arange(n)*v[1]*(1+1j if cat=='complex' else 1)
  r=method(count,3.,func=callback,n=n)
  assert r.status==0 and len(seen)==1,r
  if 'used' in r.outputs:assert r.outputs['used']==n
  np.testing.assert_array_equal(seen[0],[count,3.])
  np.testing.assert_array_equal(r.outputs['y'],np.arange(n)*3*(1+1j if cat=='complex' else 1))
  r=method(count,3.,n=n)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['y'],3.)
 for count in (-1.,np.nan,np.inf,-np.inf,float(2**31)):
  seen=[]
  r=method(count,1.,func=lambda v:seen.append(v),n=0)
  assert r.status==9 and not seen,(cat,count,r)
 marker=RuntimeError('identity')
 def fail(v):raise marker
 out=np.full(3,-17,dtype=complex if cat=='complex' else float)
 try:method(2.5,1.,func=fail,n=3,out={'y':out})
 except RuntimeError as e:assert e is marker
 else:raise AssertionError('lost exception')
 np.testing.assert_array_equal(out,-17)
 try:method(2.5,1.,func=lambda v:np.zeros(2),n=3)
 except ValueError:pass
 else:raise AssertionError('accepted wrong length')
 def nested(v):
  r=api.apply_real(1.,2.,n=1)
  assert r.status==0 and r.outputs['y'][0]==2
  return np.ones(3)*(1+1j if cat=='complex' else 1)
 assert method(2.5,1.,func=nested,n=3).status==0
 def work(k):return method(2.5,k,func=lambda v:np.full(3,v[1]),n=3)
 with ThreadPoolExecutor(max_workers=4) as pool:
  for k,r in enumerate(pool.map(work,range(12))):
   assert r.status==0
   np.testing.assert_array_equal(r.outputs['y'],k)
'''


if __name__=='__main__':unittest.main()
