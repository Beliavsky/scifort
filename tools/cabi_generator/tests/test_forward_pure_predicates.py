# SPDX-License-Identifier: MIT
"""Pure native logical predicates and portable scalar C/Python decisions."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

SOURCE='''module original
use iso_c_binding,only:c_double
implicit none
private
public :: apply2,apply3
abstract interface
 pure logical function compare2(a,b)
  import c_double
  real(c_double),intent(in)::a,b
 end function
 pure function compare3(a,b,c) result(value)
  import c_double
  real(c_double),intent(in)::a,b,c
  logical::value
 end function
end interface
contains
recursive function apply2(x,b,func,status) result(value)
 real(c_double),intent(in)::x(:),b
 procedure(compare2)::func
 integer,intent(out)::status
 integer::value,i
 value=0
 do i=1,size(x)
  if(func(x(i),b))value=value+1
 end do
 status=0
end function
recursive function apply3(x,b,c,func,status) result(value)
 real(c_double),intent(in)::x(:),b,c
 procedure(compare3),optional::func
 integer,intent(out)::status
 integer::value,i
 value=size(x)
 if(present(func))then
  value=0
  do i=1,size(x)
   if(func(x(i),b,c))value=value+1
  end do
 end if
 status=0
end function
end module
'''


class PurePredicateTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={'n':'input extent'}
        for arity in (2,3):
            name='apply'+str(arity)
            docs=dict(x='input values',b='threshold',func='pure decision callback',status='completion',value='accepted count')
            if arity==3:docs['c']='threshold offset'
            rule=dict(source='native.f90',module='original',interface='compare'+str(arity),
                mode='pure_predicate',scalar_count=arity,lifetime='call')
            self.bridge['entries'].append(dict(name=name,target=name,shapes={'x':['n']},
                description='Count values with a pure predicate.',argument_docs=docs,result_argument='value',
                callback_adapters={'func':rule}))
            policy=dict(symbol='example_'+name,dimensions=[{'name':'n','minimum':0}],shapes={'x':['n']},
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Count values with a pure predicate.',argument_docs=dict(docs,context='read-only context'),
                callbacks={'func':dict(interface='fb_pure_predicate_'+str(arity),
                    signature='pure_reals_to_real',arity=arity,context='context')})
            if arity==3:policy['nullable_callbacks']=['func']
            self.config['subroutines'][name]=policy
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_validation_and_reproducibility(self):
        self.assertEqual(self.emit(),self.emit())
        text=self.source.read_text()
        self.assertIn('procedure(fb_pure_predicate_3), pointer :: fb_callback_func',text)
        self.assertIn('nullify(fb_callback_func)',text)
        self.assertIn('fb_callback_func => func',text)
        self.assertIn('fb_value=fb_callback_func(fb_x1,fb_x2,fb_x3)==',text)
        self.assertIn('fb_value=func(fb_x1,fb_x2)==',text)
        outputs=generate.generate(self.config,self.root)
        header=outputs[self.root/'adapter.h']
        self.assertIn('Pure scalar callbacks must not mutate inputs, context, or external/global state.',header)
        self.assertNotIn('native non-pure contract',header)
        baseline=copy.deepcopy(self.bridge)
        for change in (dict(scalar_count=True),dict(scalar_count=1),dict(scalar_count=3),
                       dict(interface='missing'),dict(lifetime='escape'),dict(source=None)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['func'].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (SOURCE.replace('pure logical function','logical function'),
                     SOURCE.replace('intent(in)::a,b','intent(inout)::a,b'),
                     SOURCE.replace('procedure(compare2)::func','procedure(compare2),pointer::func')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii');self.emit()
        c=copy.deepcopy(self.config);c['subroutines']['apply2']['callbacks']['func']['signature']='reals_to_real'
        with self.assertRaises(ValueError):generate.generate(c,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_apply2\(([^;]+)\);',header)[1])
        values=dict(n='3',x='x',b='1',func='compare',context='0',status='&status',value='&value')
        call='example_apply2('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
static double compare(double a,double b,void*p){(void)p;return a>b?1:0;}
int main(void){int status=0,value=0;double x[3]={0,1,2};
'''+call+'''
return status || value!=1;}
''',encoding='ascii')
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
assert api.apply2([0.,1.,2.],1.,lambda a,b:a>b).outputs['value']==1
assert api.apply3([0.,1.,2.],.5,.5,lambda a,b,c:a>b+c).outputs['value']==1
assert api.apply3([0.,1.,2.],.5,.5).outputs['value']==3
assert api.apply2([],1.,lambda a,b:True).outputs['value']==0
marker=RuntimeError('identity')
def fail(a,b):raise marker
try:api.apply2([1.,2.],1.,fail)
except RuntimeError as error:assert error is marker
else:raise AssertionError('lost exception')
def nested(a,b):
 assert api.apply3([1.],0.,0.).outputs['value']==1
 return a>b
assert api.apply2([0.,1.,2.],1.,nested).outputs['value']==1
def work(k):return api.apply2(np.arange(5.),k,lambda a,b:a>b).outputs['value']
with ThreadPoolExecutor(max_workers=4) as pool:assert list(pool.map(work,range(5)))==[4,3,2,1,0]
'''


if __name__=='__main__':unittest.main()
