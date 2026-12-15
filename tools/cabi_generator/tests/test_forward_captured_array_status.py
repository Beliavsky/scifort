# SPDX-License-Identifier: MIT
"""Foreign array callback failures prevent owned native-result replacement."""
import copy
import os
import re
import shutil
import unittest
import forward_array_subroutines
import generate
import test_forward_owned_results as fixture
from test_generator import run


class CapturedStatusTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted,build_callback')
        text=text.replace('type :: payload','''abstract interface
 subroutine mapper(x,y)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double),intent(out)::y(:) !! shape (n); mapped values
 end subroutine mapper
end interface
type :: payload''')
        text=text.rsplit('end module',1)[0]+'''recursive function build_callback(x,transform) result(out)
 real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
 procedure(mapper),optional::transform !! optional synchronous mapping
 type(counter)::out
 real(c_double)::values(size(x))
 values=x
 if(present(transform))then
  call transform(x,values)
  call transform(x,values)
 end if
 out%position=int(sum(values))
 out%storage%data=values
 out%result_status=0
end function build_callback
end module
'''
        self.native.write_text(text,encoding='ascii')
        records=[dict(category='real',rank=1,intent=value) for value in ('in','out')]
        for optional in (True,False):
            name='build_optional' if optional else 'build_required'
            rule=dict(source='native.f90',module='original',interface='mapper',
                mode='array_subroutine',arguments=records,lifetime='call',capture_status=True,
                **({'preserve_optional':True} if optional else {'promote_optional':True}))
            docs=dict(x='input values',transform='borrowed synchronous mapper',
                destination='live destination; retain ownership throughout the call',status='transport status')
            self.bridge['entries'].append(dict(name=name,target='build_callback',
                description='Capture foreign callback status before owned-result commit.',
                shapes=dict(x=['n']),argument_docs=docs,
                owned_result=dict(argument='destination',type='counter',
                                  completion=dict(component='result_status')),
                callback_adapters=dict(transform=rule)))
            policy=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],
                shapes=dict(x=['n']),status_argument='status',invalid_status=9,
                recursive_adapter=True,shape_contract=True,description='Capture callback failures.',
                argument_docs=dict(docs,context='borrowed callback context'),
                opaque_handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy')),
                callback_input_handles=['destination'],callbacks=dict(transform=dict(
                    interface=forward_array_subroutines.interface_name(rule),signature='arrays_to_arrays',
                    arguments=records,context='context',error_status=8,
                    native_status_argument='fb_native_status')))
            if optional:policy['nullable_callbacks']=['transform']
            self.config['subroutines'][name]=policy
        self.emit()

    def test_schema_and_commit_guard(self):
        emitted=self.emit()
        self.assertEqual(emitted,self.emit())
        text=emitted[self.source]
        self.assertIn('fb_callback_failure=callback_status',text)
        self.assertLess(text.index('if (fb_callback_failure/=0) then',
            text.index('recursive subroutine build_optional')),
            text.index('call move_alloc',text.index('recursive subroutine build_optional')))
        baseline=copy.deepcopy(self.bridge)
        for value in (None,False,1,'true'):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['callback_adapters']['transform']['capture_status']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][-1]['callback_adapters']['transform']['native_status_argument']='status'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][-1]['callback_adapters']['transform'].pop('capture_status')
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.emit()
        outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='ascii')
        script=PYTHON
        if getattr(self,'reduction',False):
            script=script.replace('return x*2','return np.array([np.sum(x)*2])')
        (self.root/'check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**extra):
            params=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            values=dict(handle='&h',state='h',destination='h',status='&status',start='7',n='2',
                x='x',transform='mapper',context='&failed',position='&position',checksum='&checksum')
            values.update(extra)
            return 'example_'+name+'('+','.join(values[n] for n in re.findall(r'\barg_(\w+)\b',params))+');'
        mapping=(['if(*(int*)context){return 17;}if(m!=1){return 18;}',
                  'y[0]=0;for(int i=0;i<n;i++){y[0]+=2*x[i];}return 0;}']
                 if getattr(self,'reduction',False) else
                 ['if(*(int*)context){return 17;}if(n!=m){return 18;}',
                  'for(int i=0;i<n;i++){y[i]=2*x[i];}return 0;}'])
        client=['#include "adapter.h"',
            'static int mapper(int n,const double*x,int m,double*y,void*context){',
            *mapping,
            'int main(void){void*h=0;int status,position,failed=0;double checksum,x[2]={1,2};',
            call('counter_create'),call('initialize'),'if(status){return 1;}',
            call('build_optional'),call('query'),'if(status||position!=6||checksum!=6){return 2;}',
            'failed=1;',call('build_optional'),'if(status!=8){return 3;}',
            call('query'),'if(status||position!=6||checksum!=6){return 4;}',
            call('build_required'),'if(status!=8){return 5;}',
            call('query'),'if(status||position!=6||checksum!=6){return 6;}',
            call('build_optional',transform='NULL'),'if(status){return 7;}',
            call('query'),'if(status||position!=3||checksum!=3){return 8;}',
            call('counter_destroy'),'if(status){return 9;}return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            folder=self.root/label
            folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none',
                '-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,
                self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)


PYTHON='''import ctypes as C,sys,os,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(i):
 h=api.counter_create().outputs['handle']
 other=api.counter_create().outputs['handle']
 try:
  assert api.initialize(h,7).status==0
  for name in ('build_optional','build_required'):
   method=getattr(api,name);seen=[]
   def good(x):seen.append(x.size);return x*2
   assert method([1.,2.],transform=good,destination=h).status==0
   assert seen==[2,2] and api.query(h).outputs['position']==6
   error=KeyboardInterrupt('exact captured status error');seen.clear()
   def fail(x):seen.append(x.size);raise error
   try:method([1.,2.],transform=fail,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('missing callback error')
   assert seen==[2] and api.query(h).outputs['position']==6
   assert api.query(h).outputs['checksum']==6
  assert api.build_optional([1.,2.],transform=None,destination=h).status==0
  assert api.query(h).outputs['position']==3
  def nested(x):
   assert api.build_optional(x+1,transform=None,destination=other).status==0
   return x*2
  assert api.build_required([1.,2.],transform=nested,destination=h).status==0
  assert api.query(h).outputs['position']==6 and api.query(other).outputs['position']==5
  assert api.build_optional([],transform=None,destination=h).status==0
  assert api.query(h).outputs['position']==0
 finally:h.close();other.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
'''
