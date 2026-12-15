# SPDX-License-Identifier: MIT
"""Numerical callback false remains distinct from a failed foreign call."""
import copy
import os
import re
import shutil
import unittest
import forward_logical_status_callbacks as helper
import generate
import test_forward_captured_array_status as fixture
from test_generator import run


class LogicalStatusTests(unittest.TestCase):
    setup_fixture=fixture.CapturedStatusTests.setup_fixture
    emit=fixture.CapturedStatusTests.emit
    python_outputs=fixture.CapturedStatusTests.python_outputs

    def setUp(self):
        fixture.CapturedStatusTests.setUp(self)
        text=self.native.read_text()
        text=text.replace('subroutine mapper(x,y)','subroutine mapper(x,y,ok)')
        text=text.replace('real(c_double),intent(out)::y(:) !! shape (n); mapped values',
            'real(c_double),intent(out)::y(:) !! shape (n); mapped values\n'
            '  logical,intent(out)::ok !! true for a usable numerical result')
        text=text.replace(' real(c_double)::values(size(x))',
                          ' real(c_double)::values(size(x))\n logical::ok')
        text=text.replace(' values=x\n if(present(transform))then',
                          ' values=x\n ok=.true.\n if(present(transform))then')
        text=text.replace('call transform(x,values)\n  call transform(x,values)',
                          'call transform(x,values,ok)\n  if(ok)call transform(x,values,ok)')
        text=text.replace(' out%position=int(sum(values))',
                          ' out%position=int(sum(values))\n if(.not.ok)out%position=-1')
        self.text=text;self.native.write_text(text,encoding='ascii')
        for entry in self.bridge['entries']:
            if entry['target']!='build_callback':continue
            rule=entry['callback_adapters']['transform']
            rule.update(mode='array_logical_status_subroutine',logical_status_argument='ok')
            policy=self.config['subroutines'][entry['name']]['callbacks']['transform']
            policy.update(interface=helper.interface_name(rule),arguments=helper.transport_arguments(rule))
        self.emit()

    def test_schema_and_commit_order(self):
        outputs=self.emit();self.assertEqual(outputs,self.emit())
        text=outputs[self.source]
        self.assertIn('ok=fb_logical_flag(1)==1',text)
        self.assertIn('fb_logical_flag(1)/=0.and.fb_logical_flag(1)/=1',text)
        baseline=copy.deepcopy(self.bridge)
        for update in (dict(capture_status=False),dict(logical_status_argument='missing'),
                       dict(preserve_optional=False)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-2]['callback_adapters']['transform'].update(update)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for declaration in ('integer,intent(out)::ok','logical,intent(in)::ok',
                            'logical,intent(out)::ok(1)'):
            self.native.write_text(self.text.replace('logical,intent(out)::ok',declaration),encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.emit();outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name):
            declaration=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            args=re.findall(r'\barg_(\w+)\b',declaration)
            values=dict(handle='&handle',state='handle',destination='handle',status='&status',
                        n='2',x='x',transform='mapper',context='&mode',position='&position',checksum='&checksum')
            return 'example_'+name+'('+','.join(values[arg] for arg in args)+');'
        client=['#include "adapter.h"',
            'static int mapper(int n,const double*x,int m,double*y,int nf,int*flag,void*ctx){',
            'int mode=*(int*)ctx;if(n!=m||nf!=1){return 17;}',
            'for(int i=0;i<n;i++){y[i]=2*x[i];}flag[0]=mode;return mode==3?18:0;}',
            'int main(void){void*handle=0;int status=0,mode=1,position=0;',
            'double x[2]={1,2},checksum=0;',call('counter_create'),'if(status){return 1;}',
            call('build_required'),call('query'),'if(status||position!=6){return 2;}',
            'mode=0;',call('build_required'),'if(status){return 3;}',call('query'),
            'if(status||position!=-1||checksum!=6){return 4;}',
            'mode=2;',call('build_required'),'if(status!=9){return 5;}',call('query'),
            'if(status||position!=-1||checksum!=6){return 6;}',
            'mode=3;',call('build_required'),'if(status!=8){return 7;}',call('query'),
            'if(status||position!=-1||checksum!=6){return 8;}',
            call('counter_destroy'),'if(status||handle){return 9;}return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none',
                 '-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,
                 self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)


PYTHON='''import ctypes as C,os,shutil,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(index):
 h=api.counter_create().outputs['handle'];other=api.counter_create().outputs['handle']
 try:
  for name in ('build_optional','build_required'):
   method=getattr(api,name)
   assert method([1.,2.],transform=lambda x:(x*2,np.array([1],np.intc)),destination=h).status==0
   assert api.query(h).outputs['position']==6
   seen=[]
   def numerical_false(x):seen.append(x.size);return x*3,np.array([0],np.intc)
   assert method([1.,2.],transform=numerical_false,destination=h).status==0
   assert seen==[2] and api.query(h).outputs['position']==-1
   assert api.query(h).outputs['checksum']==9
   for code in (-1,2):
    r=method([1.,2.],transform=lambda x:(x,np.array([code],np.intc)),destination=h)
    assert r.status==9 and api.query(h).outputs['checksum']==9
   error=KeyboardInterrupt('logical callback transport failure');seen.clear()
   def fail(x):seen.append(x.size);raise error
   try:method([1.,2.],transform=fail,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('missing exact callback error')
   assert seen==[2] and api.query(h).outputs['checksum']==9
  assert api.build_optional([1.,2.],transform=None,destination=h).status==0
  assert api.query(h).outputs['position']==3
  def nested(x):
   assert api.build_optional(x,transform=None,destination=other).status==0
   return x*2,np.array([1],np.intc)
  assert api.build_required([1.,2.],transform=nested,destination=h).status==0
  assert api.query(h).outputs['position']==6
  assert api.build_required([],transform=nested,destination=h).status==0
  assert api.query(h).outputs['position']==0
 finally:h.close();other.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
