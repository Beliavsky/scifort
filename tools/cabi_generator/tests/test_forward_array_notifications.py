# SPDX-License-Identifier: MIT
"""Read-only notification callbacks preserve presence, failure capture and owned rollback."""
import copy
import os
import re
import shutil
import unittest
import forward_array_subroutines
import generate
import test_forward_captured_array_status as fixture
from test_generator import run


class NotificationTests(unittest.TestCase):
    setup_fixture=fixture.CapturedStatusTests.setup_fixture
    emit=fixture.CapturedStatusTests.emit
    python_outputs=fixture.CapturedStatusTests.python_outputs

    def setUp(self):
        fixture.CapturedStatusTests.setUp(self)
        self.native.write_text(self.native.read_text().replace(
            'real(c_double),intent(out)::y(:)', 'real(c_double),intent(in)::y(:)'),encoding='ascii')
        for entry in self.bridge['entries']:
            if entry['target']!='build_callback':continue
            rule=entry['callback_adapters']['transform']
            rule['arguments'][1]['intent']='in'
            policy=self.config['subroutines'][entry['name']]['callbacks']['transform']
            policy.update(interface=forward_array_subroutines.interface_name(rule),
                          arguments=copy.deepcopy(rule['arguments']))
        self.emit()

    def test_reproducibility_and_no_input_rejection(self):
        self.assertEqual(self.emit(),self.emit())
        baseline=copy.deepcopy(self.bridge)
        for entry in self.bridge['entries']:
            if entry['target']=='build_callback':
                for arg in entry['callback_adapters']['transform']['arguments']:arg['intent']='out'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline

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
            names=re.findall(r'\barg_(\w+)\b',declaration)
            values=dict(handle='&handle',state='handle',destination='handle',status='&status',
                        n='2',x='x',transform='notify',context='&failed',position='&position',checksum='&checksum')
            return 'example_'+name+'('+','.join(values[arg] for arg in names)+');'
        client=['#include "adapter.h"',
            'static int notify(int n,const double*x,int m,const double*y,void*context){',
            'if(n!=m){return 17;}for(int i=0;i<n;i++){if(x[i]!=y[i]){return 18;}}',
            'return *(int*)context;}',
            'int main(void){void*handle=0;int status=0,failed=0,position=0;',
            'double x[2]={1,2},checksum=0;',call('counter_create'),'if(status){return 1;}',
            call('build_required'),call('query'),
            'if(status||position!=3||checksum!=3){return 2;}',
            'failed=17;',call('build_required'),'if(status!=8){return 3;}',call('query'),
            'if(status||position!=3||checksum!=3){return 4;}',
            call('counter_destroy'),'if(status||handle){return 5;}return 0;}']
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
   method=getattr(api,name);trace=[]
   def notify(x,y):
    assert not x.flags.writeable and not y.flags.writeable
    np.testing.assert_array_equal(x,y);trace.append(x.size)
   assert method([1.,2.],transform=notify,destination=h).status==0
   assert trace==[2,2] and api.query(h).outputs['checksum']==3
   error=KeyboardInterrupt('notification failed');trace.clear()
   def fail(x,y):trace.append(x.size);raise error
   try:method([4.,5.],transform=fail,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('lost notification exception')
   assert trace==[2] and api.query(h).outputs['checksum']==3
   try:method([4.,5.],transform=lambda x,y:1,destination=h)
   except TypeError:pass
   else:raise AssertionError('non-None notification result accepted')
   assert api.query(h).outputs['checksum']==3
  assert api.build_optional([1.,2.],transform=None,destination=h).status==0
  def nested(x,y):
   assert api.build_optional(x+1,transform=None,destination=other).status==0
  assert api.build_required([1.,2.],transform=nested,destination=h).status==0
  assert api.query(other).outputs['checksum']==5
  assert api.build_required([],transform=nested,destination=h).status==0
  assert api.query(h).outputs['checksum']==0
 finally:h.close();other.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
