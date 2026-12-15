# SPDX-License-Identifier: MIT
"""Many optional arrays coexist with captured callbacks and transactional owned results."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_captured_array_status as fixture
from test_generator import run


class OptionalArrayCallbackTests(unittest.TestCase):
    setup_fixture=fixture.CapturedStatusTests.setup_fixture
    emit=fixture.CapturedStatusTests.emit
    python_outputs=fixture.CapturedStatusTests.python_outputs

    def setUp(self):
        fixture.CapturedStatusTests.setUp(self)
        self.names=['a'+str(i+1) for i in range(6)]
        text=self.native.read_text()
        text=text.replace('build_callback(x,transform)',
                          'build_callback(x,transform,'+','.join(self.names)+')')
        declarations=[];updates=[]
        for i,name in enumerate(self.names):
            rank=1+i%3
            dimensions=','.join(':' for _ in range(rank))
            declarations.append(' real(c_double),intent(in),optional::'+name+'('+dimensions+') !! optional coefficients')
            updates+=[' if(present('+name+'))then',
                      '  out%position=out%position+'+str(2**i),
                      '  out%storage%data=out%storage%data+sum('+name+')',' end if']
        text=text.replace(' real(c_double)::values(size(x))',
                          '\n'.join(declarations)+'\n real(c_double)::values(size(x))')
        text=text.replace(' out%position=int(sum(values))',' out%position=0')
        text=text.replace(' out%storage%data=values\n out%result_status=0',
                          ' out%storage%data=values\n'+'\n'.join(updates)+'\n out%result_status=0')
        self.native.write_text(text,encoding='ascii')
        for entry in self.bridge['entries']:
            if entry['target']!='build_callback':continue
            entry['copy_optional_arrays']=dict(allocation_status=8)
            name=entry['name'];policy=self.config['subroutines'][name]
            policy['optional_arrays']={arg:'has_'+arg for arg in self.names}
            defaults={}
            for i,arg in enumerate(self.names):
                dims=[arg+'_dim'+str(j+1) for j in range(1+i%3)]
                entry['shapes'][arg]=dims;policy['shapes'][arg]=dims
                entry['argument_docs'][arg]='presence-sensitive coefficient array'
                policy['argument_docs'][arg]='presence-sensitive coefficient array'
                policy['argument_docs']['has_'+arg]='zero absent; one present'
                for dim in dims:
                    policy['dimensions'].append(dict(name=dim,minimum=0))
                    self.config['argument_docs'][dim]='coefficient extent, >=0'
                    defaults[dim]=0
            self.policy['array_groups']['optional'].setdefault('dimension_defaults',{})[name]=defaults
        self.emit()

    def test_schema_and_linear_size(self):
        outputs=self.emit();self.assertEqual(outputs,self.emit())
        text=outputs[self.source]
        self.assertEqual(text.count('fb_result=fb_native_build_callback'),2)
        self.assertNotIn('if (present(a1)) then\n            if (present(a2))',text)
        baseline=copy.deepcopy(self.bridge)
        for invalid in (False,None):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['callback_adapters']['transform']['capture_status']=invalid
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
        def call(name,flag='0'):
            declaration=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',declaration)
            values=dict(handle='&handle',destination='handle',state='handle',status='&status',
                        n='2',x='x',transform='mapper',context='&failed',position='&position',checksum='&checksum')
            for arg in names:
                if re.fullmatch(r'a\d_dim\d',arg):values[arg]='0'
                elif arg.startswith('has_a'):values[arg]=flag
                elif re.fullmatch(r'a\d',arg):values[arg]='&dummy'
            return 'example_'+name+'('+','.join(values[arg] for arg in names)+');'
        client=['#include "adapter.h"',
            'static int mapper(int n,const double*x,int m,double*y,void*context){',
            'if(*(int*)context){return 13;}if(n!=m){return 14;}',
            'for(int i=0;i<n;i++){y[i]=2*x[i];}return 0;}',
            'int main(void){void*handle=0;int status=0,failed=0,position=0;',
            'double x[2]={1,2},dummy=0,checksum=0;',call('counter_create'),
            'if(status){return 1;}',call('build_required','1'),
            'if(status){return 2;}',call('query'),
            'if(status||position!=63||checksum!=6){return 3;}',
            'failed=1;',call('build_required','0'),'if(status!=8){return 4;}',call('query'),
            'if(status||position!=63||checksum!=6){return 5;}',
            call('counter_destroy'),'if(status||handle){return 6;}return 0;}']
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
def work(mask):
 h=api.counter_create().outputs['handle'];other=api.counter_create().outputs['handle']
 try:
  kw={};total=0
  for i in range(6):
   if mask&(1<<i):
    count=0 if mask%3==0 else 2
    kw['a'+str(i+1)]=np.full((count,)+(1,)*(i%3),i+1.)
    total+=count*(i+1)
  for name in ('build_optional','build_required'):
   method=getattr(api,name);seen=[]
   def mapper(x):seen.append(x.size);return x*2
   assert method([1.,2.],transform=mapper,destination=h,**kw).status==0
   assert seen==[2,2]
   r=api.query(h);assert r.status==0 and r.outputs['position']==mask
   assert r.outputs['checksum']==6+2*total
   error=KeyboardInterrupt('copied arrays and captured failure');seen.clear()
   def fail(x):seen.append(x.size);raise error
   try:method([1.,2.],transform=fail,destination=h,**kw)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('missing callback exception')
   assert seen==[2]
   r=api.query(h);assert r.outputs['position']==mask and r.outputs['checksum']==6+2*total
  def nested(x):
   assert api.build_optional(x,transform=None,destination=other,**kw).status==0
   return x*2
  assert api.build_required([1.,2.],transform=nested,destination=h,**kw).status==0
  assert api.query(h).outputs['position']==mask
 finally:h.close();other.close()
for mask in range(64):work(mask)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))
'''
