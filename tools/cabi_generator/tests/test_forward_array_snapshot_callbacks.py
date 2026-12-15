# SPDX-License-Identifier: MIT
"""Owned input lists are copied completely before synchronous callbacks run."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_snapshot_callbacks as fixture
from test_generator import run


class ArraySnapshotTests(fixture.SnapshotTests):
    def setUp(self):
        super().setUp()
        text=self.native.read_text()
        text=text.replace('type(counter),intent(in)::state !! initialized value copied by the bridge',
                          'type(counter),intent(in)::state(:) !! shape (s); s>=0; input snapshots')
        text=text.replace(' values=x\n call transform(values)',
                          ' integer::i\n values=x\n call transform(values)')
        text=text.replace(' values=values+state%position+sum(state%storage%data)',
                          ' do i=1,size(state)\n'
                          '  values=values+state(i)%position+sum(state(i)%storage%data)\n'
                          ' end do')
        self.native.write_text(text,encoding='ascii')
        entry=self.bridge['entries'][-1]
        entry.pop('owned_arguments')
        entry['owned_array_arguments']=dict(state=dict(type='counter',access='snapshot'))
        entry['shapes']['state']=['s']
        policy=self.config['subroutines']['analyze']
        policy.pop('opaque_handles')
        policy['borrowed_handle_arrays']=dict(state=dict(type='counter',release_symbol='example_counter_destroy'))
        policy['dimensions'].append(dict(name='s',minimum=0))
        policy['argument_docs']['s']='borrowed input count, including zero'
        self.config['argument_docs']['s']='borrowed input count, including zero'
        self.emit()

    def test_reject_unreviewed_borrowed_callbacks(self):
        baseline=copy.deepcopy(self.bridge)
        self.bridge['entries'][-1]['owned_array_arguments']['state']['access']='read'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.emit()
        baseline=copy.deepcopy(self.config)
        for policy in (None,[],['missing'],['state','state']):
            self.config=copy.deepcopy(baseline)
            if policy is None:self.config['subroutines']['analyze'].pop('callback_input_handles')
            else:self.config['subroutines']['analyze']['callback_input_handles']=policy
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_compiled_snapshot_lifetime_and_errors(self):
        outputs=self.python_outputs()
        outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='ascii')
        (self.root/'check-array-snapshots.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**extra):
            parameters=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',parameters)
            values=dict(handle='&handle',state='items',status='&status',start='7',s='2',
                        n='2',p='2',x='x',values='values',used='&used',
                        transform='close_source',callback_context='&handle')
            values.update(extra)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=['#include "adapter.h"',
            'static int close_source(int n,const double*x,int m,double*y,void*context){',
            'int status=0;if(n!=m)return 1;',
            'for(int i=0;i<n;i++){y[i]=3*x[i];}',
            'example_counter_destroy((void**)context,&status);return status;}',
            'int main(void){void*handle=0;void*items[2];int status=0,used=0;',
            'double x[2]={1,2},values[2]={0,0};',call('counter_create'),
            'if(status||!handle)return 1;',call('initialize',state='handle'),
            'if(status){return 2;}items[0]=handle;items[1]=handle;',call('analyze'),
            'if(status||handle||used!=2||values[0]!=31||values[1]!=34)return 3;',
            call('counter_destroy'),'if(status||handle){return 4;}return 0;}']
        (self.root/'array-snapshots.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            folder=self.root/label
            folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check-array-snapshots.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'-array-snapshots.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'array-snapshots.c',library,'-o',exe],folder)
                run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))

def work(start):
 h=api.counter_create().outputs['handle']
 try:
  assert api.initialize(h,start).status==0
  inputs=[h,h]
  def mutate(x):
   inputs.clear()
   assert api.initialize(h,start+100).status==0
   return x*2
  r=api.analyze(inputs,[1.,2.],mutate,p=2)
  assert r.status==0 and not inputs
  np.testing.assert_array_equal(r.outputs['values'],[2+4*start,4+4*start])
  def nested(x):
   r=api.analyze([h],x,lambda a:a+1,p=2)
   assert r.status==0
   return r.outputs['values']
  r=api.analyze([h,h],[1.,2.],nested,p=2)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],[2+6*(start+100),3+6*(start+100)])
  r=api.analyze([],[1.,2.],lambda x:x*4,p=2)
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],[4,8])
  sentinel=np.full(2,91.);error=RuntimeError('exact array callback error')
  def fail(x):raise error
  try:api.analyze([h,h],[1.,2.],fail,p=2,out={'values':sentinel})
  except RuntimeError as caught:assert caught is error
  else:raise AssertionError('missing callback exception')
  np.testing.assert_array_equal(sentinel,91.)
  def close(x):h.close();return x*3
  r=api.analyze([h,h],[1.,2.],close,p=2)
  assert r.status==0 and h.closed
  np.testing.assert_array_equal(r.outputs['values'],[3+4*(start+100),6+4*(start+100)])
  try:api.analyze([h],[1.,2.],lambda x:x,p=2)
  except ValueError:pass
  else:raise AssertionError('closed array input accepted')
 finally:h.close()
work(7)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
'''

if __name__=='__main__':unittest.main(verbosity=2)
