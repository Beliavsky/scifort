# SPDX-License-Identifier: MIT
"""Snapshot handle inputs remain valid across callback mutation and closure."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import forward_bridges
import generate

class SnapshotTests(fixture.ForwardObjectTests):
    test_metadata_rejects_unsafe_copying=None
    test_checked_optimized_c_cpp_python=None
    def setUp(self):
        super().setUp()
        text=fixture.SOURCE.replace('public :: counter,initialize,push,query,combine','public :: counter,initialize,push,query,combine,analyze')
        text=text.replace('type :: payload',"""abstract interface
 subroutine transform_callback(x)
  import c_double
  implicit none
  real(c_double),intent(inout)::x(:) !! shape (n); n=size(x)>=0; transformed slice
 end subroutine
end interface
type :: payload""")
        text=text.replace('end module',"""recursive subroutine analyze(state,x,values,status,transform)
 type(counter),intent(in)::state !! initialized value copied by the bridge
 real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0; input samples
 real(c_double),allocatable,intent(out)::values(:) !! shape (n); transformed output
 integer,intent(out)::status !! zero on completed fixture calculation
 procedure(transform_callback)::transform !! synchronous in-place sample transform
 values=x
 call transform(values)
 values=values+state%position+sum(state%storage%data)
 status=0
end subroutine
end module""")
        self.native.write_text(text,encoding='ascii')
        entry=dict(name='analyze',target='analyze',shapes=dict(x=['n'],values=['p']),description='Read an independent native value during callbacks.',
            argument_docs=dict(state='snapshot source',x='input values',values='output capacity',used='used values',transform='synchronous transform',status='status'),
            owned_arguments=dict(state=dict(type='counter',access='snapshot')),
            output_capacity=dict(values=dict(sizes=['used'],allow_unallocated=False)),
            callback_adapters=dict(transform=dict(source='native.f90',module='original',interface='transform_callback',category='real',rank=1,lifetime='call')))
        self.bridge['entries'].append(entry)
        self.config['subroutines']['analyze']=dict(symbol='example_analyze',dimensions=[dict(name=n,minimum=0) for n in ('n','p')],shapes=entry['shapes'],status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
            description=entry['description'],argument_docs=dict(entry['argument_docs'],callback_context='borrowed callback context'),
            opaque_handles=dict(state=dict(type='counter',release_symbol='example_counter_destroy')),callback_input_handles=['state'],
            callbacks=dict(transform=dict(interface='fb_pair_real_1',signature='arrays_to_arrays',context='callback_context',error_status=10,arguments=[dict(category='real',rank=1,intent='in'),dict(category='real',rank=1,intent='out')])))
        self.policy['array_groups']['optional']['output_dimensions']['analyze']=dict(p=0)
        self.emit()
    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_compiled_snapshot_lifetime_and_errors(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script="""import os,sys,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
def work(start):
 h=api.counter_create().outputs['handle'];assert api.initialize(h,start).status==0
 def mutate(x):
  assert api.initialize(h,start+100).status==0
  return x*2
 r=api.analyze(h,[1.,2.],mutate,p=2)
 assert r.status==0
 np.testing.assert_array_equal(r.outputs['values'],[2+2*start,4+2*start])
 assert api.query(h).outputs['position']==start+100
 def nested(x):
  r=api.analyze(h,x,lambda a:a+1,p=2);assert r.status==0
  return r.outputs['values']
 r=api.analyze(h,[1.,2.],nested,p=2);assert r.status==0
 np.testing.assert_array_equal(r.outputs['values'],[2+4*(start+100),3+4*(start+100)])
 sentinel=np.full(2,91.);error=RuntimeError('exact callback error')
 def fail(x):raise error
 try:api.analyze(h,[1.,2.],fail,p=2,out={'values':sentinel})
 except RuntimeError as caught:assert caught is error
 else:raise AssertionError('missing original exception')
 np.testing.assert_array_equal(sentinel,91.)
 assert api.query(h).outputs['position']==start+100
 def close(x):
  h.close()
  return x*3
 r=api.analyze(h,[1.,2.],close,p=2)
 assert r.status==0 and h.closed
 np.testing.assert_array_equal(r.outputs['values'],[3+2*(start+100),6+2*(start+100)])
work(7)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
"""
        (self.root/'check-snapshot.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**extra):
            symbol='example_'+name
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',header).group(1)
            names=re.findall(r'\barg_(\w+)\b',parameters)
            values=dict(handle='&handle',state='handle',status='&status',start='7',n='2',p='2',
                        x='x',values='values',used='&used',transform='close_source',callback_context='&handle')
            values.update(extra)
            return symbol+'('+','.join(values[n] for n in names)+');'
        client=['#include "adapter.h"',
            'static int close_source(int n,const double *x,int m,double *y,void *context){',
            'int status=0; if(n!=m)return 1;',
            'for(int i=0;i<n;i++){y[i]=3*x[i];}',
            'example_counter_destroy((void **)context,&status); return status;}',
            'int main(void){void *handle=0;int status=0,used=0;',
            'double x[2]={1,2},values[2]={0,0};',call('counter_create'),
            'if(status || !handle)return 1;',call('initialize'),'if(status)return 2;',call('analyze'),
            'if(status || handle || used!=2 || values[0]!=17 || values[1]!=20)return 3;',
            call('counter_destroy'),'if(status || handle)return 4;','return 0;','}']
        (self.root/'snapshot-client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check-snapshot.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'-snapshot.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'snapshot-client.c',library,'-o',executable],folder)
                run([executable],folder)
    def test_reject_unreviewed_borrowed_callbacks(self):
        base=copy.deepcopy(self.bridge)
        self.bridge['entries'][-1]['owned_arguments']['state']['access']='read'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=base;self.emit()
        base=copy.deepcopy(self.config)
        for policy in (None,[],['missing'],['state','state']):
            self.config=copy.deepcopy(base)
            if policy is None:self.config['subroutines']['analyze'].pop('callback_input_handles')
            else:self.config['subroutines']['analyze']['callback_input_handles']=policy
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

if __name__=='__main__':unittest.main(verbosity=2)
