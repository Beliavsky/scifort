# SPDX-License-Identifier: MIT
"""Owned value slots and allocated numeric side outputs share completion gates."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_array_output as fixture
from test_generator import run


EXTRA = '''
recursive subroutine derivatives(state,source_values,steps,values,rates,accelerations,mode,status)
 type(counter),intent(inout)::state !! trial state
 type(counter),intent(in)::source_values(:) !! immutable sources
 real(c_double),intent(in)::steps(:) !! query offsets
 type(counter),allocatable,intent(out)::values(:) !! returned native values
 real(c_double),allocatable,intent(out),optional::rates(:,:) !! two result columns
 real(c_double),allocatable,intent(out),optional::accelerations(:,:) !! three result columns
 integer,intent(in)::mode !! failure selector
 integer,intent(out)::status !! completion
 call path(state,source_values,steps,values,mode,status)
 if(present(rates))then
  allocate(rates(size(steps),2))
  rates(:,1)=steps
  rates(:,2)=2*steps
 end if
 if(mode==3)return
 if(present(accelerations))then
  allocate(accelerations(size(steps),3))
  accelerations(:,1)=3*steps
  accelerations(:,2)=4*steps
  accelerations(:,3)=5*steps
 end if
end subroutine
'''


class JointOwnedOutputTests(unittest.TestCase):
    setup_fixture = fixture.OwnedArrayOutputTests.setup_fixture
    emit = fixture.OwnedArrayOutputTests.emit
    python_outputs = fixture.OwnedArrayOutputTests.python_outputs

    def setUp(self):
        fixture.OwnedArrayOutputTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine,build,shifted,path',
            'public :: counter,initialize,push,query,combine,build,shifted,path,derivatives')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        original=self.bridge['entries'][-1]
        policy=self.config['subroutines']['path']
        for name,full in (('path_only',False),('path_full',True)):
            entry=copy.deepcopy(original);entry.update(name=name,target='derivatives')
            cfg=copy.deepcopy(policy);cfg['symbol']='example_'+name
            if full:
                entry['output_capacity']={}
                for arg,width in (('rates',2),('accelerations',3)):
                    entry['shapes'][arg]=[arg+'_rows',arg+'_cols']
                    entry['argument_docs'][arg]='numeric result; unreadable on error'
                    sizes=['used_'+arg+'_rows','used_'+arg+'_cols']
                    entry['argument_docs'].update({s:'returned extent' for s in sizes})
                    entry['output_capacity'][arg]=dict(sizes=sizes,allow_unallocated=False)
                    self.config['argument_docs'].update({arg+'_rows':'row capacity',arg+'_cols':'column capacity'})
                    self.policy['array_groups']['optional']['output_dimensions'].setdefault(name,{}).update(
                        {arg+'_rows':0,arg+'_cols':width})
            else:
                entry['omit_optional']=dict(rates='Derivative outputs are not requested.',
                                           accelerations='Derivative outputs are not requested.')
            cfg.update(shapes=entry['shapes'],argument_docs=entry['argument_docs'])
            cfg['dimensions']=[dict(name=d,minimum=0) for dims in entry['shapes'].values() for d in dims]
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=cfg
        self.emit()

    def test_joint_output_policy_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        self.bridge['entries'][-1]['output_capacity'].pop('rates')
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][-1]['output_capacity']['rates']['allow_unallocated']=True
        # Existing capacity policy determines allocation requirements; do not
        # silently infer a native success contract from conditional prose.
        self.emit()
        self.bridge=baseline;self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script=fixture.PYTHON+'''
hs=[api.counter_create().outputs['handle'] for _ in range(5)]
state,source,a,b,extra=hs
try:
 for h,v in zip(hs,[10,3,70,80,90]):assert api.initialize(h,v).status==0
 kwargs=dict(rates_rows=2,accelerations_rows=2)
 r=api.path_full(state,[source],[1,2],[a,b,extra],0,**kwargs)
 assert r.status==0 and r.outputs['used']==2
 np=__import__('numpy')
 np.testing.assert_array_equal(r.outputs['rates'],[[1,2],[2,4]])
 np.testing.assert_array_equal(r.outputs['accelerations'],[[3,4,5],[6,8,10]])
 assert [position(h) for h in hs]==[12,3,4,5,90]
 for changes in (dict(rates_rows=1),dict(accelerations_rows=1)):
  r=api.path_full(state,[source],[3,4],[a,b],0,**dict(kwargs,**changes))
  assert r.status==9 and r.outputs['used']==2,(r.status,r.outputs)
  assert [position(h) for h in hs]==[12,3,4,5,90]
 r=api.path_full(state,[source],[3,4],[a],0,**kwargs)
 assert r.status==9 and position(state)==12 and position(a)==4
 for mode,status in ((1,5),(2,9),(3,9)):
  assert api.path_full(state,[source],[3,4],[a,b],mode,**kwargs).status==status
  assert [position(h) for h in hs]==[12,3,4,5,90]
 assert api.path_only(state,[source],[3,4],[a,b],0).status==0
 assert [position(h) for h in hs]==[14,3,6,7,90]
 assert api.path_full(state,[],[],[],0,rates_rows=0,accelerations_rows=0).status==0
finally:
 for h in hs:h.close()
'''
        (self.root/'check.py').write_text(script,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(handle='&state',state='state',start='10',status='&status',position='&position',checksum='&checksum',
                source_values='inputs',steps='steps',values='slots',mode='0',used='&used',m='1',n='2',p='2',
                rates_rows='2',rates_cols='2',accelerations_rows='2',accelerations_cols='3',rates='rates',accelerations='accelerations',
                used_rates_rows='&rr',used_rates_cols='&rc',used_accelerations_rows='&ar',used_accelerations_cols='&ac')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=self.root/'client.c'
        client.write_text('\n'.join(['#include "adapter.h"','int main(void){',
            'void *state=0,*source=0,*a=0,*b=0;int status,used,rr,rc,ar,ac,position;double checksum,steps[2]={1,2},rates[4],accelerations[6];',
            call('counter_create'),call('initialize'),call('counter_create',handle='&source'),call('initialize',state='source',start='3'),
            call('counter_create',handle='&a'),call('counter_create',handle='&b'),
            'void *inputs[1]={source},*slots[2]={a,b};',call('path_full'),
            'if(status||used!=2||rr!=2||ar!=2||rc!=2||ac!=3||rates[3]!=4)return 1;',
            call('path_full',rates_rows='1'),'if(status!=9)return 2;',call('query'),
            'if(status||position!=12)return 3;',call('counter_destroy',handle='&a'),call('counter_destroy',handle='&b'),
            call('counter_destroy',handle='&source'),call('counter_destroy'),'return 0;}'])+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     client,library,'-o',executable],folder);run([executable],folder)
