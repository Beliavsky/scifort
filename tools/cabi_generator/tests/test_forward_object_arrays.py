# SPDX-License-Identifier: MIT
"""Borrowed handle lists snapshot to native arrays, without exposing type layout."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_results as fixture
from test_generator import run
import generate


EXTRA = '''
recursive function combine_values(items,mode,weights,status) result(out)
 type(counter),intent(in)::items(:) !! shape (n); immutable counter values
 integer,intent(in)::mode !! nonzero requests native failure
 real(c_double),intent(in),optional::weights(:) !! shape (n); optional weights
 integer,intent(out),optional::status !! native completion
 type(counter)::out
 real(c_double)::total,weight
 integer::i
 out%position=-999
 out%result_status=1
 if(present(status))status=5
 if(mode/=0)return
 if(present(weights))then
  if(size(weights)/=size(items))return
 end if
 total=0
 do i=1,size(items)
  weight=1
  if(present(weights))weight=weights(i)
  total=total+weight*items(i)%position
 end do
 out%position=int(total)
 out%storage%data=[total]
 out%result_status=0
 if(present(status))status=0
end function
recursive function collect_values(items) result(values)
 type(counter),intent(in)::items(:) !! shape (n); immutable counter values
 real(c_double),allocatable::values(:)
 integer::i
 values=[(real(items(i)%position,c_double),i=1,size(items))]
end function
recursive function add_selected(source,items,mode,weights,status) result(out)
 type(counter),intent(in)::source !! scalar immutable value
 type(counter),intent(in)::items(:) !! shape (n); immutable counter values
 integer,intent(in)::mode !! native failure selector
 real(c_double),intent(in),optional::weights(:) !! shape (n); optional weights
 integer,intent(out),optional::status !! native completion
 type(counter)::out
 out=combine_values(items,mode,weights,status)
 if(out%result_status/=0)return
 out%position=out%position+source%position
 out%storage%data=[real(out%position,c_double)]
end function
'''


class ObjectArrayTests(unittest.TestCase):
    setup_fixture = fixture.OwnedResultTests.setup_fixture
    emit = fixture.OwnedResultTests.emit
    python_outputs = fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text = self.text.replace('public :: counter,initialize,push,query,combine,build,shifted',
            'public :: counter,initialize,push,query,combine,build,shifted\n'
            'public :: combine_values,collect_values,add_selected')
        self.text = self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        self.config['argument_docs'].update(n='input handle count',q='weight extent',p='result capacity')
        for name in ('combine_values','collect_values','add_selected'):
            shapes=dict(items=['n']);docs=dict(items='borrowed immutable counters',status='native or transport status')
            entry=dict(name=name,target=name,shapes=shapes,description='Snapshot reviewed native value arrays.',
                argument_docs=docs,owned_array_arguments=dict(items=dict(type='counter',access='snapshot')))
            handles={}
            if name=='collect_values':
                shapes['values']=['p'];docs.update(values='counter positions',used='result extent')
                entry.update(result_argument='values',result_capacity=dict(sizes=['used'],allow_unallocated=False))
            else:
                shapes['weights']=['q'];docs.update(mode='failure selector',weights='optional paired weights',
                    destination='distinct owning output box')
                entry['owned_result']=dict(argument='destination',type='counter',completion=dict(method='code'))
                handles['destination']=dict(type='counter',release_symbol='example_counter_destroy')
                if name=='add_selected':
                    entry['owned_arguments']=dict(source=dict(type='counter',access='read'))
                    docs['source']='immutable scalar counter';handles['source']=handles['destination']
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for v in shapes.values() for d in v],
                shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=dict(docs),
                borrowed_handle_arrays=dict(items=dict(type='counter',release_symbol='example_counter_destroy')))
            if handles:policy['opaque_handles']=handles
            if name!='collect_values':
                policy['optional_arrays']=dict(weights='has_weights');policy['argument_docs']['has_weights']='weight presence'
                self.policy['array_groups']['optional'].setdefault('dimension_defaults',{})[name]=dict(q=0)
            else:self.policy['array_groups']['optional']['output_dimensions'][name]=dict(p=0)
            self.bridge['entries'].append(entry);self.config['subroutines'][name]=policy
        self.emit()

    def test_policy_native_identity_and_shape_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        index=next(i for i,e in enumerate(self.bridge['entries']) if e['name']=='combine_values')
        for rule in ({},dict(items=dict(type='counter',access='read')),
                     dict(items=dict(type=[],access='snapshot')),
                     dict(items=dict(type='missing',access='snapshot')),
                     dict(items=dict(type='counter',access='snapshot',extra=True)),
                     dict(missing=dict(type='counter',access='snapshot'))):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][index]['owned_array_arguments']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('::items(:)','::items(:,:)'),
                     self.text.replace('type(counter),intent(in)::items','type(counter),intent(in),optional::items'),
                     self.text.replace('type(counter),intent(in)::items','type(counter),intent(inout)::items'),
                     self.text.replace('type(counter),intent(in)::items','type(payload),intent(in)::items'),
                     self.text.replace('type(counter),intent(in)::items','type(counter),pointer,intent(in)::items')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii')
        self.assertEqual(self.emit(),self.emit())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_snapshots(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            params=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&h',state='h',source='h',destination='out',start='3',items='items',n='2',
                q='0',weights='weights',has_weights='0',mode='0',status='&status',position='&position',
                checksum='&checksum',p='2',used='&used',values='values')
            values.update(changes);return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        lines=['#include "adapter.h"','int main(void){',
            'void *h=0,*out=0;void *items[2];int status,position,used;double checksum,weights[2]={2,3},values[2];',
            call('counter_create'),call('counter_create',handle='&out'),call('initialize'),
            'items[0]=h;items[1]=h;',call('combine_values'),'if(status)return 1;',
            call('query',state='out'),'if(status||position!=6)return 2;',
            call('add_selected'),'if(status)return 3;',call('query',state='out'),
            'if(status||position!=9)return 4;',call('combine_values',destination='h'),'if(status!=9)return 5;',
            'items[1]=0;',call('combine_values'),'if(status!=9)return 6;',
            call('query',state='out'),'if(status||position!=9)return 7;',
            'items[1]=h;',call('collect_values'),'if(status||used!=2||values[0]!=3||values[1]!=3)return 8;',
            call('collect_values',p='1'),'if(status!=9||used!=2)return 9;',
            call('combine_values',n='0'),'if(status)return 10;',call('query',state='out'),
            'if(status||position!=0)return 11;',call('counter_destroy'),call('counter_destroy',handle='&out'),
            'return 0;}']
        client=self.root/'client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,client,library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(i):
 a=api.counter_create().outputs['handle'];b=api.counter_create().outputs['handle']
 out=api.counter_create().outputs['handle'];foreign=api.other_create().outputs['handle']
 try:
  assert api.initialize(a,i+2).status==0 and api.initialize(b,4).status==0
  assert api.combine_values([a,b,a],0,destination=out).status==0
  want=2*(i+2)+4
  assert api.query(out).outputs['position']==want
  assert api.combine_values([a,b],1,destination=out).status==5
  assert api.query(out).outputs['position']==want
  assert api.combine_values([a,b],0,weights=[1],destination=out).status==5
  assert api.query(out).outputs['position']==want
  assert api.combine_values([a,b],0,weights=[2,3],destination=out).status==0
  assert api.query(out).outputs['position']==2*(i+2)+12
  assert api.combine_values([a,b],0,destination=a).status==9
  assert api.query(a).outputs['position']==i+2
  assert api.add_selected(a,[a,b],0,destination=out).status==0
  assert api.query(out).outputs['position']==2*(i+2)+4
  r=api.collect_values([a,b,a],p=4);assert r.status==0 and r.outputs['used']==3
  np.testing.assert_array_equal(r.outputs['values'],[i+2,4,i+2,0])
  assert api.collect_values([a,b],p=1).status==9
  assert api.collect_values([],p=0).status==0
  assert api.combine_values([],0,weights=[],destination=out).status==0
  assert api.query(out).outputs['position']==0
  for items in ([foreign],[None]):
   try:api.collect_values(items)
   except (ValueError,TypeError):pass
   else:raise AssertionError('invalid borrowed element accepted')
  b.close()
  try:api.collect_values([a,b])
  except ValueError:pass
  else:raise AssertionError('closed borrowed element accepted')
 finally:a.close();b.close();out.close();foreign.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
