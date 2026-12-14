# SPDX-License-Identifier: MIT
"""Per-lane native status and logical fields without an aggregate native status."""
import copy
import os
import re
import shutil
import unittest
import test_forward_record_arrays as fixture
from test_generator import run
import generate


class LaneRecordTests(unittest.TestCase):
    setup_fixture=fixture.RecordArrayTests.setup_fixture
    python_outputs=fixture.RecordArrayTests.python_outputs
    emit=fixture.RecordArrayTests.emit

    def setUp(self):
        fixture.RecordArrayTests.setUp(self)
        start=fixture.NATIVE.index('recursive function evaluate')
        end=fixture.NATIVE.index('end function',start)+len('end function')
        body=fixture.NATIVE[start:end]
        body=body.replace('evaluate(n,mode,status)','evaluate(n,mode)')
        body=body.replace('integer,intent(out),optional::status\n','')
        body='\n'.join(line for line in body.splitlines() if 'present(status)' not in line)
        body=body.replace('end do','''end do
if(mode==2)then
 values%code=-5
 values%ok=.false.
end if''')
        body=body.replace(' values(i-3)%index=i',
            ' values(i-3)%code=merge(0,-2,mod(i,2)==0)\n'
            ' values(i-3)%ok=values(i-3)%code==0\n values(i-3)%index=i')
        source=fixture.NATIVE[:start]+body+fixture.NATIVE[end:]
        source=source.replace(' integer::index=0',
            ' integer::code=0\n logical::ok=.false.\n integer::index=0')
        self.native.write_text(source,encoding='ascii')
        self.bridge['entries']=self.bridge['entries'][:1]
        self.config['subroutines']={'evaluate':self.config['subroutines']['evaluate']}
        self.policy['array_groups']['optional']['output_dimensions'].pop('layout')
        entry=self.bridge['entries'][0]
        entry['shapes'].update(codes=['s'],accepted=['t'])
        entry['argument_docs'].update(codes='per-lane numerical status',accepted='encoded native success flag')
        record=entry['result_record']
        record['transport_status']=True
        record['fields'].update({name:dict(argument=argument,sizes=[],allow_unallocated=False)
            for name,argument in (('code','codes'),('ok','accepted'))})
        record['field_encodings']={'ok':{'false':-3,'true':7}}
        policy=self.config['subroutines']['evaluate']
        policy['recursive_adapter']=True
        policy['shapes']=copy.deepcopy(entry['shapes'])
        policy['dimensions'] += [dict(name=name,minimum=0) for name in ('s','t')]
        policy['argument_docs'].update(entry['argument_docs'])
        self.config['argument_docs'].update(s='status capacity',t='logical capacity')
        self.policy['array_groups']['optional']['output_dimensions']['evaluate'].update(s=0,t=0)
        self.emit()

    def test_explicit_transport_review_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        base=copy.deepcopy(self.bridge)
        mutations=[lambda p:p.pop('transport_status'),
            lambda p:p.update(transport_status=False),lambda p:p.update(transport_status=1),
            lambda p:p.update(transport_status=None),lambda p:p.update(status='code'),
            lambda p:p.pop('array_size'),lambda p:p.update(status_output='lane_status')]
        for mutation in mutations:
            self.bridge=copy.deepcopy(base)
            mutation(self.bridge['entries'][0]['result_record'])
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        original=self.native.read_text()
        self.native.write_text(original.replace('evaluate(n,mode)','evaluate(n,mode,status)').replace(
            'integer,intent(in)::n,mode','integer,intent(in)::n,mode\ninteger,intent(out)::status'))
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(original.replace('logical::ok=.false.',"character(len=3)::ok='yes'"))
        self.bridge['entries'][0]['result_record']['field_encodings']['ok']={'choices':{'yes':7}}
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python_lane_status_and_capacity_rollback(self):
        outputs=self.emit()
        outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        params=re.search(r'void example_evaluate\(([^;]+)\);',(self.root/'adapter.h').read_text())[1]
        values=dict(p='4',q='4',r='4',s='4',t='capacity',n='3',mode='0',indices='indices',
            values='values',waves='waves',codes='codes',accepted='accepted',used='&used',status='&status')
        call='example_evaluate('+','.join(values[n] for n in re.findall(r'\barg_(\w+)\b',params))+');'
        client=self.root/'client.c';client.write_text(CLIENT.replace('CALL',call),encoding='ascii')
        script=self.root/'check.py';script.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized',['-O3'])):
            directory=self.root/label;directory.mkdir()
            library=directory/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],directory)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=directory/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,client,library,'-o',executable],directory)
                run([executable],directory)
            run(['python',script,self.root/'python',library],directory)


CLIENT='''#include "adapter.h"
#include <stdio.h>
int main(void){
int used,status,indices[5],codes[5],accepted[5];double values[5],waves[10];
for(int capacity=2;capacity<=4;capacity+=2){
for(int i=0;i<10;i++)waves[i]=777;
indices[4]=123;codes[4]=234;accepted[capacity]=345;
CALL
if(used!=3 || indices[4]!=123 || codes[4]!=234 || accepted[capacity]!=345){
 fprintf(stderr,"metadata/canary: capacity=%d status=%d used=%d i=%d c=%d a=%d\\n",
 capacity,status,used,indices[4],codes[4],accepted[capacity]);return 1;}
if(capacity==2){
 if(status!=9 || indices[0] || codes[0] || accepted[0] || values[0] || waves[0]!=777){
  fprintf(stderr,"rollback: status=%d i=%d c=%d a=%d v=%g w=%g\\n",
  status,indices[0],codes[0],accepted[0],values[0],waves[0]);return 2;}
}else{
 if(status){fprintf(stderr,"success status=%d\\n",status);return 3;}
 for(int i=0;i<3;i++)if(codes[i]!=(i%2?0:-2) || accepted[i]!=(i%2?7:-3)){
  fprintf(stderr,"lane %d code=%d accepted=%d\\n",i,codes[i],accepted[i]);return 4;}
}
}return 0;}
'''

PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(n):
 r=api.evaluate(n,0,p=n,q=n,r=n,s=n,t=n)
 assert r.status==0 and r.outputs['used']==n
 np.testing.assert_array_equal(r.outputs['codes'],np.where(np.arange(n)%2,0,-2))
 np.testing.assert_array_equal(r.outputs['accepted'],np.where(np.arange(n)%2,7,-3))
 return True
for n in (0,1,3,7):check(n)
for n,mode in ((-1,0),(4,1)):
 r=api.evaluate(n,mode,p=0,q=0,r=0,s=0,t=0)
 assert r.status==0 and r.outputs['used']==0
r=api.evaluate(3,2,p=3,q=3,r=3,s=3,t=3)
assert r.status==0 and r.outputs['used']==3
np.testing.assert_array_equal(r.outputs['codes'],-5)
np.testing.assert_array_equal(r.outputs['accepted'],-3)
for dimension in ('p','q','r','s','t'):
 sizes=dict(p=3,q=3,r=3,s=3,t=3);sizes[dimension]=2
 out=dict(indices=np.full(sizes['p'],123,dtype=np.intc),
          values=np.full(sizes['q'],123.,dtype=np.float64),
          waves=np.full(sizes['r'],777+888j,dtype=np.complex128),
          codes=np.full(sizes['s'],123,dtype=np.intc),
          accepted=np.full(sizes['t'],123,dtype=np.intc))
 r=api.evaluate(3,0,out=out,**sizes)
 assert r.status==9 and r.outputs['used']==3
 for name in ('indices','values','codes','accepted'):
  np.testing.assert_array_equal(r.outputs[name],0)
 np.testing.assert_array_equal(r.outputs['waves'],777+888j)
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,[0,1,3,7]*4))
'''
