# SPDX-License-Identifier: MIT
"""Record stop callbacks retain presence, stop semantics and foreign-call errors."""
import copy
import os
import re
import shutil
import subprocess
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import forward_record_callbacks
import generate


SOURCE='''module record_types
use iso_c_binding,only:c_double
implicit none
private
public::packet
type::packet
 real(c_double)::x=0,width=0
 integer::iteration=0,code=0
 logical::done=.false.
end type
end module
module callback_types
use record_types,only:local_packet=>packet
implicit none
abstract interface
 subroutine observer(state,stop)
  import local_packet
  implicit none
  type(local_packet),intent(in)::state !! current iteration record
  logical,intent(out)::stop !! requested termination
 end subroutine
end interface
end module
module original
use iso_c_binding,only:c_double
use record_types,only:packet
use callback_types,only:visit=>observer
implicit none
private
public::evaluate,optional
contains
recursive subroutine evaluate(limit,value,count,code,callback)
integer,intent(in)::limit !! last iteration index, >=0
real(c_double),intent(out)::value !! last accepted index
integer,intent(out)::count,code !! callback count and native completion code
procedure(visit)::callback !! required iteration callback
type(packet)::state
logical::stop
integer::i
value=-1
count=0
code=-5
if(limit<0)return
code=0
do i=0,limit
 state%x=real(i,c_double)
 state%width=real(limit-i,c_double)
 state%iteration=i
 state%code=42
 state%done=i==limit
 count=count+1
 call callback(state,stop)
 if(stop)then
  code=-4
  return
 end if
 value=real(i,c_double)
end do
end subroutine
recursive subroutine optional(limit,value,count,code,callback)
integer,intent(in)::limit !! last iteration index, >=0
real(c_double),intent(out)::value !! last accepted index
integer,intent(out)::count,code !! callback count and native completion code
procedure(visit),optional::callback !! optional iteration callback
if(present(callback))then
 call evaluate(limit,value,count,code,callback)
else
 value=real(limit,c_double)
 count=0
 code=0
end if
end subroutine
end module
'''


class RecordCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
        self.rule=dict(source='native.f90',module='callback_types',interface='observer',
            mode='record_stop_subroutine',lifetime='call',record=dict(source='native.f90',
                module='record_types',type='packet',real_fields=['x','width'],
                integer_fields=['iteration','code'],logical_fields={'done':dict(false=-(2**31),true=7)}))
        paired,_,_=forward_record_callbacks.names(self.rule)
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config.update(subroutines={},argument_docs={})
        records=[dict(category='real',rank=1,intent='in'),
                 dict(category='integer',rank=1,intent='in'),dict(category='real',rank=1,intent='out')]
        for name in ('evaluate','optional'):
            docs=dict(limit='last iteration index',value='last accepted index',count='callback count',
                      code='native completion code',callback='borrowed iteration callback',status='transport status')
            self.bridge['entries'].append(dict(name=name,target=name,shapes={},
                description='Forward a reviewed iteration record.',argument_docs=docs,
                callback_adapters=dict(callback=copy.deepcopy(self.rule))))
            abi=dict(symbol='example_'+name+('_visit' if name=='optional' else ''),dimensions=[],shapes={},scalar_only=True,
                status_argument='status',invalid_status=9,recursive_adapter=True,shape_contract=True,
                description='Forward iteration records.',argument_docs=dict(docs,context='borrowed context'),
                callbacks=dict(callback=dict(interface=paired,signature='arrays_to_arrays',
                    context='context',error_status=8,native_status_argument='fb_native_status',arguments=records)))
            if name=='optional':abi['nullable_callbacks']=['callback']
            self.config['subroutines'][name]=abi

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_review_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        generate.generate(self.config,self.root)
        original=copy.deepcopy(self.bridge)
        for mutation in (dict(lifetime='retained'),dict(interface='missing'),dict(module='original')):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['callback_adapters']['callback'].update(mutation)
            with self.assertRaises(ValueError):self.emit()
        for field,value in (('real_fields',['x']),('integer_fields',['iteration','code','x']),
                            ('logical_fields',{'done':dict(false=0,true=0)}),('type','missing')):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['callback_adapters']['callback']['record'][field]=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        for text in (SOURCE.replace('logical,intent(out)::stop','integer,intent(out)::stop'),
                     SOURCE.replace('type(local_packet),intent(in)','type(local_packet),intent(inout)'),
                     SOURCE.replace('real(c_double)::x=0,width=0','real(c_double),pointer::x,width'),
                     SOURCE.replace('type::packet','type,private::packet')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii')

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.emit();outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        parameters=re.search(r'void example_evaluate\(([^;]+)\);',header)[1]
        values=dict(limit='5',value='&value',count='&count',code='&code',callback='observer',
                    context='&stop_at',status='&status')
        call='example_evaluate('+','.join(values[n]
            for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
        client=CLIENT.replace('CALL',call)
        client=client.replace('OPTIONAL_NULL',call.replace('example_evaluate','example_optional_visit').replace('observer','NULL'))
        client=client.replace('REQUIRED_NULL',call.replace('observer','NULL'))
        (self.root/'client.c').write_text(client,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            directory=self.root/label;directory.mkdir()
            library=directory/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],directory)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                target=directory/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',target],directory)
                result=subprocess.run([str(target)],cwd=directory,capture_output=True,text=True)
                self.assertEqual(result.returncode,0,
                    f'{target}: {result.returncode:#x}\n{result.stdout}\n{result.stderr}')
            run(['python',self.root/'check.py',self.root/'python',library],directory)


CLIENT='''#include "adapter.h"
#include <stddef.h>
#include <limits.h>
#include <stdio.h>
static int observer(int nr,const double *reals,int ni,const int *integers,
 int nd,double *decision,void *context){
 if(nr!=2 || ni!=3 || nd!=1 || integers[1]!=42)return 1;
 if(reals[0]!=integers[0] || reals[1]!=5-integers[0])return 2;
 if(integers[2]!=(integers[0]==5?7:INT_MIN))return 3;
 if(*(int*)context==-2)return 17;
 if(*(int*)context==-3){decision[0]=2.;return 0;}
 decision[0]=integers[0]==*(int*)context?1.:0.;return 0;
}
int main(void){double value;int count,code,status,stop_at=2;
CALL
if(status || code!=-4 || count!=3 || value!=1.){
 fprintf(stderr,"stop: status=%d code=%d count=%d value=%g\\n",status,code,count,value);return 1;}
stop_at=-1;
CALL
if(status || code || count!=6 || value!=5.){
 fprintf(stderr,"complete: status=%d code=%d count=%d value=%g\\n",status,code,count,value);return 2;}
value=-71.;count=-72;code=-73;stop_at=-2;
CALL
if(status!=8 || value!=-71. || count!=-72 || code!=-73)return 3;
stop_at=-3;
CALL
if(status!=9)return 4;
OPTIONAL_NULL
if(status || count || value!=5. || code)return 5;
value=-71.;count=-72;code=-73;
REQUIRED_NULL
if(status!=9 || value!=-71. || count!=-72 || code!=-73)return 6;
return 0;}
'''

PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(stop_at):
 seen=[]
 def observer(reals,integers):
  assert not reals.flags.writeable and not integers.flags.writeable
  i=integers[0];seen.append((reals.copy(),integers.copy()))
  np.testing.assert_array_equal(reals,[i,5-i])
  np.testing.assert_array_equal(integers,[i,42,7 if i==5 else -2147483648])
  return np.array([float(i==stop_at)])
 r=api.evaluate(5,observer)
 assert r.status==0
 stop=0<=stop_at<=5
 assert r.outputs['code']==(-4 if stop else 0)
 assert r.outputs['count']==(stop_at+1 if stop else 6)
 assert r.outputs['value']==(stop_at-1 if stop else 5)
 assert len(seen)==r.outputs['count']
 return True
for i in (-1,0,2,5):check(i)
r=api.optional(5,None);assert r.status==0 and r.outputs['count']==0 and r.outputs['value']==5
assert api.optional(5,lambda r,i:np.array([1.])).outputs['code']==-4
for value in (-1.,2.,np.nan,np.inf):
 r=api.evaluate(5,lambda r,i:np.array([value]))
 assert r.status==9
class Failure(BaseException):pass
error=Failure('record callback')
def fail(*args):raise error
try:api.evaluate(5,fail)
except Failure as caught:assert caught is error
else:raise AssertionError('callback exception lost')
def nested(r,i):
 assert api.optional(2,None).status==0
 return np.array([0.])
assert api.evaluate(5,nested).status==0
with ThreadPoolExecutor(max_workers=4) as pool:assert all(pool.map(check,[-1,0,2,5]*8))
'''

del _Fixture
