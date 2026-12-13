# SPDX-License-Identifier: MIT
"""Variable-length callback results have scoped borrowed storage and private copies."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


SOURCE = '''module original
use iso_c_binding,only:c_double
implicit none
private
public::apply_required,apply_optional
abstract interface
 function mapping(x,first,second) result(values)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! unrestricted input vector
  real(c_double),intent(in)::first !! first scalar parameter
  real(c_double),intent(in)::second !! second scalar parameter
  real(c_double),allocatable::values(:)
 end function
end interface
contains
recursive function apply_required(x,func,status) result(values)
 real(c_double),intent(in)::x(:) !! input vector, possibly empty
 procedure(mapping)::func !! synchronous mapping
 integer,intent(out)::status !! zero native completion
 real(c_double),allocatable::values(:),a(:),b(:)
 a=func(x,2d0,4d0)
 b=func(x(size(x):1:-1),3d0,5d0)
 values=[a,b]
 status=0
end function
recursive function apply_optional(x,func,status) result(values)
 real(c_double),intent(in)::x(:) !! input vector
 procedure(mapping),optional::func !! optional native mapping, promoted in the bridge
 integer,intent(out)::status !! zero native completion
 real(c_double),allocatable::values(:)
 if(present(func))then
  values=apply_required(x,func,status)
 else
  values=x
  status=0
 end if
end function
end module
'''


class BorrowedVectorTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp
    python_outputs = _Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90'
        self.native.write_text(SOURCE,encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={}
        self.config['argument_docs']=dict(n='input length',p='output capacity')
        for optional in (False,True):
            name='apply_optional' if optional else 'apply_required'
            docs=dict(x='input vector',func='variable-length mapping',values='output buffer',
                      status='native completion',used='required output extent')
            entry=dict(name=name,target=name,description='Concatenate two callback results.',
                shapes=dict(x=['n'],values=['p']),result_argument='values',
                result_capacity=dict(sizes=['used'],allow_unallocated=False),argument_docs=docs,
                callback_adapters=dict(func=dict(source='native.f90',module='original',interface='mapping',
                    mode='borrowed_vector_function',lifetime='call',promote_optional=optional)))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for d in ('n','p')],shapes=entry['shapes'],
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=dict(docs,context='borrowed context'),
                callbacks=dict(func=dict(interface='fb_borrowed_real_vector',
                    signature='real_vector_and_two_reals_to_allocated_vector',context='context',error_status=66)))
        self.policy['array_groups']['optional']['output_dimensions']={n:dict(p=0) for n in self.config['subroutines']}
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_validation(self):
        self.assertEqual(self.emit(),self.emit())
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for changes in (dict(lifetime='retained'),dict(promote_optional=True),dict(interface='absent'),
                        dict(source=None),dict(extra=1)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['func'].update(changes)
            with self.assertRaises((ValueError,TypeError)):self.emit()
        self.bridge=baseline
        for source in (SOURCE.replace('function mapping','pure function mapping'),
                SOURCE.replace('intent(in)::x(:)','intent(inout)::x(:)'),
                SOURCE.replace('allocatable::values(:)','pointer::values(:)'),
                SOURCE.replace('intent(in)::x(:)','intent(in)::x(:,:)'),
                SOURCE.replace('procedure(mapping)::func','procedure(mapping),pointer::func')):
            self.native.write_text(source,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(SOURCE,encoding='ascii');self.emit()
        bad=copy.deepcopy(self.config)
        bad['subroutines']['apply_required']['callbacks']['func']['error_status']=0
        with self.assertRaises(ValueError):generate.generate(bad,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
            values=dict(n='2',p='6',x='x',func='mapping',context='&context',status='&status',used='&used',values='values')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client='''#include "adapter.h"
#include <stddef.h>
struct state {int mode,calls;double data[3];};
static int mapping(int n,const double*x,double first,double second,int*count,const double**values,void*p){
 struct state*c=(struct state*)p;c->calls++;
 c->data[0]=(n?x[0]:0)+first;c->data[1]=second;c->data[2]=9;
 *count=3;*values=c->data;
 if(c->mode==1)return 17;
 if(c->mode==2)*count=-1;
 if(c->mode==3){*count=1;*values=NULL;}
 if(c->mode==4){*count=0;*values=NULL;}
 return 0;
}
int main(void){
 struct state context={0,0,{0,0,0}};int status=-1,used=-1;
 double x[2]={1,2},values[6]={777,777,777,777,777,777};
'''+call('apply_required')+'''
 if(status || used!=6 || context.calls!=2 || values[0]!=3 || values[1]!=4 || values[3]!=5)return 1;
 for(int mode=1;mode<=3;mode++){
  context.mode=mode;context.calls=0;for(int i=0;i<6;i++)values[i]=777;
'''+call('apply_optional')+'''
  if(status!=66 || context.calls!=1 || values[0]!=777 || values[5]!=777)return 2;
 }
 context.mode=4;context.calls=0;
'''+call('apply_required',p='0')+'''
 if(status || used || context.calls!=2)return 3;
 return 0;
}
'''
        (self.root/'client.c').write_text(client,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for name in ('apply_required','apply_optional'):
 method=getattr(api,name)
 seen=[]
 def function(x,first,second):
  assert not x.flags.writeable
  seen.append(x.copy())
  return np.r_[x*first,second].astype('>f8')[::-1]
 r=method([1,2],function,p=6)
 assert r.status==0 and r.outputs['used']==6
 np.testing.assert_array_equal(r.outputs['values'],[4,4,2,5,3,6])
 assert len(seen)==2
 assert method([],lambda x,a,b:[a,b,8],p=6).status==0
 assert method([1,2],lambda *args:[],p=0).status==0
 r=method([1,2],lambda *args:np.arange(10.),p=1)
 assert r.status==9 and r.outputs['used']==20
 marker=KeyboardInterrupt('callback marker')
 def fail(*args):raise marker
 out=np.full(6,777.)
 try:method([1,2],fail,p=6,out={'values':out})
 except KeyboardInterrupt as error:assert error is marker
 else:raise AssertionError('lost exception')
 np.testing.assert_array_equal(out,777)
 for value in (1.,[1j],['bad'],np.zeros((1,1))):
  try:method([1,2],lambda *args:value,p=6)
  except TypeError:pass
  else:raise AssertionError('invalid result accepted')
 huge=np.broadcast_to(0.,(2**31,))
 try:method([1,2],lambda *args:huge,p=0)
 except ValueError:pass
 else:raise AssertionError('oversized result accepted')
 def nested(x,a,b):
  assert api.apply_required([],lambda *args:[],p=0).status==0
  return [a,b]
 assert method([1,2],nested,p=4).status==0
 def work(i):return method([i],lambda x,a,b:np.r_[x,a,b],p=6)
 with ThreadPoolExecutor(max_workers=4) as pool:
  for i,r in enumerate(pool.map(work,range(12))):
   assert r.status==0
   np.testing.assert_array_equal(r.outputs['values'],[i,2,4,i,3,5])
'''


if __name__=='__main__':
    unittest.main()
