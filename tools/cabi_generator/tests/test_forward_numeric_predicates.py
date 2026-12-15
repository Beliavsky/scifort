# SPDX-License-Identifier: MIT
"""Mixed scalar/array stop predicates retain numerical stops and roll back foreign failures."""
import copy
import os
import re
import shutil
import unittest
import forward_numeric_predicates as helper
import generate
import test_forward_owned_results as fixture
from test_generator import run

INTERFACE='''abstract interface
 logical function monitor(x,f,cost,nit,nfev) result(stop)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double),intent(in)::f(:) !! independent residual vector
  real(c_double),intent(in)::cost !! current cost
  integer,intent(in)::nit,nfev !! iteration/evaluation counts
 end function
end interface
'''

FUNCTION='''recursive function build_monitor(x,callback) result(out)
 real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
 procedure(monitor),optional::callback !! iteration notification/stop test
 type(counter)::out
 real(c_double)::f(size(x)+1),cost
 logical::stop
 integer::i
 f=2
 cost=sum(f*f)/2
 stop=.false.
 do i=1,2
  if(present(callback))stop=callback(x,f,cost,i,i+3)
  if(stop)exit
 end do
 out%position=int(sum(x))
 if(stop)out%position=-1
 out%storage%data=x
 out%result_status=0
end function
'''


class NumericPredicateTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        text=self.text.replace('build,shifted','build,shifted,build_monitor',1)
        text=text.replace('type :: payload',INTERFACE+'type :: payload')
        text=text.rsplit('end module',1)[0]+FUNCTION+'end module\n'
        self.native.write_text(text,encoding='ascii')
        for optional,failure in ((True,True),(False,False)):
            name='observe_optional' if optional else 'observe_required'
            rule=dict(source='native.f90',module='original',interface='monitor',mode='numeric_predicate',
                capture_status=True,failure_result=failure,lifetime='call',arguments=[
                    dict(category=c,rank=r,intent='in') for c,r in
                    (('real',1),('real',1),('real',0),('integer',0),('integer',0))],
                **({'preserve_optional':True} if optional else {'promote_optional':True}))
            docs=dict(x='point vector',callback='iteration stop predicate',destination='live result destination',
                      status='zero transport success; invalid 9; foreign failure 8')
            self.bridge['entries'].append(dict(name=name,target='build_monitor',shapes=dict(x=['n']),
                description='Retain numerical stop outcomes and capture callback failures.',argument_docs=docs,
                owned_result=dict(argument='destination',type='counter',completion=dict(component='result_status')),
                callback_adapters=dict(callback=rule)))
            policy=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Observe mixed numeric iteration information.',argument_docs=dict(docs,context='borrowed context'),
                opaque_handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy')),
                callback_input_handles=['destination'],callbacks=dict(callback=dict(
                    interface=helper.interface_name(rule),signature='arrays_to_arrays',
                    arguments=helper.transport_arguments(rule),context='context',error_status=8,
                    native_status_argument='fb_native_status')))
            if optional:policy['nullable_callbacks']=['callback']
            self.config['subroutines'][name]=policy
        self.emit()

    def test_schema_and_reproducibility(self):
        outputs=self.emit();self.assertEqual(outputs,self.emit())
        self.assertIn('[a3],[a4],[a5]',outputs[self.source])
        baseline=copy.deepcopy(self.bridge)
        for update in (dict(failure_result=1),dict(capture_status=False),dict(interface='missing')):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['callback_adapters']['callback'].update(update)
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
            values=dict(handle='&handle',state='handle',destination='handle',status='&status',n='2',x='x',
                        callback='monitor',context='&mode',position='&position',checksum='&checksum')
            return 'example_'+name+'('+','.join(values[arg] for arg in names)+');'
        client=['#include "adapter.h"',
            'static int monitor(int nx,const double*x,int nf,const double*f,int nc,const double*cost,',
            'int ni,const int*nit,int ne,const int*nfev,int nd,int*decision,void*context){',
            'int mode=*(int*)context;',
            'if(nx!=2||nf!=3||nc!=1||ni!=1||ne!=1||nd!=1){return 17;}',
            'if(x[0]!=1||f[0]!=2||cost[0]!=6||nfev[0]!=nit[0]+3){return 18;}',
            'decision[0]=mode;return mode==3?19:0;}',
            'int main(void){void*handle=0;int status=0,mode=0,position=0;',
            'double x[2]={1,2},checksum=0;',call('counter_create'),'if(status){return 1;}',
            call('observe_required'),call('query'),'if(status||position!=3){return 2;}',
            'mode=1;',call('observe_required'),call('query'),'if(status||position!=-1){return 3;}',
            'mode=2;',call('observe_required'),'if(status!=9){return 4;}',call('query'),
            'if(status||position!=-1||checksum!=3){return 5;}',
            'mode=3;',call('observe_required'),'if(status!=8){return 6;}',call('query'),
            'if(status||position!=-1||checksum!=3){return 7;}',call('counter_destroy'),
            'if(status||handle){return 8;}return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-frecursive','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,
                     self.root/'client.c',library,'-o',executable],folder)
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
  for name in ('observe_optional','observe_required'):
   method=getattr(api,name);seen=[]
   def predicate(x,f,cost,nit,nfev):
    assert all(not a.flags.writeable for a in (x,f,cost,nit,nfev))
    assert f.size==x.size+1 and cost.shape==(1,) and nit.dtype==np.dtype(np.intc)
    assert cost[0]==6 and nfev[0]==nit[0]+3
    seen.append(int(nit[0]));return np.array([0],np.intc)
   assert method([1.,2.],callback=predicate,destination=h).status==0
   assert seen==[1,2] and api.query(h).outputs['position']==3
   assert method([1.,2.],callback=lambda *a:np.array([1],np.intc),destination=h).status==0
   assert api.query(h).outputs['position']==-1
   for code in (-1,2):
    assert method([1.,2.],callback=lambda *a:np.array([code],np.intc),destination=h).status==9
    assert api.query(h).outputs['position']==-1
   error=KeyboardInterrupt('exact mixed predicate exception');seen.clear()
   def fail(*a):seen.append(1);raise error
   try:method([1.,2.],callback=fail,destination=h)
   except KeyboardInterrupt as caught:assert caught is error
   else:raise AssertionError('predicate exception lost')
   assert seen==[1] and api.query(h).outputs['position']==-1
  def nested(x,f,cost,nit,nfev):
   assert api.observe_optional(x,callback=None,destination=other).status==0
   return np.array([0],np.intc)
  assert api.observe_required([1.,2.],callback=nested,destination=h).status==0
  assert api.observe_optional([],callback=None,destination=h).status==0
  assert api.query(h).outputs['checksum']==0
 finally:h.close();other.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(12)))
'''
