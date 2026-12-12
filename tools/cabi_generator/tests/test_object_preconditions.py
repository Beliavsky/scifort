# SPDX-License-Identifier: MIT
"""Reject unsafe native array evaluation using reviewed object preconditions."""
import copy
import os
import shutil
import unittest
import test_forward_owned_results as fixture
import generate
from test_generator import run


EXTRA = """
recursive function prepared(self) result(out)
 class(counter),intent(in)::self !! unchanged caller value
 type(counter)::out
 out=self
 if(self%position<0)out%result_status=2
end function
recursive function unsafe(state) result(values)
 type(counter),intent(in)::state !! value requiring successful preparation
 real(c_double),allocatable::values(:)
 if(state%result_status/=0.or.state%position<0)return
 values=[real(state%position,c_double)]
end function
"""


class ObjectPreconditionTests(unittest.TestCase):
    setup_fixture = fixture.OwnedResultTests.setup_fixture
    emit = fixture.OwnedResultTests.emit
    python_outputs = fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('combine,build,shifted','combine,build,shifted,unsafe')
        self.text=self.text.replace('procedure,public::code,spawn','procedure,public::code,spawn,prepared')
        self.text=self.text.rsplit('end module',1)[0]+EXTRA+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        for name,completion in (('direct',dict(component='result_status')),
                ('evaluated',dict(evaluate=dict(method='prepared',completion=dict(method='code'))))):
            docs=dict(state='read-only native value',values='one value after successful preparation',status='native preparation or bridge error')
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(n=1)
            self.bridge['entries'].append(dict(name=name,target='unsafe',description='Safely evaluate an array result.',
                shapes=dict(values=['n']),argument_docs=docs,result_argument='values',
                owned_arguments=dict(state=dict(type='counter',access='read')),
                object_preconditions=dict(state=completion)))
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[dict(name='n',minimum=0)],
                shapes=dict(values=['n']),status_argument='status',invalid_status=9,shape_contract=True,
                recursive_adapter=True,description='Safely evaluate an array result.',argument_docs=docs,
                opaque_handles=dict(state=dict(type='counter',release_symbol='example_counter_destroy')))
        self.emit()

    def test_schema_and_native_signature_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        for rules in (None,{},dict(missing=dict(method='code')),dict(state={}),
                dict(state=dict(evaluate={})),dict(state=dict(evaluate=dict(method='spawn',completion=dict(method='code')))),
                dict(state=dict(evaluate=dict(method='code',completion=dict(method='code')))),
                dict(state=dict(evaluate=dict(method='prepared',completion=dict(component='position'))))):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][-1]['object_preconditions']=rules
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('procedure,public::code,spawn,prepared',
                    'procedure,public::code,spawn\nprocedure,private::prepared'),
                self.text.replace('class(counter),intent(in)::self !! unchanged caller value',
                    'class(counter),intent(inout)::self !! unchanged caller value'),
                self.text.replace('type(counter)::out\n out=self','type(counter),allocatable::out\n out=self'),
                self.text.replace('type(counter)::out\n out=self','type(counter)::out\n allocatable::out\n out=self'),
                self.text.replace('type(counter)::out\n out=self','type(counter)::out\n pointer::out\n out=self'),
                self.text.replace('type(counter)::out\n out=self','type(counter)::out\n dimension::out(1)\n out=self'),
                self.text.replace(' value=self%result_status',' pointer::value\n value=self%result_status')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        (self.root/'client.c').write_text(CLIENT,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)


PYTHON = """import ctypes as C,os,shutil,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(i):
 h=api.counter_create().outputs['handle']
 try:
  for name in ('direct','evaluated'):
   assert getattr(api,name)(h,n=1).status==1
  for position in (3,-1):
   assert api.make_method([position],0,destination=h).status==0
   r=api.evaluated(h,n=1)
   assert r.status==(2 if position<0 else 0)
   if position>=0:assert list(r.outputs['values'])==[position]
   q=api.query(h);assert q.status==0 and q.outputs['position']==position and q.outputs['checksum']==position
 finally:h.close()
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
"""

CLIENT = """#include "adapter.h"
int main(void){
 void *h=0;int status;double values[1];
 example_counter_create(&h,&status);if(status)return 1;
 example_direct(1,h,values,&status);if(status!=1)return 2;
 example_evaluated(1,h,values,&status);if(status!=1)return 3;
 example_counter_destroy(&h,&status);return status;
}
"""
