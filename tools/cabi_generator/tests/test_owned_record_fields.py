# SPDX-License-Identifier: MIT
"""Nested native values and diagnostic buffers commit together after validation."""
import copy
import os
import re
import shutil
import unittest
import test_forward_owned_results as fixture
import generate
from test_generator import run


RECORD = """type,public::packet
 type(counter)::model,other_model
 complex(c_double),allocatable::values(:)
 real(c_double)::score=0
 integer::status=3
end type
"""
NATIVE = """
recursive function pack(state,mode) result(out)
 type(counter),intent(in)::state !! immutable source
 integer,intent(in)::mode !! select record or nested failure
 type(packet)::out
 if(mode==1)return
 out%model=shifted(state,2)
 out%other_model=shifted(state,4)
 out%values=[1.0_c_double,2.0_c_double,3.0_c_double]
 out%score=17
 out%status=0
 if(mode==2)out%model%result_status=5
 if(mode==3)out%other_model%result_status=6
end function
"""


class OwnedRecordFieldTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit
    python_outputs=fixture.OwnedResultTests.python_outputs

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.text=self.text.replace('combine,build,shifted','combine,build,shifted,pack')
        self.text=self.text.replace('contains\nrecursive subroutine initialize',RECORD+'contains\nrecursive subroutine initialize')
        self.text=self.text.rsplit('end module',1)[0]+NATIVE+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        docs={n:'reviewed '+n for n in ('state','mode','first','second','values','used','score','status')}
        record=dict(source='native.f90',module='original',type='packet',status='status',
            fields=dict(values=dict(argument='values',sizes=['used'],allow_unallocated=False),
                        score=dict(argument='score',sizes=[],allow_unallocated=False)),
            owned_fields=dict(model=dict(argument='first',type='counter',completion=dict(method='code')),
                              other_model=dict(argument='second',type='counter',completion=dict(component='result_status'))))
        self.bridge['entries'].append(dict(name='pack',target='pack',description='Return two native values and diagnostics.',
            shapes=dict(values=['n_values']),argument_docs=docs,
            owned_arguments=dict(state=dict(type='counter',access='read')),result_record=record))
        self.config['subroutines']['pack']=dict(symbol='example_pack',dimensions=[dict(name='n_values',minimum=0)],
            shapes=dict(values=['n_values']),status_argument='status',invalid_status=9,shape_contract=True,
            recursive_adapter=True,description='Return two native values and diagnostics.',argument_docs=docs,
            opaque_handles={n:dict(type='counter',release_symbol='example_counter_destroy') for n in ('state','first','second')})
        self.policy['array_groups']['optional']['output_dimensions']['pack']=dict(n_values=3)
        self.config['argument_docs']['n_values']='diagnostic capacity'
        self.emit()

    def test_schema_and_type_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        baseline=copy.deepcopy(self.bridge)
        changes=(lambda r:r.update(owned_fields={}),lambda r:r['owned_fields'].pop('model'),
            lambda r:r['owned_fields']['model'].update(type='unknown'),
            lambda r:r['owned_fields']['model'].update(argument='state'),
            lambda r:r['owned_fields']['other_model'].update(argument='first'),
            lambda r:r['owned_fields']['model'].update(completion=dict(component='position')),
            lambda r:r['fields'].update(model=dict(argument='numeric',sizes=[],allow_unallocated=False)),
            lambda r:r['owned_fields'].update(status=dict(argument='code',type='counter',completion=dict(method='code'))))
        for change in changes:
            self.bridge=copy.deepcopy(baseline);change(self.bridge['entries'][-1]['result_record'])
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('type(counter)::model,other_model','type(counter),pointer::model,other_model'),
                self.text.replace('type(counter)::model,other_model','type(counter),allocatable::model,other_model'),
                self.text.replace('type(counter)::model,other_model','type(counter)::model(2),other_model'),
                self.text.replace('type(counter)::model,other_model','type(payload)::model,other_model')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        params=re.search(r'void example_pack\(([^;]+)\);',header)[1]
        names=re.findall(r'\barg_(\w+)\b',params)
        mapping=dict(n_values='3',state='source',mode='0',first='first',second='second',values='values',used='&used',score='&score',status='&status')
        call='example_pack('+','.join(mapping[n] for n in names)+');'
        (self.root/'client.c').write_text(CLIENT.replace('PACK_CALL',call),encoding='ascii')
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
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def query(h):
 r=api.query(h);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
def work(i):
 source=api.counter_create().outputs['handle'];a=api.counter_create().outputs['handle'];b=api.counter_create().outputs['handle']
 other=api.other_create().outputs['handle']
 try:
  assert api.make_method([i+1],0,destination=source).status==0
  for h in (a,b):assert api.make_method([99],0,destination=h).status==0
  for mode,expected in ((1,3),(2,5),(3,6)):
   out=np.full(3,123.+2j)
   r=api.pack(source,mode,a,b,out=dict(values=out))
   assert r.status==expected and query(a)==(99,99) and query(b)==(99,99)
   np.testing.assert_array_equal(out,[123.+2j]*3)
  r=api.pack(source,0,a,b,n_values=2)
  assert r.status==9 and r.outputs['used']==3 and query(a)==(99,99) and query(b)==(99,99)
  assert api.pack(source,0,a,a).status==9
  assert api.pack(source,0,source,b).status==9
  try:api.pack(source,0,other,b)
  except (ValueError,TypeError):pass
  else:raise AssertionError('wrong destination type')
  r=api.pack(source,0,a,b)
  assert r.status==0 and r.outputs['score']==17 and r.outputs['used']==3
  np.testing.assert_array_equal(r.outputs['values'],[1,2,3])
  assert query(source)==(i+1,i+1) and query(a)==(i+3,i+3) and query(b)==(i+5,i+5)
  assert api.make_method([88],0,destination=source).status==0
  assert query(a)==(i+3,i+3) and query(b)==(i+5,i+5)
 finally:source.close();a.close();b.close();other.close()
 try:api.pack(source,0,a,b)
 except (ValueError,RuntimeError):pass
 else:raise AssertionError('closed handles')
work(0)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(8)))
"""

CLIENT = """#include "adapter.h"
int main(void){
 void *source=0,*first=0,*second=0;int status,used,position;double checksum,values[6],score;
 example_counter_create(&source,&status);if(status)return 1;
 example_counter_create(&first,&status);if(status)return 2;
 example_counter_create(&second,&status);if(status)return 3;
 example_initialize(source,7,&status);if(status)return 4;
 PACK_CALL
 if(status||used!=3||score!=17||values[4]!=3)return 5;
 example_query(first,&position,&checksum,&status);if(status||position!=9||checksum!=9)return 6;
 example_query(second,&position,&checksum,&status);if(status||position!=11||checksum!=11)return 7;
 example_counter_destroy(&source,&status);example_counter_destroy(&first,&status);example_counter_destroy(&second,&status);
 return status;
}
"""
