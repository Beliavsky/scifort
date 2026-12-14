# SPDX-License-Identifier: MIT
"""Pure free predicates validate owned results, preconditions and record copies."""
import copy
import json
import os
import re
import shutil
import unittest
import generate
import test_forward_value_constructors as fixture
from test_generator import run


NATIVE = '''
pure logical function counter_ok(value) result(ok)
 type(counter),intent(in)::value !! immutable counter
 ok=.false.
 if(.not.allocated(value%storage%data))return
 if(size(value%storage%data)/=1)return
 ok=value%position>=0.and.all(value%storage%data==real(value%position,c_double))
end function
recursive function make_counter(delta,status) result(value)
 integer,intent(in)::delta !! negative values request an invalid representation
 integer,intent(out)::status !! native completion
 type(counter)::value
 value%position=delta
 if(delta>=0)value%storage%data=[real(delta,c_double)]
 status=0
end function
'''

VALIDATORS = '''module validation
use original,only:candidate=>counter,record_type=>record,counter_ok
implicit none
private
public::valid_counter,valid_record,invalid_record
contains
pure logical function valid_counter(value) result(ok)
 type(candidate),intent(in)::value !! exact imported immutable counter type
 ok=counter_ok(value)
end function
pure logical function valid_record(value) result(ok)
 type(record_type),intent(in)::value !! copied numeric record
 ok=.false.
 if(.not.allocated(value%samples))return
 if(.not.allocated(value%weights))return
 ok=value%count==size(value%samples,2).and.size(value%weights)==size(value%samples,1)
end function
elemental logical function invalid_record(value) result(ok)
 type(record_type),intent(in)::value !! inverse validity convention
 ok=.not.valid_record(value)
end function
end module
'''


class FreeCompletionTests(unittest.TestCase):
    setup_fixture = fixture.ValueConstructorTests.setup_fixture
    emit = fixture.ValueConstructorTests.emit
    python_outputs = fixture.ValueConstructorTests.python_outputs

    @staticmethod
    def rule(procedure, failure, success=True):
        return dict(function=dict(source='validators.f90',module='validation',procedure=procedure),
                    success=success,failure_status=failure)

    def setUp(self):
        fixture.ValueConstructorTests.setUp(self)
        self.text=self.text.replace('public :: counter,initialize,push,query,combine',
            'public :: counter,initialize,push,query,combine,counter_ok,make_counter')
        self.text=self.text.rsplit('end module',1)[0]+NATIVE+'end module\n'
        self.native.write_text(self.text,encoding='ascii')
        self.validator=self.root/'validators.f90'
        self.validator.write_text(VALIDATORS,encoding='ascii')
        self.constructor['completion']=self.rule('valid_record',6)
        inverse=copy.deepcopy(self.constructor)
        inverse.update(name='from_inverse',completion=self.rule('invalid_record',6,False))
        self.bridge['value_constructors'].append(inverse)
        policy=copy.deepcopy(self.config['subroutines']['from_values'])
        policy['symbol']='example_from_inverse'
        self.config['subroutines']['from_inverse']=policy
        query=next(e for e in self.bridge['entries'] if e['name']=='query')
        query['object_preconditions']=dict(state=self.rule('valid_counter',13))
        docs=dict(delta='new position',destination='live counter; preserved on failure',
                  status='zero success or call/predicate failure')
        self.bridge['entries'].append(dict(name='make_checked',target='make_counter',
            description='Commit only a free-predicate-approved native result.',
            shapes={},argument_docs=docs,owned_result=dict(argument='destination',type='counter',
                                                         completion=self.rule('valid_counter',13))))
        self.config['subroutines']['make_checked']=dict(symbol='example_make_checked',
            dimensions=[],shapes={},status_argument='status',invalid_status=9,
            shape_contract=True,recursive_adapter=True,scalar_only=True,
            description='Commit a predicate-approved result.',argument_docs=docs,
            opaque_handles=dict(destination=dict(type='counter',release_symbol='example_counter_destroy')))
        self.emit()

    def test_descriptor_and_mapping_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        rules=[None,{},dict(function='valid_record',success=True,failure_status=6),
               self.rule('missing',6),self.rule('valid_record',0),self.rule('valid_record',True),
               self.rule('valid_record',2**31),self.rule('valid_record',6,1)]
        for descriptor in ({},dict(source='validators.f90',module='validation'),
                           dict(source=[],module='validation',procedure='valid_record'),
                           dict(source='validators.f90',module=[],procedure='valid_record'),
                           dict(source='validators.f90',module='missing',procedure='valid_record'),
                           dict(source='validators.f90',module='validation',procedure='valid_record',extra=1)):
            rules.append(dict(function=descriptor,success=True,failure_status=6))
        for rule in rules:
            self.bridge=copy.deepcopy(baseline)
            self.bridge['value_constructors'][0]['completion']=rule
            # Null completion is intentionally valid for public record copies;
            # it remains invalid for an ordinary owned function result.
            if rule is None:
                self.bridge['entries'][-1]['owned_result']['completion']=None
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.assertEqual(self.emit(),self.emit())

    def test_provider_signature_and_type_identity_are_revalidated(self):
        mutations=[
            VALIDATORS.replace('public::valid_counter,valid_record,invalid_record',
                               'public::valid_counter,invalid_record'),
            VALIDATORS.replace('pure logical function valid_record','logical function valid_record'),
            VALIDATORS.replace('elemental logical function invalid_record',
                               'impure elemental logical function invalid_record'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(record_type),intent(in)::value'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(candidate),intent(inout)::value'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(candidate),intent(in),optional::value'),
            VALIDATORS.replace('type(candidate),intent(in)::value',
                               'type(candidate),intent(in)::value\n optional::value'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(candidate),pointer,intent(in)::value'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(candidate),intent(in)::value(:)'),
            VALIDATORS.replace('type(candidate),intent(in)::value',
                               'type(candidate),intent(in)::value\n codimension::value[*]'),
            VALIDATORS.replace('type(candidate),intent(in)::value','type(candidate),intent(in)::value\n value::value'),
            VALIDATORS.replace('pure logical function valid_record','pure integer function valid_record'),
            VALIDATORS.replace('pure logical function valid_record(value) result(ok)',
                               'pure function valid_record(value) result(ok)\n logical,pointer::ok'),
            VALIDATORS.replace('pure logical function valid_record(value) result(ok)',
                               'pure function valid_record(value) result(ok)\n logical::ok\n dimension::ok(1)'),
            VALIDATORS.replace('pure logical function valid_record(value) result(ok)',
                               'pure logical(kind=1) function valid_record(value) result(ok)'),
            VALIDATORS.replace('function valid_record(value)', 'function valid_record(value,extra)')]
        for text in mutations:
            self.validator.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.validator.write_text(VALIDATORS,encoding='ascii')
        self.assertEqual(self.emit(),self.emit())

    def test_module_import_deduplication_and_output_protection(self):
        text=self.emit()[self.source]
        imports=re.findall(r'(?m)^    use validation, only: (fb_completion_\w+) => (\w+)$',text)
        self.assertEqual(len(imports),3)
        self.assertEqual({procedure for _,procedure in imports},
                         {'valid_counter','valid_record','invalid_record'})
        self.assertNotIn('        use validation',text)
        baseline=copy.deepcopy(self.bridge)
        self.bridge['entries'][-1]['name']=imports[0][0]
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['output']='validators.f90'
        with self.assertRaises(ValueError):self.emit()
        self.assertEqual(self.validator.read_text(),VALIDATORS)
        self.bridge=baseline
        registry=dict(schema_version=1,module='value_registry',status_argument='status',
                      owned_types=self.bridge['owned_types'],output='validators.f90')
        (self.root/'registry.json').write_text(json.dumps(registry),encoding='ascii')
        self.bridge=copy.deepcopy(baseline)
        self.bridge['ownership_registry']='registry.json'
        del self.bridge['owned_types']
        with self.assertRaises(ValueError):self.emit()
        self.assertEqual(self.validator.read_text(),VALIDATORS)
        self.bridge=copy.deepcopy(baseline)
        (self.root/'other-validator.f90').write_text(VALIDATORS,encoding='ascii')
        self.bridge['entries'][-1]['owned_result']['completion']['function']['source']='other-validator.f90'
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_c_cpp_python_commits_and_preconditions(self):
        variant=VALIDATORS.replace('type(candidate),intent(in)', 'class(candidate),intent(in)')
        variant=variant.replace('pure logical function valid_record(value) result(ok)',
                                'pure function valid_record(value) result(ok)\n logical::ok')
        self.validator.write_text(variant,encoding='ascii')
        self.emit()
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check-free.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        def call(name,**changes):
            params=re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&h',state='h',destination='h',delta='3',start='3',
                status='&status',position='&position',checksum='&checksum',
                samples='samples',weights='weights',count='2',n='2',m='2',values='&count')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in names)+');'
        client=self.root/'free-client.c'
        client.write_text('\n'.join(['#include "adapter.h"','int main(void){',
            'void *h=0,*r=0;int status,position,count;double checksum;',
            'double samples[4]={1,2,3,4},weights[4]={1,2,3,4};',
            call('counter_create'),call('query'),'if(status!=13)return 1;',
            call('make_checked'),'if(status)return 2;',call('query'),
            'if(status||position!=3||checksum!=3)return 3;',
            call('make_checked',delta='-5'),'if(status!=13)return 4;',call('query'),
            'if(status||position!=3)return 5;',call('record_create',handle='&r'),
            call('from_values',destination='r'),'if(status)return 6;',
            call('from_values',destination='r',count='99'),'if(status!=6)return 7;',
            call('get_count',state='r'),'if(status||count!=2)return 8;',
            call('from_inverse',destination='r'),'if(status)return 9;',
            call('from_inverse',destination='r',count='99'),'if(status!=6)return 10;',
            call('counter_destroy'),call('record_destroy',handle='&r'),'return 0;}'])+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.native,self.validator,self.source,self.root/'adapter.f90',
                '-o',library],folder)
            run(['python',self.root/'check-free.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,client,library,'-o',exe],folder)
                    run([exe],folder)


PYTHON='''import ctypes as C,os,shutil,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
def work(k):
 h=api.counter_create().outputs['handle'];r=api.record_create().outputs['handle']
 try:
  assert api.query(h).status==13
  assert api.make_checked(k+3,destination=h).status==0
  assert api.query(h).outputs['position']==k+3
  assert api.make_checked(-5,destination=h).status==13
  assert api.query(h).outputs['position']==k+3
  samples=np.array([[1.,2.],[3.,4.]])+k
  assert api.from_values(samples,[1+2j,3-4j],2,destination=r).status==0
  samples[:]=99
  assert api.get_count(r).outputs['values']==2
  assert api.from_values(np.zeros((2,2)),[1j,2j],99,destination=r).status==6
  np.testing.assert_array_equal(api.get_samples(r,p=2,q=2).outputs['values'],[[1+k,2+k],[3+k,4+k]])
  assert api.from_inverse(np.empty((0,0)),[],0,destination=r).status==0
  assert api.get_count(r).outputs['values']==0
  assert api.from_inverse(np.ones((1,1)),[1j],99,destination=r).status==6
  assert api.get_count(r).outputs['values']==0
 finally:h.close();r.close()
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
'''
