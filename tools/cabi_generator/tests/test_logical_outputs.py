# SPDX-License-Identifier: MIT
"""Scalar logical output transport, presence and failure metadata without C bool ABI."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE='''module example_optional
use iso_c_binding,only:c_double
implicit none
private
public :: classify
contains
recursive subroutine classify(x,failed,positive,status,nonempty,detail)
 !! @dimension n = size(x)
 !! @require n >= 0
 real(c_double),intent(in) :: x(:) !! shape (n); observations, including empty
 integer,intent(in) :: failed !! 1 forces native failure after setting outputs
 logical,intent(out) :: positive !! all observations positive
 integer,intent(out) :: status !! 0 success; 2 forced failure
 logical,intent(out),optional :: nonempty !! whether input has values; always requested by C
 logical,intent(out),optional :: detail !! presence-sensitive diagnostic
 positive=all(x>0)
 if(present(nonempty))nonempty=size(x)>0
 if(present(detail))detail=present(nonempty).and.size(x)==2
 status=0
 if(failed==1)status=2
end subroutine
end module
'''


class LogicalOutputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='input extent',x='observations',failed='native failure switch',
            positive='all values positive',status='call status',nonempty='input contains values',
            detail='two-element diagnostic',want_detail='0 absent; 1 present')
        self.config['outputs']['shape_documentation']='shapes.md'
        self.config['subroutines']=dict(classify=dict(symbol='example_classify',
            dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n']),
            status_argument='status',invalid_status=9,output_error_status=3,
            description='Classify through portable integer outputs.',shape_contract=True,recursive_adapter=True,
            logical_outputs={a:{'false':-7,'true':12} for a in ('positive','nonempty','detail')},
            optional_outputs={'detail':'want_detail'},required_optional_outputs=['nonempty']))
        self.policy['array_groups']['optional']['defaults']={'classify':{'want_detail':0}}

    def test_metadata_and_rejections(self):
        output=generate.generate(self.config,self.root)
        self.assertEqual(output,generate.generate(self.config,self.root))
        record=json.loads(output[self.root/'coverage.json'])['procedures'][0]
        self.assertEqual(record['logical_outputs']['positive'],{'false':-7,'true':12})
        self.assertIn('logical :: cg_logical_out_0',output[self.root/'adapter.f90'])
        self.assertIn('logical, allocatable :: cg_optional_out_0',output[self.root/'adapter.f90'])
        self.assertIn('Python returns bool',output[self.root/'shapes.md'])
        base=copy.deepcopy(self.config)
        for mapping in ({},[],{'x':{'false':0,'true':1}}, {'status':{'false':0,'true':1}},
                        {'positive':{'false':0,'true':0}}, {'positive':{'false':False,'true':1}}):
            self.config=copy.deepcopy(base);self.config['subroutines']['classify']['logical_outputs']=mapping
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)
        self.config=base
        for source in (SOURCE.replace('logical,intent(out) :: positive','logical,intent(inout) :: positive'),
                       SOURCE.replace(':: positive !!',':: positive(:) !!'),
                       SOURCE.replace('logical,intent(out) :: positive','logical(kind=4),intent(out) :: positive')):
            self.source.write_text(source)
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('''#include "adapter.h"
int main(void){double x[2]={1,2};int positive,nonempty,detail,status;
for(int failed=0;failed<2;failed++)for(int want=0;want<2;want++){
 positive=nonempty=detail=-71;
 example_classify(2,x,failed,&positive,&status,&nonempty,want,&detail);
 if(status!=failed*2 || positive!=12 || nonempty!=12)return 1;
 if(detail!=((!failed && want)?12:-71))return 2;
}
x[0]=-1;example_classify(2,x,0,&positive,&status,&nonempty,1,&detail);
if(status || positive!=-7 || nonempty!=12 || detail!=12)return 3;
positive=nonempty=detail=-71;
example_classify(-1,x,0,&positive,&status,&nonempty,1,&detail);
if(status!=9 || positive!=-71 || nonempty!=-71 || detail!=-71)return 4;
example_classify(2,x,0,&positive,&status,&nonempty,3,&detail);
if(status!=9 || positive!=-71 || nonempty!=-71 || detail!=-71)return 5;
example_classify(0,x,0,&positive,&status,&nonempty,1,&detail);
return status || positive!=12 || nonempty!=-7 || detail!=-7;}
''',encoding='ascii')
        check=self.root/'check.py'
        check.write_text('''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for failed in (0,1):
 for want in (0,1):
  result=api.classify([1,2],failed,want_detail=want)
  assert result.status==failed*2
  assert result.outputs['positive'] is True and result.outputs['nonempty'] is True
  assert result.outputs['detail'] is (True if want and not failed else None)
result=api.classify([],0,want_detail=1)
assert result.outputs==dict(positive=True,nonempty=False,detail=False)
def work(k):return api.classify([k-2],0).outputs['positive']
with ThreadPoolExecutor(max_workers=4) as pool:
 assert list(pool.map(work,range(24)))==[k>2 for k in range(24)]
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    target=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',target],folder);run([target],folder)
            run(['python',check,self.root/'python',lib],folder)

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_fill_callback_failure_preserves_logical_outputs(self):
        import test_fill_callbacks as callbacks
        fixture=callbacks.FillCallbackTests(methodName='runTest')
        fixture.setUp();self.addCleanup(fixture.doCleanups)
        source=callbacks.SOURCE.replace('ordinary,total,status)', 'ordinary,total,status,diagnostic)')
        source=source.replace(' integer,intent(out) :: status !!',
            ' logical,intent(out) :: diagnostic !! native result diagnostic\n integer,intent(out) :: status !!')
        prefix,body=source.split('module example_optional',1)
        source=prefix+'module example_optional'+body.replace(' status=0\n',' diagnostic=.true.\n status=0\n')
        fixture.source.write_text(source,encoding='ascii')
        fixture.config['argument_docs']['diagnostic']='portable logical result'
        for policy in fixture.config['subroutines'].values():
            policy['logical_outputs']={'diagnostic':{'false':0,'true':1}}
        output=fixture.python_outputs();output.update(generate.generate(fixture.config,fixture.root))
        for path,text in output.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        check=fixture.root/'logical_callback.py'
        check.write_text('''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import StateBuffer
lib=C.CDLL(sys.argv[2]);api=Optional(lib)
def owner():return StateBuffer(lib,[3,4])
def generator(state,out):out[:]=1
result=api.produce(owner(),[1.,2.],generator,np.sum)
assert result.status==0 and result.outputs['diagnostic'] is True
error=KeyboardInterrupt('original callback exception')
def failed(state,size):raise error
ordinary=np.array([-71.,-72.]);result=ordinary.copy()
try:api.produce(owner(),[1.,2.],failed,np.sum,
                out={'ordinary':ordinary,'result':result})
except BaseException as caught:assert caught is error
else:raise AssertionError('missing callback exception')
np.testing.assert_array_equal(ordinary,[-71,-72]);np.testing.assert_array_equal(result,[-71,-72])
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace']),('optimized',['-O3'])):
            folder=fixture.root/label;folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',fixture.source,fixture.root/'adapter.f90','-o',lib],folder)
            run(['python',check,fixture.root/'python',lib],folder)


del _Fixture
