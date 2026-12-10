# SPDX-License-Identifier: MIT
"""Independent scalar callbacks, mixed signatures, C contexts and deferred failures."""
import copy
import json
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import generate

SOURCE='module example_optional\nuse iso_c_binding, only: c_double\nimplicit none\nprivate\npublic :: evaluate,vector_summary\nabstract interface\n function scalar_map(x) result(value)\n  import c_double\n  implicit none\n  real(c_double),intent(in) :: x !! scalar input\n  real(c_double) :: value\n end function\n pure function summary(x) result(value)\n  import c_double\n  implicit none\n  real(c_double),intent(in) :: x(:) !! values; unrestricted length\n  real(c_double) :: value\n end function\nend interface\ncontains\nrecursive subroutine evaluate(x,func,y,total,status)\n !! @dimension n = size(x)\n !! @require n >= 0\n real(c_double),intent(in) :: x(:) !! shape (n); scalar evaluation points\n procedure(scalar_map) :: func !! caller scalar function\n real(c_double),intent(out) :: y(:) !! shape (n); mapped values\n real(c_double),intent(out) :: total !! callback evaluated at zero\n integer,intent(out) :: status !! zero on success\n integer :: i\n do i=1,size(x)\n  y(i)=func(x(i))\n end do\n total=func(0.0_c_double)\n status=0\nend subroutine\nrecursive pure subroutine vector_summary(x,func,y,total,status)\n !! @dimension n = size(x)\n !! @require n >= 0\n real(c_double),intent(in) :: x(:) !! shape (n); observations\n procedure(summary) :: func !! pure vector statistic\n real(c_double),intent(out) :: y(:) !! shape (n); repeated summary\n real(c_double),intent(out) :: total !! summary of empty input\n integer,intent(out) :: status !! zero on success\n y=func(x)\n total=func(x(:0))\n status=0\nend subroutine\nend module\n'

class ScalarCallbackTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE,encoding='ascii')
        self.config['argument_docs']=dict(n='count',x='points',func='callback',context='borrowed context',
                                          y='values',total='extra evaluation',status='call status')
        self.config['subroutines']={}
        for name,interface,signature in (('evaluate','scalar_map','real_to_real'),
                                         ('vector_summary','summary','real_vector_to_real')):
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name='n',minimum=0)],shapes=dict(x=['n'],y=['n']),
                status_argument='status',invalid_status=1,shape_contract=True,
                description='Evaluate caller function.',
                callbacks=dict(func=dict(interface=interface,signature=signature,context='context')))

    def test_validation_and_metadata(self):
        outputs=generate.generate(self.config,self.root)
        self.assertEqual(outputs,generate.generate(self.config,self.root))
        self.assertIn('double (*arg_func)(double, void *)',outputs[self.root/'adapter.h'])
        report=json.loads(outputs[self.root/'coverage.json'])
        self.assertEqual(report['procedures'][0]['callbacks']['func']['signature'],'real_to_real')
        for text in (SOURCE.replace('function scalar_map','pure function scalar_map',1),
                     SOURCE.replace('intent(in) :: x !! scalar','intent(out) :: x !! scalar'),
                     SOURCE.replace('intent(in) :: x !! scalar','intent(in) :: x(:) !! scalar'),
                     SOURCE.replace('real(c_double) :: value','integer :: value',1),
                     SOURCE.replace('scalar_map(x)','scalar_map(x,z)',1)):
            self.source.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):generate.generate(self.config,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        client=self.root/'client.c'
        client.write_text('#include "adapter.h"\n#include <stddef.h>\nstruct context { double shift; int calls; };\nstatic double scalar(double x,void *context) {\n struct context *c=(struct context *)context;c->calls++;return x*x+c->shift;\n}\nstatic double vector(int n,const double *x,void *context) {\n double total=0;int i;(void)context;for(i=0;i<n;i++) total+=x[i];return total;\n}\nint main(void) {\n struct context context={3,0};double x[3]={1,2,4},y[3],total=-99;int status;\n example_evaluate(3,x,scalar,&context,y,&total,&status);\n if(status || y[0]!=4 || y[1]!=7 || y[2]!=19 || total!=3 || context.calls!=4) return 1;\n example_vector_summary(3,x,vector,NULL,y,&total,&status);\n if(status || y[0]!=7 || y[2]!=7 || total!=0) return 2;\n y[0]=-99;total=-99;\n example_evaluate(3,x,NULL,NULL,y,&total,&status);\n if(status!=1 || y[0]!=-99 || total!=-99) return 3;\n example_evaluate(0,x,scalar,&context,y,&total,&status);\n return status || total!=3 || context.calls!=5;\n}\n',encoding='ascii')
        script=self.root/'check.py'
        script.write_text("import ctypes as C,sys\nfrom concurrent.futures import ThreadPoolExecutor\nimport numpy as np\nsys.path.insert(0,sys.argv[1])\nfrom example._generated import Optional\napi=Optional(C.CDLL(sys.argv[2]))\nseen=[]\ndef square(x):\n assert type(x) is float\n seen.append(x);return x*x+3\nr=api.evaluate([1.,2.,4.],square)\nnp.testing.assert_array_equal(r.outputs['y'],[4,7,19]);assert r.outputs['total']==3 and r.status==0\nassert seen==[1.,2.,4.,0.]\nr=api.evaluate([],square);assert r.status==0 and r.outputs['total']==3\nr=api.vector_summary([1.,2.,4.],np.sum);np.testing.assert_array_equal(r.outputs['y'],[7,7,7])\nclass Failure(BaseException):pass\nerror=Failure('second scalar');calls=[];out=np.full(3,-99.)\ndef broken(x):\n calls.append(x)\n if len(calls)==2:raise error\n return x\ntry:api.evaluate([1.,2.,4.],broken,out={'y':out})\nexcept Failure as e:assert e is error\nelse:raise AssertionError('scalar callback exception swallowed')\nassert len(calls)==2;np.testing.assert_array_equal(out,-99)\nfor bad in (lambda x:[],lambda x:complex(x,1),lambda x:'text'):\n try:api.evaluate([1.,2.,4.],bad,out={'y':out})\n except TypeError:pass\n else:raise AssertionError('invalid scalar callback result accepted')\n np.testing.assert_array_equal(out,-99)\nr=api.evaluate([np.nan,np.inf,-np.inf],lambda x:x)\nassert np.isnan(r.outputs['y'][0]) and np.isposinf(r.outputs['y'][1]) and np.isneginf(r.outputs['y'][2])\ndef nested(x):return api.evaluate([x],lambda t:t+1).outputs['y'][0]\nnp.testing.assert_array_equal(api.evaluate([1.,2.],nested).outputs['y'],[2,3])\nwith ThreadPoolExecutor(max_workers=4) as pool:\n results=list(pool.map(lambda k:api.evaluate([float(k)],lambda x:x+3).outputs['y'][0],range(16)))\nnp.testing.assert_array_equal(results,np.arange(16)+3)\n",encoding='ascii')
        for i,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(i);folder.mkdir()
            lib=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.source,self.root/'adapter.f90','-o',lib],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                         client,lib,'-o',exe],folder);run([exe],folder)
            run(['python',script,self.root/'python',lib],folder)


del _Fixture
