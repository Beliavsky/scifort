# SPDX-License-Identifier: MIT
"""Native record agreement, scalar callback contracts and solver facade behavior."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError
import os
import pickle
import re
import shutil
from types import SimpleNamespace
import unittest
import numpy as np
from scipy import optimize
from scifort import _generated, ScalarSolvers
from scifort.optimize import ROOT_METHODS, MINIMUM_METHODS
import test_quadrature_c_api as fixture
from scalar_solver_cases import RECORDS, cases, reference_source


class ScalarSolverTests(unittest.TestCase):
    roots = ('src/c_api/generated/scalar_roots_generated.f90',
             'src/c_api/generated/scalar_minimize_generated.f90')
    build_label = os.environ.get('SCIFORT_SCALAR_SOLVER_BUILD_LABEL', 'scalar-solvers')

    @classmethod
    def setUpClass(cls):
        previous = fixture._generated
        fixture._generated = SimpleNamespace(Quadrature=_generated.Scalar_roots)
        try:
            fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:
            fixture._generated = previous
        cls.groups = dict(scalar_roots=cls.raw,
                          scalar_minimize=_generated.Scalar_minimize(cls.library))
        cls.solvers = ScalarSolvers(SimpleNamespace(**cls.groups))
        cls.rows = cases()
        cls.fields = {name:fields for name,_,fields in RECORDS}
        source = cls.folder/'scalar_solver_reference.f90'
        source.write_text(reference_source(cls.rows), encoding='ascii')
        target = cls.folder/('scalar_reference.dll' if os.name=='nt' else 'scalar_reference.so')
        fixture.run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-J',cls.folder,
                     source,*cls.objects,'-o',target], cwd=cls.folder)
        cls.reference_library = C.CDLL(str(target))
        cls.reference = cls.reference_library.solver_reference
        cls.reference.argtypes = [C.c_int,C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS'),
            C.POINTER(C.c_int),C.POINTER(C.c_char),C.POINTER(C.c_char),C.POINTER(C.c_int)]
        cls.reference.restype = None

    def options(self, row, *, raw=False):
        callbacks = dict(f=lambda x:x*x-2, fp=lambda x:2*x, fpp=lambda x:2.,
                         objective=lambda x:(x-1.25)**2+3.,nonfinite=lambda x:float('nan'))
        def convert(value):
            return callbacks[value] if isinstance(value,str) and value in callbacks else value
        args = tuple(convert(value) for value in row.args)
        kwargs = {key:convert(value) for key,value in row.kwargs}
        if raw and 'method' in kwargs:
            methods = ROOT_METHODS if row.group=='scalar_roots' else MINIMUM_METHODS
            kwargs['method'] = methods.index(kwargs['method'])
        return args,kwargs

    def test_all_methods_options_and_failures_match_native_records(self):
        self.assertEqual(len(self.solvers.methods),14)
        self.assertGreaterEqual(len(self.rows),40)
        self.assertEqual(set(self.solvers.methods),{row.name for row in self.rows})
        failures = 0
        for index,row in enumerate(self.rows):
            with self.subTest(case=index,method=row.name):
                expected=np.empty(10);used=C.c_int(-1);status=C.c_int(-1)
                flag=C.create_string_buffer(32);method=C.create_string_buffer(16)
                self.reference(index,10,expected,C.byref(used),flag,method,C.byref(status))
                self.assertEqual(status.value,0)
                fields=self.fields[row.record]
                self.assertEqual(used.value,len(fields))
                args,kwargs=self.options(row,raw=True)
                raw=getattr(self.groups[row.group],row.name)(*args,**kwargs)
                self.assertEqual(raw.status,0)
                actual=[]
                for field in fields:
                    output='native_status' if field=='status' else field
                    if field in ('xa','xb') and 'result_'+field in raw.outputs:
                        output='result_'+field
                    actual.append(raw.outputs[output])
                np.testing.assert_array_equal(actual,expected[:used.value])
                args,kwargs=self.options(row)
                result=getattr(self.solvers,row.name)(*args,**kwargs)
                self.assertEqual(result.status,int(expected[0]))
                failures+=int(result.status!=0)
                for field,value in zip(fields[1:],expected[1:used.value]):
                    np.testing.assert_equal(getattr(result,field),value)
                if row.record in ('root_result','minimize_result'):
                    self.assertEqual(result.flag,flag.raw.decode('ascii').rstrip())
                    self.assertEqual(result.method,method.raw.decode('ascii').rstrip())
        self.assertGreaterEqual(failures,8)

    def test_scipy_references_and_method_dispatch(self):
        f=lambda x:np.cos(x)-x
        for name in ('bisect','brentq','brenth','ridder','toms748'):
            actual=getattr(self.solvers,name)(f,0.,1.)
            expected=optimize.root_scalar(f,method=name,bracket=[0.,1.])
            self.assertTrue(actual.success)
            self.assertAlmostEqual(actual.root,expected.root,places=10)
        result=self.solvers.root_scalar(lambda x:x*x-2,' HALLEY ',x0=1.,
                                       fprime=lambda x:2*x,fprime2=lambda x:2.)
        self.assertEqual(result.method,'halley')
        self.assertTrue(result.converged)
        f=lambda x:np.exp(x)-2*x
        for method in ('brent','golden','bounded'):
            options={'bounds':(-2.,3.)} if method=='bounded' else {'bracket':(-2.,0.,3.)}
            actual=self.solvers.minimize_scalar(f,method=method,**options)
            expected=optimize.minimize_scalar(f,method=method,**options)
            self.assertTrue(actual.success)
            self.assertAlmostEqual(actual.x,expected.x,places=5)
            self.assertAlmostEqual(actual.fun,expected.fun,places=10)

    def test_failure_diagnostics_and_immutable_records(self):
        result=self.solvers.brentq(lambda x:x*x+1,-1.,1.)
        self.assertEqual(result.status,-1)
        self.assertFalse(result.success)
        self.assertEqual(result.flag,'sign error')
        self.assertEqual(result.method,'brentq')
        self.assertGreaterEqual(result.function_calls,2)
        with self.assertRaises(FrozenInstanceError):result.status=0
        with self.assertRaises(TypeError):result.values['root']=0
        with self.assertRaises(AttributeError):_ = result.missing
        self.assertIn('root',dir(result))
        restored=pickle.loads(pickle.dumps(result))
        self.assertEqual(restored.status,result.status)
        self.assertEqual(restored.flag,result.flag)
        with self.assertRaises(TypeError):restored.values['root']=0

    def test_optional_callbacks_empty_arrays_and_invalid_python_inputs(self):
        f=lambda x:x*x-2
        for first,second in ((None,None),(None,lambda x:2.),(lambda x:2*x,None),
                             (lambda x:2*x,lambda x:2.)):
            result=self.solvers.root_scalar(f,x0=1.,fprime=first,fprime2=second)
            self.assertTrue(result.success)
            self.assertAlmostEqual(result.root,np.sqrt(2),places=7)
        for bracket in ([],[0.]):
            result=self.solvers.root_scalar(f,bracket=bracket)
            self.assertEqual(result.status,-5)
            self.assertEqual(result.method,'')
        source=np.array([0.,99.,2.,99.]);source.flags.writeable=False
        for bracket in (source[::2],np.array([0.,2.],dtype='>f8')):
            self.assertTrue(self.solvers.root_scalar(f,bracket=bracket).success)
        for options in ({'method':True},{'method':2}):
            with self.assertRaises(TypeError):self.solvers.root_scalar(f,**options)
        with self.assertRaises(ValueError):self.solvers.root_scalar(f,method='missing')
        with self.assertRaises(TypeError):self.solvers.root_scalar(f,bracket=np.ma.array([0.,2.]))
        with self.assertRaises(ValueError):self.solvers.root_scalar(f,bracket=[[0.,2.]])
        with self.assertRaises(TypeError):self.solvers.root_scalar(None,bracket=[0.,2.])

    def test_callback_exceptions_nested_calls_and_concurrency(self):
        class Failure(BaseException):pass
        error=Failure('solver callback');calls=[]
        def broken(x):
            calls.append(x)
            raise error
        with self.assertRaises(Failure) as caught:
            self.solvers.root_scalar(lambda x:x*x-2,x0=1.,fprime=broken)
        self.assertIs(caught.exception,error)
        self.assertEqual(len(calls),1)
        def nested(x):
            return self.solvers.brentq(lambda y:y-x,-2.,3.).root**2-2
        self.assertAlmostEqual(self.solvers.brentq(nested,0.,2.).root,np.sqrt(2),places=10)
        def solve(index):
            if index%2:
                return self.solvers.bounded(lambda x:(x-index/10.)**2,-5.,5.).x
            return self.solvers.root_scalar(lambda x:x*x-2,x0=1.,
                fprime=lambda x:2*x,fprime2=lambda x:2.).root
        expected=[solve(i) for i in range(32)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            np.testing.assert_array_equal(list(pool.map(solve,range(32))),expected)

    def test_strict_c_cpp_and_invalid_call_output_canaries(self):
        header=fixture.ROOT/'include/scifort_generated_scalar_roots.h'
        params=re.search(r'void scifort_scalar_roots_root_scalar_f64\(([^;]+)\);',header.read_text())[1]
        names=re.findall(r'\barg_(\w+)\b',params)
        values=dict(n_bracket='2',f='residual',f_context='&calls',has_method='0',method='0',
            has_bracket='1',bracket='bracket',has_x0='0',x0='0',has_x1='0',x1='0',
            fprime='NULL',fprime_context='NULL',fprime2='NULL',fprime2_context='NULL',
            has_xtol='flag',xtol='0',has_rtol='0',rtol='0',has_maxiter='0',maxiter='0',
            has_k='0',k='0',native_status='&native_code',root='&value[1]',iterations='&iterations',
            function_calls='&evaluations',converged='&converged',flag_code='&label',
            method_used='&method_used',status='&status')
        call='scifort_scalar_roots_root_scalar_f64('+','.join(values[n] for n in names)+');'
        source=CLIENT.replace('\nCALL\n','\n'+call+'\n')
        header=fixture.ROOT/'include/scifort_generated_scalar_minimize.h'
        params=re.search(r'void scifort_scalar_minimize_bounded_f64\(([^;]+)\);',header.read_text())[1]
        values=dict(f='objective',f_context='NULL',lower='-2',upper='3',has_xatol='0',xatol='0',
            has_maxiter='limited',maxiter='1',native_status='&native_code',x='&value[1]',fun='&fun',
            iterations='&iterations',function_calls='&evaluations',success='&converged',
            flag_code='&label',method_used='&method_used',status='&status')
        call='scifort_scalar_minimize_bounded_f64('+','.join(values[n] for n in
                    re.findall(r'\barg_(\w+)\b',params))+');'
        source=source.replace('MINIMUM_CALL',call)
        path=self.folder/'scalar_client.c';path.write_text(source,encoding='ascii')
        for variable,fallback,standard,label in (('CC','gcc','c11','c'),('CXX','g++','c++11','cpp')):
            compiler=os.environ.get(variable,fallback)
            if shutil.which(compiler):
                target=self.folder/('scalar_client_'+label+'.exe')
                fixture.run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',path,self.path,'-o',target],cwd=self.folder)
                fixture.run([target],cwd=self.folder,env=self.environment)


CLIENT='''#include "scifort_generated_scalar_roots.h"
#include "scifort_generated_scalar_minimize.h"
#include <stddef.h>
#include <math.h>
static double residual(double x,void *context){(*(int*)context)++;return x*x-2;}
static double objective(double x,void *context){(void)context;return (x-1.25)*(x-1.25)+3;}
int main(void){
double bracket[2]={0,2},value[3]={123,-999,789};
int calls=0,native_code,iterations,evaluations,converged,label,method_used,status;
for(int flag=0;flag<=2;flag+=2){
value[1]=-999;
native_code=-999;iterations=-999;evaluations=-999;converged=-999;label=-999;method_used=-999;
CALL
if(value[0]!=123 || value[2]!=789)return 1;
if(flag==0){
 if(status || native_code || !converged || fabs(value[1]-sqrt(2.))>1e-10)return 2;
}else{
 if(status!=9 || native_code!=-999 || iterations!=-999 || method_used!=-999 || value[1]!=-999)return 3;
}
}
for(int limited=0;limited<2;limited++){
double fun;
MINIMUM_CALL
if(status || value[0]!=123 || value[2]!=789 || method_used!=1)return 4;
if(limited){
 if(native_code==0 || converged || evaluations<1)return 5;
}else{
 if(native_code || !converged || fabs(value[1]-1.25)>1e-5 || fabs(fun-3)>1e-10)return 6;
}
}return 0;}
'''
