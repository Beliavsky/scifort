# SPDX-License-Identifier: MIT
"""Generated flat bracketing ABI and shaped facade preserve native diagnostics."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError
import json
import os
from pathlib import Path
import pickle
import re
import shutil
from types import SimpleNamespace
import unittest
import numpy as np
from scifort import ElementwiseSolvers, ScalarSolvers
import test_quadrature_c_api as fixture
from elementwise_bracketing_cases import FIELDS,cases,reference_source


class ElementwiseBracketingTests(unittest.TestCase):
    roots=('src/c_api/generated/elementwise_roots_generated.f90',
           'src/c_api/generated/elementwise_minimize_generated.f90')
    build_label=os.environ.get('SCIFORT_ELEMENTWISE_BRACKETING_BUILD_LABEL','elementwise-bracketing')

    @classmethod
    def setUpClass(cls):
        from elementwise_bracketing_focused import _generated as focused
        original=fixture._generated;plan=fixture.PLAN
        fixture._generated=SimpleNamespace(Quadrature=focused.Elementwise_roots)
        fixture.PLAN=json.loads((fixture.ROOT/'build/elementwise-bracketing-focused-plan.json').read_text())
        try:fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:fixture._generated=original;fixture.PLAN=plan
        cls.owner=SimpleNamespace(elementwise_roots=cls.raw,
            elementwise_minimize=focused.Elementwise_minimize(cls.library))
        cls.solvers=ElementwiseSolvers(cls.owner)
        cls.rows=cases()
        source=cls.folder/'reference.f90';source.write_text(reference_source(cls.rows),encoding='ascii')
        path=cls.folder/('reference.dll' if os.name=='nt' else 'reference.so')
        fixture.run([cls.compiler,*cls.flags,'-ffree-line-length-none','-shared','-fPIC',
            '-I',cls.folder,'-J',cls.folder,source,*cls.objects,'-o',path],cwd=cls.folder)
        cls.ref_library=C.CDLL(str(path));cls.reference=cls.ref_library.bracketing_reference
        cls.reference.argtypes=[C.c_int,C.c_int,np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,
            flags='F_CONTIGUOUS'),C.POINTER(C.c_int),C.POINTER(C.c_int)]
        cls.reference.restype=None

    @staticmethod
    def objective(method):
        return (lambda x:x-2.) if method=='bracket_root' else (lambda x:(x-2.)**2)

    def raw_options(self,row):
        group=self.owner.elementwise_roots if row.method=='bracket_root' else self.owner.elementwise_minimize
        initial='xl0' if row.method=='bracket_root' else 'xm0'
        spec=group._specs[row.method]
        kwargs=dict(row.options,f=self.objective(row.method),
                    batch_shape=np.array(row.points.shape,dtype=np.int64))
        kwargs[initial]=row.points.ravel(order='F')
        for name in spec['optional_arrays']:
            value=kwargs.get(name)
            kwargs['shape_'+name]=np.asarray(() if value is None else np.asarray(value).shape,dtype=np.int64)
            kwargs[name]=None if value is None else np.asarray(value).ravel(order='F')
        kwargs.update({dim:row.points.size for dim in spec['output_dimensions']})
        return group,kwargs

    def test_all_options_and_lane_fields_match_native(self):
        self.assertEqual(self.solvers.methods,('bracket_minimum','bracket_root'))
        self.assertGreaterEqual(len(self.rows),40)
        failures=0
        for index,row in enumerate(self.rows):
            with self.subTest(case=index,method=row.method,shape=row.points.shape):
                n=row.points.size
                expected=np.empty((n,10),order='F');used=C.c_int(-1);status=C.c_int(-1)
                self.reference(index,n,expected,C.byref(used),C.byref(status))
                self.assertEqual(status.value,0);self.assertEqual(used.value,n)
                group,kwargs=self.raw_options(row)
                raw=getattr(group,row.method)(**kwargs)
                self.assertEqual(raw.status,0);self.assertEqual(raw.outputs['used'],n)
                result=getattr(self.solvers,row.method)(self.objective(row.method),row.points,**row.options)
                self.assertEqual(result.shape,row.points.shape)
                for column,field in enumerate(FIELDS[row.method]):
                    output='native_status' if field=='status' else field
                    np.testing.assert_equal(raw.outputs[output],expected[:,column])
                    np.testing.assert_equal(getattr(result,field).ravel(order='F'),expected[:,column])
                failures+=np.count_nonzero(result.status)
        self.assertGreater(failures,0)

    def test_analytic_brackets_layouts_and_readonly_results(self):
        for name in self.solvers.methods:
            points=np.arange(-3.,3.).reshape((2,3),order='F')
            for data in (points,np.array(points,order='C'),points[::-1],points.astype('>f8')):
                data.flags.writeable=False
                r=getattr(self.solvers,name)(self.objective(name),data)
                self.assertTrue(np.all(r.success));self.assertTrue(np.all(r.status==0))
                self.assertTrue(np.all(r.xl<=2));self.assertTrue(np.all(r.xr>=2))
                if name=='bracket_root':
                    np.testing.assert_equal(r.fl,r.xl-2)
                    np.testing.assert_equal(r.fr,r.xr-2)
                    self.assertTrue(np.all(r.fl*r.fr<=0))
                else:
                    self.assertTrue(np.all(r.xl<r.xm));self.assertTrue(np.all(r.xm<r.xr))
                    self.assertTrue(np.all(r.fm<=r.fl));self.assertTrue(np.all(r.fm<=r.fr))
                for value in r.values.values():self.assertFalse(value.flags.writeable)
                with self.assertRaises(FrozenInstanceError):r.values={}
                restored=pickle.loads(pickle.dumps(r))
                np.testing.assert_equal(restored.status,r.status)
                self.assertFalse(restored.status.flags.writeable)

    def test_metadata_errors_capacities_and_input_types(self):
        for name in self.solvers.methods:
            row=next(row for row in self.rows if row.method==name and row.points.ndim==1 and row.points.size)
            group,kwargs=self.raw_options(row);calls=[]
            kwargs['f']=lambda x:calls.append(x) or x-2
            kwargs['batch_shape']=np.array([-1],dtype=np.int32)
            result=getattr(group,name)(**kwargs)
            self.assertEqual(result.status,9);self.assertFalse(calls)
            group,kwargs=self.raw_options(row)
            for dimension in group._specs[name]['output_dimensions']:
                result=getattr(group,name)(**dict(kwargs,**{dimension:row.points.size-1}))
                self.assertEqual(result.status,9);self.assertEqual(result.outputs['used'],row.points.size)
                for field in FIELDS[name]:
                    np.testing.assert_equal(result.outputs['native_status' if field=='status' else field],0)
            method=getattr(self.solvers,name)
            for data,error in ((np.ma.array([1.,2.]),ValueError),([1+1j],TypeError),(None,TypeError)):
                with self.assertRaises(error):method(self.objective(name),data)
            with self.assertRaises(ValueError):method(self.objective(name),np.empty((65536,65536,0)))
            with self.assertRaises(ValueError):method(self.objective(name),[0.],xr0=np.zeros((1,)*16))

    def test_callback_exception_reentry_concurrency_and_lazy_namespace(self):
        class Failure(BaseException):pass
        error=Failure('bracketing callback')
        def fail(x):raise error
        for name in self.solvers.methods:
            with self.assertRaises(Failure) as caught:getattr(self.solvers,name)(fail,[0.,1.])
            self.assertIs(caught.exception,error)
        def nested(x):
            inner=self.solvers.bracket_minimum(lambda z:(z-2.)**2,[0.])
            self.assertTrue(inner.success[0])
            return x-2.
        self.assertTrue(np.all(self.solvers.bracket_root(nested,[0.,1.]).success))
        def check(index):
            name=self.solvers.methods[index%2]
            return np.all(getattr(self.solvers,name)(self.objective(name),[0.,1.]).success)
        with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(pool.map(check,range(32))))
        empty=SimpleNamespace(_specs={})
        owner=SimpleNamespace(scalar_roots=empty,scalar_minimize=empty,**vars(self.owner))
        scalar=ScalarSolvers(owner)
        self.assertEqual(scalar.elementwise.methods,self.solvers.methods)
        self.assertIs(scalar.elementwise,scalar.elementwise)

    def test_strict_c11_cpp11_clients_and_error_buffers(self):
        blocks=[]
        for method in self.solvers.methods:
            group='elementwise_roots' if method=='bracket_root' else 'elementwise_minimize'
            header=fixture.ROOT/('include/scifort_generated_'+group+'.h')
            symbol='scifort_'+group+'_'+method+'_f64'
            fields=FIELDS[method]
            real_fields=set(fields)-{'nit','nfev','status','success'}
            names={field:'native_status' if field=='status' else field for field in fields}
            declarations=['double '+names[field]+'[2];' if field in real_fields else
                          'int '+names[field]+'[2];' for field in fields]
            values=dict(n='n',ndim='ndim',f='root_f' if method=='bracket_root' else 'minimum_f',
                f_context='&calls',xl0='points',xm0='points',batch_shape='grid',
                has_factor='factor_present',factor='0.',has_maxiter='0',maxiter='0',used='&used',status='&status')
            for name in ('xl0','xr0','xmin','xmax'):
                if name=='xl0' and method=='bracket_root':continue
                values.update({'n_'+name:'0','rank_'+name:'0','shape_'+name:'grid',
                               'has_'+name:'0',name:'dummy'})
            for field,output in names.items():
                values[output]=output;values['capacity_'+output]='2'
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',header.read_text())[1]
            call=symbol+'('+','.join(values[name] for name in re.findall(r'\barg_(\w+)\b',parameters))+');'
            block=['{','double points[2]={0.,1.},dummy[1]={0.};',
                'int grid[1]={2},n=2,ndim=1,calls=0,used=-99,status=-99,factor_present=0;',
                *declarations,call,'if(status || used!=2 || calls<1)return 1;',
                'for(int i=0;i<2;i++){',
                ' if(native_status[i] || success[i]!=1 || xl[i]>2. || xr[i]<2.)return 2;','}']
            block+=['grid[0]=3;calls=0;',call,'if(status!=9 || used!=0 || calls)return 3;']
            for output in names.values():block+=['for(int i=0;i<2;i++)if('+output+'[i]!=0)return 4;']
            for output in names.values():block+=['for(int i=0;i<2;i++)'+output+'[i]=123;']
            block+=['grid[0]=2;factor_present=2;used=-99;calls=0;',call,
                    'if(status!=9 || used!=-99 || calls)return 5;']
            for output in names.values():block+=['for(int i=0;i<2;i++)if('+output+'[i]!=123)return 6;']
            blocks+=block+['}']
        source=self.folder/'client.c'
        source.write_text('''#include "scifort_generated_elementwise_roots.h"
#include "scifort_generated_elementwise_minimize.h"
static double root_f(double x,void *context){(*(int*)context)++;return x-2.;}
static double minimum_f(double x,void *context){double y=x-2.;(*(int*)context)++;return y*y;}
int main(void){
'''+ '\n'.join(blocks)+'\nreturn 0;}\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            path=shutil.which(compiler)
            if not path:continue
            target=self.folder/('client-'+compiler+'.exe')
            fixture.run([path,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',fixture.ROOT/'include',source,self.path,'-o',target],cwd=self.folder)
            fixture.run([target],cwd=self.folder,env=self.environment)
