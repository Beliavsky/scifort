# SPDX-License-Identifier: MIT
"""Generated independently shaped real arguments retain native solver behavior."""
import importlib
import json
import os
import re
import shutil
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import unittest
import numpy as np
from scifort import ElementwiseSolvers
import test_quadrature_c_api as fixture


METHODS=('find_root_arguments','find_minimum_arguments',
         'bracket_root_arguments','bracket_minimum_arguments')


class ElementwiseArgumentsTests(unittest.TestCase):
    roots=tuple('src/c_api/generated/'+name+'_generated.f90' for name in
        ('elementwise_argument_ownership','elementwise_real_arguments',
         'elementwise_argument_roots','elementwise_argument_minimize'))
    build_label=os.environ.get('SCIFORT_ELEMENTWISE_ARGUMENT_BUILD_LABEL','elementwise-arguments')

    @classmethod
    def setUpClass(cls):
        package=os.environ.get('SCIFORT_ELEMENTWISE_ARGUMENT_PACKAGE','scifort')
        generated=importlib.import_module(package+'._generated')
        original,plan=fixture._generated,fixture.PLAN
        fixture._generated=SimpleNamespace(Quadrature=generated.Elementwise_argument_roots)
        selected=os.environ.get('SCIFORT_ELEMENTWISE_ARGUMENT_PLAN')
        if selected:fixture.PLAN=json.loads((fixture.ROOT/selected).read_text())
        try:fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:fixture._generated,fixture.PLAN=original,plan
        cls.minimum=generated.Elementwise_argument_minimize(cls.library)
        cls.owners=generated.Elementwise_arguments(cls.library)
        empty=SimpleNamespace(_specs={})
        cls.solvers=ElementwiseSolvers(SimpleNamespace(elementwise_roots=empty,
            elementwise_minimize=empty,elementwise_argument_roots=cls.raw,
            elementwise_argument_minimize=cls.minimum,elementwise_arguments=cls.owners))

    def test_all_four_methods_broadcast_independent_arguments(self):
        source=np.array([[0.1],[0.2]])
        row=self.solvers.argument(source)
        column=self.solvers.argument([1.,2.,3.])
        source[:]=99.
        expected=np.array([[1.1,2.1,3.1],[1.2,2.2,3.2]])
        try:
            for i,name in enumerate(METHODS):
                with self.subTest(method=name):
                    trace=[]
                    def objective(x,parameters):
                        self.assertFalse(x.flags.writeable)
                        self.assertFalse(parameters.flags.writeable)
                        self.assertEqual(parameters.shape,(2,x.size))
                        trace.append(x.size)
                        delta=x-parameters.sum(axis=0)
                        return delta if i%2==0 else delta**2
                    if i<2:
                        points=[-5.,5.] if i==0 else [-10.,0.,10.]
                        initial=np.broadcast_to(np.array(points)[:,None,None],(len(points),2,3))
                        options=dict(xatol=np.full((2,1),1e-8))
                    else:
                        initial=np.full((2,3),-5. if i==2 else 0.)
                        options=(dict(xr0=5.) if i==2 else dict(xl0=-10.,xr0=10.))
                    result=getattr(self.solvers,name)(objective,initial,[row,column],**options)
                    self.assertEqual(result.shape,(2,3))
                    self.assertTrue(np.all(result.success))
                    self.assertTrue(trace)
                    self.assertFalse(result.xl.flags.writeable)
                    if i<2:np.testing.assert_allclose(result.x,expected,atol=1e-6)
                    elif i==2:
                        self.assertTrue(np.all(result.xl<=expected))
                        self.assertTrue(np.all(result.xr>=expected))
                    else:
                        self.assertTrue(np.all(result.fm<=result.fl))
                        self.assertTrue(np.all(result.fm<=result.fr))
        finally:row.close();column.close()

    def test_shapes_empty_errors_and_stopping(self):
        for shape in [(),(2,), (2,1), (1,)*14+(2,)]:
            values=np.full(shape,2.)
            handle=self.solvers.argument(values)
            try:
                bracket=np.broadcast_to(np.array([0.,4.]).reshape((2,)+(1,)*len(shape)),(2,)+shape)
                result=self.solvers.find_root_arguments(lambda x,p:x-p[0],bracket,[handle])
                self.assertEqual(result.shape,shape)
                np.testing.assert_allclose(result.x,2.)
            finally:handle.close()
        handle=self.solvers.argument(np.empty((2,0)))
        try:
            def unexpected(*args):raise AssertionError('empty objective evaluated')
            result=self.solvers.find_root_arguments(unexpected,np.empty((2,2,0)),[handle])
            self.assertEqual(result.shape,(2,0))
        finally:handle.close()
        handle=self.solvers.argument(2.)
        try:
            stop=self.solvers.find_root_arguments(lambda x,p:x-p[0],[0.,4.],[handle],
                callback=lambda state:True)
            self.assertEqual(stop.status.item(),-4)
            error=KeyboardInterrupt('original parameterized objective error')
            def fail(x,p):raise error
            with self.assertRaises(KeyboardInterrupt) as caught:
                self.solvers.find_root_arguments(fail,[0.,4.],[handle])
            self.assertIs(caught.exception,error)
            with self.assertRaises((TypeError,ValueError)):
                self.solvers.find_root_arguments(lambda x,p:x,[0.,4.],[None])
        finally:handle.close()

    def test_snapshot_closure_nested_and_concurrent_calls(self):
        def work(target):
            handle=self.solvers.argument(float(target))
            try:
                def objective(x,parameters):
                    handle.close()
                    return x-parameters[0]-parameters[1]
                result=self.solvers.find_root_arguments(objective,[0.,20.],[handle,handle])
                self.assertTrue(handle.closed)
                self.assertTrue(result.success.item())
                self.assertAlmostEqual(result.x.item(),2*target)
                return result.x.item()
            finally:handle.close()
        with ThreadPoolExecutor(max_workers=4) as pool:
            np.testing.assert_allclose(list(pool.map(work,range(1,9))),np.arange(1,9)*2)
        handle=self.solvers.argument(2.)
        try:
            def outer(x,p):
                inner=self.solvers.find_root_arguments(lambda a,b:a-b[0],[0.,4.],[handle])
                self.assertAlmostEqual(inner.x.item(),2.)
                return x-p[0]
            self.assertTrue(self.solvers.find_root_arguments(outer,[0.,4.],[handle]).success.item())
        finally:handle.close()

    def test_strict_c_cpp_clients_and_callback_error_buffers(self):
        for i,name in enumerate(METHODS):
            family='roots' if i%2==0 else 'minimize'
            stem='elementwise_argument_'+family
            policy=json.loads((fixture.ROOT/('bindings/cabi_config/'+stem+'.json')).read_text())
            abi=policy['subroutines'][name]
            header=fixture.ROOT/('include/scifort_generated_'+stem+'.h')
            parameters=re.search(r'void '+abi['symbol']+r'\(([^;]+)\);',header.read_text())[1]
            fields=[f for f in abi['shapes'] if abi['shapes'][f][0].startswith('capacity_')]
            integers={'nit','nfev','native_status','success'}
            mapping={d['name']:'6' for d in abi['dimensions']}
            mapping.update(n='n',ndim='2',endpoints=str(2 if i==0 else 3),narguments='2',
                bracket='bracket',xl0='initial',xm0='initial',batch_shape='grid',arguments='items',
                f_args='objective',f_args_context='&failed',callback='NULL',callback_context='NULL',
                has_maxiter='0',maxiter='0',status='&status',used='&used')
            mapping.update({field:field for field in fields})
            for arg in abi['optional_arrays']:
                mapping.update({arg:'dummy','has_'+arg:'0','shape_'+arg:'grid',
                    'n_'+arg:'0','rank_'+arg:'0'})
            call=abi['symbol']+'('+','.join(mapping[n] for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
            owner_header=(fixture.ROOT/'include/scifort_generated_elementwise_real_arguments.h').read_text()
            params=re.search(r'void scifort_elementwise_real_argument_from_values_f64\(([^;]+)\);',owner_header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            def construct(destination,values,shape,count,rank):
                args=dict(destination=destination,values=values,values_shape=shape,n=count,
                          rank_values=rank,status='&status')
                return 'scifort_elementwise_real_argument_from_values_f64('+','.join(args[n] for n in names)+');'
            real_fields=[f for f in fields if f not in integers]
            declarations=['double '+','.join(f+'[6]' for f in real_fields)+';',
                          'int '+','.join(f+'[6]' for f in fields if f in integers)+';']
            expression='d' if i%2==0 else 'd*d'
            lines=['#include "'+header.name+'"',
                '#include "scifort_generated_elementwise_argument_ownership.h"',
                '#include "scifort_generated_elementwise_real_arguments.h"',
                '#include <stddef.h>',
                'static int objective(int n,const double*x,int rows,int cols,const double*p,int m,double*y,void*context){',
                'if(*(int*)context){return 17;}if(rows!=2||cols!=n||m!=n){return 18;}',
                'for(int j=0;j<n;j++){double d=x[j]-p[2*j]-p[2*j+1];y[j]='+expression+';}',
                'return 0;}',
                'int main(void){void*a=NULL,*b=NULL,*items[2];int status,used,n=6,failed=0;',
                'int grid[2]={2,3},row_shape[2]={2,1},col_shape[1]={3};',
                'double row[2]={.1,.2},col[3]={1,2,3},bracket[18],initial[6],dummy[1]={0};',
                *declarations,
                'scifort_elementwise_real_argument_create(&a,&status);if(status){return 1;}',
                'scifort_elementwise_real_argument_create(&b,&status);if(status){return 2;}',
                construct('a','row','row_shape','2','2'),'if(status){return 3;}',
                construct('b','col','col_shape','3','1'),'if(status){return 4;}',
                'items[0]=a;items[1]=b;',
                'for(int j=0;j<6;j++){initial[j]='+('-5.' if i==2 else '0.')+';',
                ('bracket[2*j]=-5.;bracket[2*j+1]=5.;' if i==0 else
                 'bracket[3*j]=-10.;bracket[3*j+1]=0.;bracket[3*j+2]=10.;'),'}',
                '(void)initial;(void)bracket;',call,
                'if(status||used!=6){return 5;}',
                'for(int j=0;j<6;j++){if(!success[j]||native_status[j]){return 6;}}',
                'failed=1;used=-72;'+real_fields[0]+'[0]=-71.;',call,
                'if(status!=8||used!=-72||'+real_fields[0]+'[0]!=-71.){return 7;}',
                'scifort_elementwise_real_argument_destroy(&a,&status);if(status){return 8;}',
                'scifort_elementwise_real_argument_destroy(&b,&status);if(status){return 9;}',
                'return 0;}']
            source=self.folder/(name+'-client.c')
            source.write_text('\n'.join(lines)+'\n',encoding='ascii')
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=self.folder/(name+'-'+compiler+'.exe')
                fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main(verbosity=2)
