# SPDX-License-Identifier: MIT
"""Packed objective C/Python calls match the original shaped native dispatchers."""
import ctypes as C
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

METHODS=('find_root_vectorized','find_minimum_vectorized','bracket_root_vectorized','bracket_minimum_vectorized')
FIELDS=(('x','f_x','xl','xr','fl','fr','nit','nfev','native_status','success'),
 ('x','f_x','xl','xm','xr','fl','fm','fr','nit','nfev','native_status','success'),
 ('xl','xr','fl','fr','nfev','nit','native_status','success'),
 ('xl','xm','xr','fl','fm','fr','nit','nfev','native_status','success'))

class ElementwiseVectorizedTests(unittest.TestCase):
    roots=('src/c_api/generated/elementwise_vectorized_roots_generated.f90',
           'src/c_api/generated/elementwise_vectorized_minimize_generated.f90')
    build_label=os.environ.get('SCIFORT_ELEMENTWISE_VECTORIZED_BUILD_LABEL','elementwise-vectorized')

    @classmethod
    def setUpClass(cls):
        from elementwise_vectorized_focused import _generated as focused
        original=fixture._generated;plan=fixture.PLAN
        fixture._generated=SimpleNamespace(Quadrature=focused.Elementwise_vectorized_roots)
        fixture.PLAN=json.loads((fixture.ROOT/'build/elementwise-vectorized-focused-plan.json').read_text())
        try:fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:fixture._generated=original;fixture.PLAN=plan
        cls.minimum=focused.Elementwise_vectorized_minimize(cls.library)
        empty=SimpleNamespace(_specs={})
        cls.solvers=ElementwiseSolvers(SimpleNamespace(elementwise_roots=empty,elementwise_minimize=empty,
            elementwise_vectorized_roots=cls.raw,elementwise_vectorized_minimize=cls.minimum))
        cls.methods=tuple(getattr(cls.raw if i%2==0 else cls.minimum,name) for i,name in enumerate(METHODS))
        source=cls.folder/'reference.f90';source.write_text(reference_source(),encoding='ascii')
        path=cls.folder/('reference.dll' if os.name=='nt' else 'reference.so')
        fixture.run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-J',cls.folder,
            source,*cls.objects,'-o',path],cwd=cls.folder)
        native_test=cls.folder/('native-optional-dispatch.exe' if os.name=='nt' else 'native-optional-dispatch')
        fixture.run([cls.compiler,*cls.flags,'-I',cls.folder,'-J',cls.folder,
            fixture.ROOT/'test/test_optimize_vectorized_optional_dispatch.f90',*cls.objects,'-o',native_test],
            cwd=cls.folder)
        output=fixture.run([native_test],cwd=cls.folder,env=cls.environment)
        (cls.folder/'native-optional-dispatch.log').write_text(output,encoding='ascii')
        cls.reference_library=C.CDLL(str(path));cls.reference=cls.reference_library.vectorized_reference
        cls.reference.argtypes=[C.c_int,C.c_int,C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags='F_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc,ndim=1,flags='C_CONTIGUOUS'),C.POINTER(C.c_int)]
        cls.reference.restype=None

    def options(self,which,with_args,n=6):
        name=METHODS[which];bridge=self.raw if which%2==0 else self.minimum
        spec=bridge._specs[name];trace=[]
        def objective(x):
            self.assertEqual(x.ndim,1);self.assertFalse(x.flags.writeable);trace.append(x.size)
            return x*x-2. if which%2==0 else (x-2.)**2
        def parameterized(x,args):
            self.assertEqual(args.shape,(1,x.size));self.assertFalse(args.flags.writeable)
            trace.append(x.size)
            return x-args[0] if which%2==0 else (x-args[0])**2
        inputs=dict(f=None if with_args else objective,f_args=parameterized if with_args else None,
            args=np.array([3.,5.,7.]).reshape(1,1,3).ravel(order='F') if with_args else None,
            shape_args=np.array([1,1,3] if with_args else [],dtype=np.intc),
            batch_shape=np.array([2,3] if n else [2,0],dtype=np.intc),maxiter=12)
        if which<2:
            width=2 if which==0 else 3
            inputs['bracket']=np.tile(np.array([0.,10.] if width==2 else [0.,5.,10.])[:,None],(1,n))
            inputs['callback']=None
        else:inputs['xl0' if which==2 else 'xm0']=np.full(n,0. if which==2 else 5.)
        for arg in spec['optional_arrays']:
            if arg=='args':continue
            value=(np.full((2,1),1e-8) if arg=='xatol' else
                   np.array([[1.5],[2.]]) if arg=='factor' else None)
            inputs[arg]=None if value is None else value.ravel(order='F')
            inputs['shape_'+arg]=np.array([] if value is None else value.shape,dtype=np.intc)
        inputs.update({dimension:n for dimension in spec['output_dimensions']})
        return inputs,trace

    def test_all_fields_and_packed_callback_sizes_match_native(self):
        for which,method in enumerate(self.methods):
            for with_args in (False,True):
                with self.subTest(method=METHODS[which],parameters=with_args):
                    values=np.empty((6,12),order='F');trace=np.zeros(128,dtype=np.intc);used=C.c_int()
                    self.reference(which,int(with_args),6,values,trace,C.byref(used))
                    inputs,actual_trace=self.options(which,with_args)
                    result=method(**inputs)
                    self.assertEqual(result.status,0);self.assertEqual(result.outputs['used'],6)
                    self.assertEqual(actual_trace,list(trace[:used.value]))
                    for column,field in enumerate(FIELDS[which]):
                        np.testing.assert_equal(result.outputs[field],values[:,column])

    def test_shaped_facade_parameters_stopping_and_reentry(self):
        self.assertEqual(self.solvers.methods,tuple(sorted(METHODS)))
        for which,name in enumerate(METHODS):
            method=getattr(self.solvers,name)
            objective=(lambda x:x*x-2.) if which%2==0 else (lambda x:(x-2.)**2)
            if which<2:
                row=np.array([0.,4.]) if which==0 else np.array([0.,2.,4.])
                initial=np.broadcast_to(row[:,None,None],(row.size,2,3))
                options=dict(xatol=np.full((2,1),1e-8),xrtol=np.full(3,1e-8))
            else:
                initial=np.full((2,3),0. if which==2 else 2.)
                options=dict(factor=np.array([[1.5],[2.]]))
            result=method(objective,initial,**options)
            self.assertEqual(result.shape,(2,3));self.assertTrue(np.all(result.success))
            self.assertFalse(result.xl.flags.writeable)
            if which<2:
                np.testing.assert_allclose(result.x,np.sqrt(2.) if which==0 else 2.,rtol=1e-7,atol=1e-7)
                seen=[]
                def stop(state):
                    seen.append(state);self.assertIsInstance(state.nfev,int)
                    return True
                stopped=method(objective,initial,callback=stop)
                self.assertTrue(np.all(stopped.status==-4));self.assertEqual(len(seen),6)
            parameters=np.array([1.5,2.,2.5]).reshape(1,1,3)
            def parameterized(x,args):return x-args[0] if which%2==0 else (x-args[0])**2
            result=method(None,initial,args=parameters,f_args=parameterized,**options)
            self.assertTrue(np.all(result.success))
            if which<2:np.testing.assert_allclose(result.x,np.broadcast_to(parameters[0],(2,3)),rtol=1e-7)
            shape=(2,0) if which>=2 else (initial.shape[0],2,0)
            self.assertEqual(method(objective,np.empty(shape)).shape,(2,0))
        inner=lambda: self.solvers.find_root_vectorized(lambda x:x*x-2.,[0.,4.]).x.item()
        def nested(x):
            self.assertAlmostEqual(inner(),np.sqrt(2.))
            return x*x-2.
        self.assertTrue(self.solvers.find_root_vectorized(nested,[0.,4.]).success.item())
        with ThreadPoolExecutor(max_workers=4) as pool:
            values=list(pool.map(lambda _:inner(),range(16)))
        np.testing.assert_allclose(values,np.sqrt(2.))

    def test_strict_c_cpp_clients_and_error_buffers(self):
        for which,name in enumerate(METHODS):
            group='elementwise_vectorized_'+('roots' if which%2==0 else 'minimize')
            abi=json.loads((fixture.ROOT/('bindings/cabi_config/'+group+'.json')).read_text())['subroutines'][name]
            header=fixture.ROOT/('include/scifort_generated_'+group+'.h')
            parameters=re.search(r'void '+abi['symbol']+r'\(([^;]+)\);',header.read_text())[1]
            real_fields=[f for f in FIELDS[which] if f not in ('nit','nfev','native_status','success')]
            integers=['nit','nfev','native_status','success']
            values={d['name']:'1' for d in abi['dimensions']}
            values.update(n='n',endpoints='endpoints',bracket='bracket',xl0='initial',xm0='initial',
                batch_shape='grid',f='objective',f_context='&failed',f_args='NULL',f_args_context='NULL',
                callback='NULL',callback_context='NULL',maxiter='64',has_maxiter='1',used='&used',status='&status')
            values.update({field:'&'+field for field in real_fields+integers})
            for argument in abi['optional_arrays']:
                values.update({argument:'dummy','has_'+argument:'0','shape_'+argument:'grid',
                    'n_'+argument:'0','rank_'+argument:'0'})
            call=abi['symbol']+'('+','.join(values[n] for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
            expression='x[i]*x[i]-2.' if which%2==0 else '(x[i]-2.)*(x[i]-2.)'
            source=['#include "'+header.name+'"','#include <stddef.h>',
                'static int objective(int n,const double*x,int m,double*y,void*context){',
                'if(*(int*)context){return 17;}if(n!=m){return 18;}',
                'for(int i=0;i<n;i++){y[i]='+expression+';}return 0;}',
                'int main(void){double bracket[3]='+('{0.,4.,0.}' if which==0 else '{0.,2.,4.}')+';',
                'double initial[1]={'+('0.' if which==2 else '2.')+'},dummy[1]={0.};int grid[1]={1};',
                'double '+','.join(real_fields)+';',
                'int '+','.join(integers)+',used,status,failed=0,n=1,endpoints='+str(2 if which==0 else 3)+';',
                '(void)initial;(void)bracket;(void)endpoints;',
                call,'if(status || used!=1 || native_status || !success)return 1;',
                'failed=1;used=-72;'+real_fields[0]+'=-71.;',call,
                'if(status!=8 || used!=-72 || '+real_fields[0]+'!=-71.)return 2;',
                'failed=0;',call.replace('objective','NULL'),
                'if(status || used!=1 || native_status!=-5 || success)return 3;',
                'n='+str(abi['dimension_maxima']['n']+1)+';used=-72;'+real_fields[0]+'=-71.;',call,
                'if(status!=9 || used!=-72 || '+real_fields[0]+'!=-71.)return 4;']
            if which<2:
                source+=['n=1;endpoints='+str(3 if which==0 else 4)+';',call,
                    'if(status!=9 || used!=-72 || '+real_fields[0]+'!=-71.)return 5;']
            source+=['return 0;}']
            path=self.folder/(name+'.c');path.write_text('\n'.join(source)+'\n',encoding='ascii')
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                target=self.folder/(name+'-'+compiler+'.exe')
                fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',path,self.path,'-o',target],cwd=self.folder)
                fixture.run([target],cwd=self.folder,env=self.environment)

    def test_empty_absence_failure_and_exception_identity(self):
        for which,method in enumerate(self.methods):
            inputs,trace=self.options(which,False,n=0)
            result=method(**inputs);self.assertEqual(result.status,0);self.assertEqual(result.outputs['used'],0)
            self.assertEqual(trace,[])
            inputs,_=self.options(which,False);inputs['f']=None
            result=method(**inputs);self.assertEqual(result.status,0)
            np.testing.assert_equal(result.outputs['native_status'],-5)
            inputs,_=self.options(which,False)
            error=KeyboardInterrupt('packed objective')
            def fail(values):raise error
            inputs['f']=fail
            with self.assertRaises(KeyboardInterrupt) as caught:method(**inputs)
            self.assertIs(caught.exception,error)


def reference_source():
    lines=['module vectorized_reference_module','use iso_c_binding,only:c_int,c_double',
        'use scifort_kinds,only:dp',
        'use scifort_optimize_root_scalar,only:find_root_vectorized_into,bracket_root_vectorized_into, &',
        ' find_root_result,bracket_root_result',
        'use scifort_optimize_minimize_scalar,only:find_minimum_vectorized_into, &',
        ' bracket_minimum_vectorized_into,find_minimum_result,bracket_minimum_result',
        'implicit none','contains',
        'recursive subroutine vectorized_reference(which,with_args,n,values,trace,used) bind(c)',
        ' integer(c_int),value,intent(in)::which,with_args,n !! method, parameter mode, flat size',
        ' real(c_double),intent(out)::values(n,12) !! native record fields by column',
        ' integer(c_int),intent(out)::trace(128),used !! packed callback lengths and count',
        ' type(find_root_result)::rr(2,3)',' type(find_minimum_result)::rm(2,3)',
        ' type(bracket_root_result)::br(2,3)',' type(bracket_minimum_result)::bm(2,3)',
        ' real(dp)::pairs(2,2,3),triples(3,2,3),points(2,3),args(1,1,3),tolerance(2,1),growth(2,1)',
        ' integer::i,j,row',' values=0',' trace=0',' used=0',' if(n/=6)return',
        ' pairs(1,:,:)=0',' pairs(2,:,:)=10',
        ' triples(1,:,:)=0',' triples(2,:,:)=5',' triples(3,:,:)=10',
        ' args(1,1,:)=[3._dp,5._dp,7._dp]',' tolerance=1e-8_dp',
        ' growth(:,1)=[1.5_dp,2._dp]',' select case(which)']
    for which,(method,var) in enumerate(zip(METHODS,('rr','rm','br','bm'))):
        target=method.replace('_vectorized','_vectorized_into')
        initial='bracket='+('pairs' if which==0 else 'triples') if which<2 else ('xl0=points' if which==2 else 'xm0=points')
        options=',maxiter=12'+(',xatol=tolerance' if which<2 else ',factor=growth')
        lines+=[' case('+str(which)+')']
        if which>=2:lines+=['  points='+('0' if which==2 else '5')]
        lines+=['  if(with_args==1)then',
            '   call '+target+'('+initial+',res='+var+options+', &',
            '    args=args,f_args=parameterized)', '  else',
            '   call '+target+'(f=objective,'+initial+',res='+var+options+')','  end if',
            '  do j=1,3','   do i=1,2','    row=i+2*(j-1)']
        fields=FIELDS[which]
        pieces=[]
        for field in fields:
            field='status' if field=='native_status' else field
            item=var+'(i,j)%'+field
            if field=='success':item='merge(1._dp,0._dp,'+item+')'
            elif field in ('nit','nfev','status'):item='real('+item+',dp)'
            pieces.append(item)
        lines+=['    values(row,1:'+str(len(fields))+')=[ &']
        for i in range(0,len(pieces),3):lines+=['     '+','.join(pieces[i:i+3])+(', &' if i+3<len(pieces) else ']')]
        lines+=['   end do','  end do']
    lines+=[' end select','contains',
        ' recursive subroutine objective(x,y)',
        '  real(dp),intent(in)::x(:) !! shape (m); packed active points, m=size(x)',
        '  real(dp),intent(out)::y(:) !! shape (m); objective values',
        '  used=used+1','  trace(used)=size(x)',
        '  if(mod(which,2)==0)then','   y=x*x-2','  else','   y=(x-2)**2','  end if',' end subroutine',
        ' recursive subroutine parameterized(x,params,y)',
        '  real(dp),intent(in)::x(:) !! shape (m); packed points, m=size(x)',
        '  real(dp),intent(in)::params(:,:) !! shape (1,m); parameter columns',
        '  real(dp),intent(out)::y(:) !! shape (m); objective values',
        '  used=used+1','  trace(used)=size(x)',
        '  if(mod(which,2)==0)then','   y=x-params(1,:)','  else','   y=(x-params(1,:))**2',
        '  end if',' end subroutine','end subroutine','end module']
    assert max(map(len,lines))<=132
    return '\n'.join(lines)+'\n'
