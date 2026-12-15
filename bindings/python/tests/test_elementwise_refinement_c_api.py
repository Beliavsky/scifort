# SPDX-License-Identifier: MIT
"""Generated refinement callbacks and lane diagnostics agree with native batches."""
import ctypes as C
import json
import os
import re
import shutil
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scifort import ElementwiseSolvers
import test_quadrature_c_api as fixture


class ElementwiseRefinementTests(unittest.TestCase):
    roots=('src/c_api/generated/elementwise_root_refinement_generated.f90',
           'src/c_api/generated/elementwise_minimum_refinement_generated.f90')
    build_label=os.environ.get('SCIFORT_ELEMENTWISE_REFINEMENT_BUILD_LABEL','elementwise-refinement')

    @classmethod
    def setUpClass(cls):
        from elementwise_refinement_focused import _generated as focused
        original=fixture._generated;plan=fixture.PLAN
        fixture._generated=SimpleNamespace(Quadrature=focused.Elementwise_root_refinement)
        fixture.PLAN=json.loads((fixture.ROOT/'build/elementwise-refinement-focused-plan.json').read_text())
        try:fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:fixture._generated=original;fixture.PLAN=plan
        minimum=focused.Elementwise_minimum_refinement(cls.library)
        cls.methods=(cls.raw.find_root,minimum.find_minimum)
        empty=SimpleNamespace(_specs={})
        cls.solvers=ElementwiseSolvers(SimpleNamespace(elementwise_roots=empty,
            elementwise_minimize=empty,elementwise_root_refinement=cls.raw,
            elementwise_minimum_refinement=minimum))
        source=cls.folder/'reference.f90';source.write_text(REFERENCE,encoding='ascii')
        path=cls.folder/('reference.dll' if os.name=='nt' else 'reference.so')
        fixture.run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-J',cls.folder,
            source,*cls.objects,'-o',path],cwd=cls.folder)
        cls.reference_library=C.CDLL(str(path));cls.reference=cls.reference_library.refinement_reference
        cls.reference.argtypes=[C.c_int,C.c_int,np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags='F_CONTIGUOUS'),
            C.c_int,C.c_int,np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags='F_CONTIGUOUS')]
        cls.reference.restype=None

    def options(self,which,n=3,maxiter=8,callback=None):
        bracket=np.tile(np.array([0.,2.,4.])[:,None],(1,n))
        kwargs=dict(f=(lambda x:x*x-2.) if which==0 else (lambda x:(x-2.)**2),
            bracket=np.array(bracket[:2 if which==0 else 3],order='F'),batch_shape=np.array([n]),
            maxiter=maxiter,callback=callback)
        for name in ('xatol','xrtol','fatol','frtol'):
            kwargs[name]=None;kwargs['shape_'+name]=np.empty(0,dtype=np.intc)
        spec=self.raw._specs['find_root'] if which==0 else self.minimum_spec
        kwargs.update({key:n for key in spec['output_dimensions']})
        return np.array(bracket,order='F'),kwargs

    @property
    def minimum_spec(self):
        from elementwise_refinement_focused import _generated as focused
        return focused.Elementwise_minimum_refinement(self.library)._specs['find_minimum']

    def test_native_fields_and_record_stop_semantics(self):
        for which,method in enumerate(self.methods):
            real_fields=['x','f_x','xl']+(['xm'] if which else [])+['xr','fl']+(['fm'] if which else [])+['fr']
            fields=real_fields+['nit','nfev','native_status','success']
            for n in (0,1,3):
                for stop_after in (-1,0,1):
                    for maxiter in (0,8):
                        seen=[]
                        def observer(reals,integers):
                            self.assertFalse(reals.flags.writeable);self.assertFalse(integers.flags.writeable)
                            self.assertEqual(reals.shape,(len(real_fields),));self.assertEqual(integers.shape,(4,))
                            seen.append((reals.copy(),integers.copy()))
                            return np.array([float(stop_after>=0 and integers[0]>=stop_after)])
                        bracket,kwargs=self.options(which,n,maxiter,observer)
                        reference=np.empty((n,12),order='F')
                        self.reference(which,n,bracket,stop_after,maxiter,reference)
                        result=method(**kwargs)
                        self.assertEqual(result.status,0);self.assertEqual(result.outputs['used'],n)
                        for column,field in enumerate(fields):
                            np.testing.assert_equal(result.outputs[field],reference[:,column])
                        if n==0:self.assertEqual(seen,[])

    def test_shaped_facade_tolerances_and_boolean_callbacks(self):
        for which,name in enumerate(('find_root','find_minimum')):
            method=getattr(self.solvers,name)
            width=2 if which==0 else 3
            bracket=np.broadcast_to(np.array([0.,2.,4.])[:width,None,None],(width,2,3))
            f=(lambda x:x*x-2.) if which==0 else (lambda x:(x-2.)**2)
            result=method(f,bracket,xatol=np.array([[1e-8],[2e-8]]),xrtol=np.array([1e-8]*3))
            self.assertEqual(result.shape,(2,3));self.assertTrue(np.all(result.success))
            np.testing.assert_allclose(result.x,np.sqrt(2.) if which==0 else 2.,rtol=1e-7)
            seen=[]
            def observer(state):
                seen.append(state)
                self.assertIsInstance(state.nit,int);self.assertIsInstance(state.success,bool)
                return True
            stopped=method(f,bracket,callback=observer)
            self.assertTrue(np.all(stopped.status==-4));self.assertEqual(len(seen),6)
            self.assertFalse(stopped.x.flags.writeable)
            scalar=method(f,bracket[:,0,0]);self.assertEqual(scalar.shape,())
            empty=method(f,np.empty((width,2,0)));self.assertEqual(empty.shape,(2,0))
            with self.assertRaises(TypeError):method(f,bracket,callback=lambda state:1.)
            with self.assertRaises(ValueError):method(f,np.ones((width+1,2)))

    def test_strict_c_and_cpp_clients(self):
        for which,group in enumerate(('elementwise_root_refinement','elementwise_minimum_refinement')):
            method='find_root' if which==0 else 'find_minimum'
            manifest=json.loads((fixture.ROOT/('bindings/cabi_config/'+group+'.json')).read_text())
            abi=manifest['subroutines'][method]
            header=fixture.ROOT/('include/scifort_generated_'+group+'.h')
            parameters=re.search(r'void '+abi['symbol']+r'\(([^;]+)\);',header.read_text())[1]
            real_fields=['x','f_x','xl']+(['xm'] if which else [])+['xr','fl']+(['fm'] if which else [])+['fr']
            integer_fields=['nit','nfev','native_status','success']
            values={d['name']:'1' for d in abi['dimensions']}
            values.update(endpoints=str(2 if which==0 else 3),bracket='bracket',batch_shape='grid',
                f='objective',f_context='NULL',callback='observer',callback_context='NULL',
                used='&used',status='&status',maxiter='0',has_maxiter='0')
            for field in real_fields+integer_fields:values[field]='&'+field
            for name in ('xatol','xrtol','fatol','frtol'):
                values.update({name:'dummy','shape_'+name:'grid','n_'+name:'0','rank_'+name:'0','has_'+name:'0'})
            call=abi['symbol']+'('+','.join(values[name] for name in re.findall(r'\barg_(\w+)\b',parameters))+');'
            source=['#include "'+header.name+'"','#include <stddef.h>','#include <math.h>',
                'static double objective(double x,void *context){(void)context;return '+
                    ('x*x-2.;}' if which==0 else '(x-2.)*(x-2.);}'),
                'static int observer(int nr,const double *r,int ni,const int *i,int nd,double *d,void *c){',
                '(void)r;(void)i;(void)c;if(nr!='+str(len(real_fields))+' || ni!=4 || nd!=1)return 17;',
                'd[0]=1.;return 0;}',
                'int main(void){double bracket[3]={0.,2.,4.},dummy[1]={0.};int grid[1]={1};',
                'double '+','.join(real_fields)+';', 'int '+','.join(integer_fields)+',used,status;',
                call,'if(status || used!=1 || native_status!=-4 || success)return 1;',
                call.replace('observer','NULL'),
                'if(status || used!=1 || native_status || !success || fabs(x-'+
                    ('sqrt(2.)' if which==0 else '2.')+')>1e-7)return 2;',
                'x=-71.;used=-72;',call.replace('objective','NULL'),
                'if(status!=9 || x!=-71. || used!=-72)return 3;','return 0;}']
            path=self.folder/(group+'.c');path.write_text('\n'.join(source)+'\n',encoding='ascii')
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=self.folder/(group+'-'+compiler+'.exe')
                fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',path,self.path,'-o',executable],cwd=self.folder)
                fixture.run([executable],cwd=self.folder,env=self.environment)

    def test_absence_exceptions_nested_and_concurrent_calls(self):
        for which,method in enumerate(self.methods):
            _,kwargs=self.options(which)
            result=method(**kwargs);self.assertEqual(result.status,0)
            error=KeyboardInterrupt('refinement stop callback')
            def fail(*args):raise error
            kwargs['callback']=fail
            with self.assertRaises(KeyboardInterrupt) as caught:method(**kwargs)
            self.assertIs(caught.exception,error)
            _,inner=self.options(which,n=1)
            def nested(reals,integers):
                self.assertEqual(method(**inner).status,0)
                return np.array([0.])
            kwargs['callback']=nested
            self.assertEqual(method(**kwargs).status,0)
            def work(index):return method(**inner).outputs['x'][0]
            with ThreadPoolExecutor(max_workers=4) as pool:
                results=list(pool.map(work,range(16)))
            np.testing.assert_equal(results,np.repeat(results[0],16))


REFERENCE='''module refinement_reference_module
use iso_c_binding,only:c_int,c_double
use scifort_kinds,only:dp
use scifort_optimize_root_scalar,only:find_root_batch,find_root_result
use scifort_optimize_minimize_scalar,only:find_minimum_batch,find_minimum_result
implicit none
contains
recursive subroutine refinement_reference(which,n,bracket,stop_after,maxiter,values) bind(c)
 integer(c_int),value,intent(in)::which,n,stop_after,maxiter !! method, lanes, stop index, limit
 real(c_double),intent(in)::bracket(3,n) !! initial bracket columns
 real(c_double),intent(out)::values(n,12) !! primitive record fields by column
 type(find_root_result),allocatable::roots(:)
 type(find_minimum_result),allocatable::minima(:)
 integer::i
 values=0
 if(which==0)then
  call find_root_batch(root,bracket(1:2,:),[n],maxiter=maxiter,callback=root_observer,res=roots)
  do i=1,n
   values(i,1:10)=[roots(i)%x,roots(i)%f_x,roots(i)%xl,roots(i)%xr,roots(i)%fl,roots(i)%fr, &
    real(roots(i)%nit,dp),real(roots(i)%nfev,dp),real(roots(i)%status,dp),merge(1._dp,0._dp,roots(i)%success)]
  end do
 else
  call find_minimum_batch(minimum,bracket,[n],maxiter=maxiter,callback=minimum_observer,res=minima)
  do i=1,n
   values(i,:)=[minima(i)%x,minima(i)%f_x,minima(i)%xl,minima(i)%xm,minima(i)%xr, &
    minima(i)%fl,minima(i)%fm,minima(i)%fr,real(minima(i)%nit,dp),real(minima(i)%nfev,dp), &
    real(minima(i)%status,dp),merge(1._dp,0._dp,minima(i)%success)]
  end do
 end if
contains
 recursive subroutine root_observer(state,stop)
  type(find_root_result),intent(in)::state !! borrowed lane diagnostics
  logical,intent(out)::stop !! stop this lane
  stop=stop_after>=0.and.state%nit>=stop_after
 end subroutine
 recursive subroutine minimum_observer(state,stop)
  type(find_minimum_result),intent(in)::state !! borrowed lane diagnostics
  logical,intent(out)::stop !! stop this lane
  stop=stop_after>=0.and.state%nit>=stop_after
 end subroutine
end subroutine
recursive function root(x)result(y)
 real(dp),intent(in)::x !! evaluation point
 real(dp)::y
 y=x*x-2
end function
recursive function minimum(x)result(y)
 real(dp),intent(in)::x !! evaluation point
 real(dp)::y
 y=(x-2)**2
end function
end module
'''
