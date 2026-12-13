# SPDX-License-Identifier: MIT
"""All native global-interpolation overloads, ownership and transactional updates."""
import copy
import pickle
import shutil
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scipy import interpolate as reference
from scifort import _generated
from scifort.interpolate import GLOBAL_INTERPOLATION_GROUPS, Interpolation
import test_quadrature_c_api as fixture


class GlobalInterpolationTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',) + tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GLOBAL_INTERPOLATION_GROUPS)
    build_label = 'global-interpolation-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated,g[0].upper()+g[1:])(cls.library)
                      for g in GLOBAL_INTERPOLATION_GROUPS}
        cls.api = Interpolation(cls.groups)

    def outputs(self, result):
        self.assertEqual(result.status,0)
        return result.outputs

    def handle(self, label):
        h=self.outputs(getattr(self.groups['interpolate_global_ownership'],label+'_create')())['handle']
        self.addCleanup(h.close)
        return h

    def assert_close(self, actual, expected, tolerance=4e-10):
        np.testing.assert_allclose(actual,expected,rtol=tolerance,atol=tolerance)

    def factory(self, family):
        return getattr(self.api,{'barycentric':'barycentric_interpolator',
            'krogh':'krogh_interpolator','floater':'floater_hormann_interpolator'}[family])

    def oracle(self, family):
        return {'barycentric':reference.BarycentricInterpolator,'krogh':reference.KroghInterpolator,
                'floater':reference.FloaterHormannInterpolator}[family]

    def test_every_constructor_and_method_overload(self):
        x=np.linspace(-1,1,6);q=np.array([-.7,.2,.8]);y=1+x*x
        for family in ('barycentric','krogh','floater'):
            constructors=self.groups['interpolate_barycentric' if family=='barycentric' else 'interpolate_global']
            for kind in ('real','complex'):
                label=family+'_'+kind;raw=self.groups['interpolate_'+label];h=self.handle(label)
                self.assertFalse(self.outputs(raw.valid(h))['values'])
                for matrix in (False,True):
                    data=np.column_stack((y,2*y)) if matrix else y
                    if kind=='complex':data=data*(1+2j)
                    self.outputs(getattr(constructors,label+('_matrix' if matrix else '_vector'))(
                        x,data,destination=h))
                    want=self.oracle(family)(x,data)
                    channels=2 if matrix else 1
                    self.assertTrue(self.outputs(raw.valid(h))['values'])
                    self.assertEqual(self.outputs(raw.channels(h))['values'],channels)
                    self.assert_close(self.outputs(raw.nodes(h,n_values1=6))['values'],x)
                    self.assert_close(self.outputs(raw.evaluate(h,q,n_values1=3,
                        n_values2=channels))['values'],want(q).reshape(3,channels))
                    self.assert_close(self.outputs(raw.value(h,.2))['values'],
                                      np.asarray(want(.2)).ravel()[0])
                    self.assertEqual(self.outputs(raw.value(h,.2,channel=0))['values'],0)
                    if family!='floater':
                        self.assert_close(self.outputs(raw.derivative(h,.2,nu=2,
                            channel=channels))['values'],np.asarray(want.derivative(.2,2)).ravel()[-1])
                    if family=='krogh':
                        self.assert_close(self.outputs(raw.derivatives(h,q,der=7,n_values1=7,
                            n_values2=3,n_values3=channels))['values'],want.derivatives(q,der=7).reshape(7,3,channels))
                    if family!='krogh':
                        weights=self.outputs(raw.weights(h,n_values1=6))['values']
                        self.assertAlmostEqual(max(abs(weights)),1.)
                        self.assertTrue(np.all(weights!=0))
                    if family=='floater':self.assertEqual(self.outputs(raw.degree(h))['values'],3)

    def test_facades_reference_shapes_layouts_and_orders(self):
        x=np.array([-.8,-.4,0.,.3,.7,1.]);query=np.linspace(-1,1.2,12).reshape(3,4)
        for family in ('barycentric','krogh','floater'):
            for complex_data in (False,True):
                for tensor in (False,True):
                    y=np.sin(x)
                    if tensor:y=y[:,None,None]*np.arange(1.,5.).reshape(1,2,2)
                    if complex_data:y=y*(1+2j)
                    dtype='>c16' if complex_data else '>f8'
                    with self.factory(family)(x.astype('>f8'),y.astype(dtype)) as fit:
                        want=self.oracle(family)(x,y)
                        self.assert_close(fit(query[:,::-1])[:,::-1],want(query))
                        self.assert_close(fit(.2),want(.2))
                        self.assertEqual(fit(np.empty((2,0))).shape,(2,0)+y.shape[1:])
                        if family!='floater':
                            for nu in (0,1,2,5,6,10):
                                self.assert_close(fit(query,nu),want.derivative(query,nu))
                                self.assert_close(fit.derivative(query,nu),want.derivative(query,nu))
                        if family=='krogh':
                            for count in (0,1,6,8):
                                self.assert_close(fit.derivatives(query,count),want.derivatives(query,count))
                            self.assert_close(fit.derivatives(query),want.derivatives(query))
                        saved=fit.nodes;saved[:]=999
                        self.assert_close(fit.nodes,x)

    def test_krogh_repeated_nodes_and_conveniences(self):
        x=[0.,0.,1.,2.];y=np.array([1.,0.,2.,5.]);q=np.linspace(-.5,2.5,15).reshape(3,5)
        for multiplier in (1.,1+2j):
            with self.api.krogh_interpolator(x,y*multiplier) as fit:
                self.assert_close(fit(q),multiplier*(q*q+1))
                self.assert_close(fit.derivative(q),multiplier*2*q)
                self.assert_close(fit.derivatives(q,4),reference.KroghInterpolator(x,y*multiplier).derivatives(q,4))
            self.assert_close(self.api.krogh_interpolate(x,y*multiplier,q),multiplier*(q*q+1))
        x=np.array([1.,-.5,0.,2.]);y=x**3-2*x
        for multiplier in (1.,1+3j):
            self.assert_close(self.api.barycentric_interpolate(x,y*multiplier,q),multiplier*(q**3-2*q))
            self.assert_close(self.api.barycentric_interpolate(x,y*multiplier,q,nu=2),multiplier*6*q)
        with self.assertRaises(ValueError):self.api.krogh_interpolator([0.,1.,0.],[1.,2.,3.])

    def test_floater_degrees_direction_and_polynomial_limit(self):
        x=np.array([0.,.1,.4,.9,1.7,2.]);q=np.linspace(-.1,2.1,25)
        for degree in range(6):
            for reverse in (False,True):
                xx=x[::-1] if reverse else x
                y=np.sin(xx)
                for multiplier in (1.,1+2j):
                    with self.api.floater_hormann_interpolator(xx,y*multiplier,d=degree) as fit:
                        self.assert_close(fit(q),reference.FloaterHormannInterpolator(xx,y*multiplier,d=degree)(q))
                        self.assertEqual(fit.degree,degree)
                        self.assert_close(fit(xx),y*multiplier)
                        if degree==5:self.assert_close(fit(q),reference.BarycentricInterpolator(xx,y*multiplier)(q))
        with self.api.floater_hormann_interpolator([2.],[3+4j],d=0) as fit:
            self.assert_close(fit(q),np.full_like(q,3+4j,dtype=complex))

    def test_mutation_channel_changes_insertion_and_rollback(self):
        x=np.array([0.,.5,1.,1.5]);q=np.array([.2,.7,1.3])
        for multiplier in (1.,1+2j):
            with self.api.barycentric_interpolator(x,multiplier*x*x) as fit:
                data=multiplier*x[:,None,None]**2*np.arange(1.,5.).reshape(1,2,2)
                fit.set_values(data)
                want=reference.BarycentricInterpolator(x,data)
                self.assert_close(fit(q),want(q));self.assertEqual(fit.channels,4)
                added=np.array([2.,-.3]);extra=multiplier*added[:,None,None]**2*np.arange(1.,5.).reshape(1,2,2)
                fit.add_nodes(added,extra)
                self.assert_close(fit.nodes,np.r_[x,added])
                self.assert_close(fit(q),multiplier*q[:,None,None]**2*np.arange(1.,5.).reshape(1,2,2))
                before=fit(q)
                for operation in (lambda:fit.set_values(np.ones(3)),
                                  lambda:fit.set_values(np.full((6,1),np.nan)),
                                  lambda:fit.add_nodes([2.],extra[:1]),
                                  lambda:fit.add_nodes([4.],np.ones((1,3)))):
                    with self.assertRaises(ValueError):operation()
                    self.assert_close(fit(q),before)
                if multiplier==1:
                    with self.assertRaises((TypeError,ValueError)):fit.set_values(np.ones(6,dtype=complex))

    def test_raw_capacity_errors_and_constructor_preservation(self):
        x=np.linspace(0,1,5);y=x*x
        for family in ('barycentric','krogh','floater'):
            for kind in ('real','complex'):
                label=family+'_'+kind;h=self.handle(label);raw=self.groups['interpolate_'+label]
                ctor=self.groups['interpolate_barycentric' if family=='barycentric' else 'interpolate_global']
                data=y*(1+2j) if kind=='complex' else y
                self.outputs(getattr(ctor,label+'_vector')(x,data,destination=h))
                before=self.outputs(raw.value(h,.3))['values']
                self.assertEqual(getattr(ctor,label+'_vector')(x,data[:-1],destination=h).status,1)
                self.assertEqual(self.outputs(raw.value(h,.3))['values'],before)
                probe=raw.evaluate(h,[.2,.3])
                self.assertEqual(probe.status,9)
                self.assertEqual((probe.outputs['used_values1'],probe.outputs['used_values2']),(2,1))
                self.assertEqual(raw.nodes(h).status,9)
                if family=='barycentric':
                    self.assertEqual(raw.set_values(h,np.full((5,1),np.nan)).status,1)
                    self.assertEqual(raw.add_nodes(h,[0.],np.ones((1,1))).status,1)
                    self.assertEqual(self.outputs(raw.value(h,.3))['values'],before)
                if family=='krogh':
                    self.assertEqual(raw.derivatives(h,[.2],der=3).status,9)
                    empty=self.outputs(raw.derivatives(h,[],der=0,n_values3=1))['values']
                    self.assertEqual(empty.shape,(0,0,1))
                if family=='floater':
                    for degree in (-1,5,2**31-1,-2**31):
                        self.assertEqual(getattr(ctor,label+'_vector')(x,data,d=degree,destination=h).status,1)

    def test_native_sentinels_and_high_level_validation(self):
        for family in ('krogh','floater'):
            with self.factory(family)([0.,1.,2.,3.],[1.,2.,3.,4.]) as fit:
                self.assert_close(fit([np.nan,np.inf,-np.inf]),[0.,0.,0.])
        with self.api.krogh_interpolator([0.,1.],[1.,2.]) as fit:
            for nu in (-1,True,1.5):
                with self.assertRaises((TypeError,ValueError)):fit([.2],nu)
            with self.assertRaises(ValueError):fit.derivatives([.2],-1)
        for family in ('barycentric','krogh','floater'):
            for x,y in (([],[]),([0.,1.],[1.]),([0.,1.],np.empty((2,0))),([0.,np.nan],[1.,2.])):
                with self.assertRaises(ValueError):self.factory(family)(x,y)

    def test_owners_types_threads_and_atomic_shape_updates(self):
        for family in ('barycentric','krogh','floater'):
            with self.factory(family)([0.,1.,2.,3.],[1.,2.,5.,10.]) as fit:
                for operation in (copy.copy,copy.deepcopy,pickle.dumps):
                    with self.assertRaises(TypeError):operation(fit)
                with ThreadPoolExecutor(max_workers=4) as pool:
                    self.assert_close(list(pool.map(lambda _:fit(.2),range(16))),np.full(16,1.04))
            self.assertFalse(fit.valid);fit.close()
            with self.assertRaises(ValueError):fit(.2)
        x=np.linspace(0,1,6);y=1+x*x
        with self.api.barycentric_interpolator(x,y) as fit:
            def work(i):
                fit.set_values(y if i%2 else np.column_stack((y,2*y)))
                value=fit(.2)
                self.assertIn(value.shape,((),(2,)))
                self.assert_close(value,1.04 if value.shape==() else [1.04,2.08])
                return True
            with ThreadPoolExecutor(max_workers=4) as pool:self.assertTrue(all(pool.map(work,range(32))))
        raw=self.groups['interpolate_barycentric_real']
        with self.assertRaises((TypeError,ValueError)):raw.valid(self.handle('krogh_real'))

    def test_native_programs(self):
        for family,source_module in [('barycentric','interpolate_barycentric'),('global','interpolate_global')]:
            source=fixture.ROOT/'test'/('test_interpolate_'+family+'.f90')
            text=source.read_text().replace('use scifort_interpolate,','use scifort_'+source_module+',')
            target=self.folder/source.name;target.write_text(text,encoding='ascii')
            exe=target.with_suffix('.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,target,*self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_and_cpp_clients(self):
        source=self.folder/'global_interpolation_client.c'
        source.write_text(C_CLIENT,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):self.skipTest(compiler+' required')
            exe=self.folder/(compiler+'_global_interpolation_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


C_CLIENT = r'''
#include <math.h>
#include "scifort_generated_interpolate_global_ownership.h"
#include "scifort_generated_interpolate_barycentric.h"
#include "scifort_generated_interpolate_global.h"
#include "scifort_generated_interpolate_barycentric_real.h"
#include "scifort_generated_interpolate_krogh_complex.h"
#include "scifort_generated_interpolate_floater_real.h"
int main(void) {
    void *b=0, *k=0, *f=0;
    int status=-1, used=-1;
    double x[4]={0,1,2,3}, y[4]={1,2,5,10}, twice[4]={2,4,10,20};
    double z[8]={1,2,2,4,5,10,10,20}, value=777, complex_value[2]={777,777};
    double added=4, extra=34, sentinel=777;
    scifort_interpolate_barycentric_real_create(&b,&status);
    if(status || !b) return 1;
    scifort_interpolate_krogh_complex_create(&k,&status);
    if(status || !k) return 2;
    scifort_interpolate_floater_real_create(&f,&status);
    if(status || !f) return 3;
    scifort_interpolate_barycentric_barycentric_real_vector(4,4,x,y,&status,b);
    if(status) return 4;
    scifort_interpolate_global_krogh_complex_vector(4,4,x,z,&status,k);
    if(status) return 5;
    scifort_interpolate_global_floater_real_vector(4,4,x,y,1,3,&status,f);
    if(status) return 6;
    scifort_interpolate_barycentric_real_value(b,.5,0,0,0,0,&value,&status);
    if(status || fabs(value-1.25)>1e-12) return 7;
    scifort_interpolate_krogh_complex_value(k,.5,0,0,0,0,complex_value,&status);
    if(status || fabs(complex_value[0]-1.25)>1e-12 || fabs(complex_value[1]-2.5)>1e-12) return 8;
    scifort_interpolate_floater_real_value(f,.5,0,0,&value,&status);
    if(status || fabs(value-1.25)>1e-12) return 9;
    scifort_interpolate_barycentric_real_set_values(4,1,b,twice,&status);
    if(status) return 10;
    scifort_interpolate_barycentric_real_set_values(3,1,b,twice,&status);
    if(status!=1) return 11;
    scifort_interpolate_barycentric_real_add_nodes(1,1,1,b,&added,&extra,&status);
    if(status) return 12;
    scifort_interpolate_barycentric_real_value(b,.5,0,0,0,0,&value,&status);
    if(status || fabs(value-2.5)>1e-12) return 13;
    scifort_interpolate_barycentric_real_nodes(0,b,&used,&sentinel,&status);
    if(status!=9 || used!=5 || sentinel!=777) return 14;
    scifort_interpolate_barycentric_real_destroy(&b,&status);
    if(status || b) return 15;
    scifort_interpolate_krogh_complex_destroy(&k,&status);
    if(status || k) return 16;
    scifort_interpolate_floater_real_destroy(&f,&status);
    if(status || f) return 17;
    scifort_interpolate_barycentric_real_destroy(&b,&status);
    return status;
}
'''


if __name__ == '__main__':
    unittest.main()
