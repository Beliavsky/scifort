# SPDX-License-Identifier: MIT
"""Owned scattered interpolation, triangulation and all griddata transports."""
import copy
import pickle
import re
import shutil
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scipy import interpolate as scipy_interpolate
from scifort import _generated
from scifort.interpolate import SCATTERED_GROUPS, Interpolation
import test_quadrature_c_api as fixture

GROUPS = ('interpolate_scattered_ownership',)+SCATTERED_GROUPS


class ScatteredTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = 'scattered-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.owner = cls.groups[GROUPS[0]]
        cls.api = Interpolation(cls.groups)
        cls.points = np.array([[-1.,-.8],[.9,-1.1],[1.1,1.05],[-1.1,1.1],
                               [.15,.23],[-.4,.5],[.6,-.65],[-.8,-.3],[.2,-.23]])
        cls.queries = np.array([[.1,.2],[-.35,.1],[.3,-.2],[3.,3.]])

    def result(self, value):
        self.assertEqual(value.status,0)
        return value.outputs

    def handle(self, label):
        h = self.result(getattr(self.owner,label+'_create')())['handle']
        self.addCleanup(h.close)
        return h

    def data(self, complex_data=False):
        p = self.points
        values = np.sin(p[:,0])+p[:,1]**2
        return values+1j*(.3*np.cos(p[:,1])-p[:,0]) if complex_data else values

    def test_every_owned_constructor_and_method_against_scipy(self):
        references = dict(nearest=scipy_interpolate.NearestNDInterpolator,
                          linear=scipy_interpolate.LinearNDInterpolator,
                          clough=scipy_interpolate.CloughTocher2DInterpolator)
        for family in references:
            for kind in ('real','complex'):
                raw = self.groups['interpolate_'+family+'_'+kind]
                h = self.handle(family+'_'+kind)
                self.assertFalse(self.result(raw.valid(h))['values'])
                self.assertEqual(self.result(raw.get_channels(h))['values'],0)
                called = {'valid','get_channels'}
                if family=='clough':
                    self.assertFalse(self.result(raw.converged(h))['values'])
                    called.add('converged')
                else:
                    self.assertEqual(self.result(raw.get_dimensions(h))['values'],0)
                    called.add('get_dimensions')
                for matrix in (False,True):
                    values = self.data(kind=='complex')
                    if matrix: values = np.column_stack((values,2*values-1))
                    c = 2 if matrix else 1
                    options = dict(rescale=True)
                    if family=='clough': options['tol']=1e-10
                    name = 'from_matrix' if matrix else 'from_vector'
                    output = self.result(getattr(raw,name)(self.points,values,destination=h,**options))
                    if family=='clough': self.assertEqual(output['native_code'],0)
                    self.assertTrue(self.result(raw.valid(h))['values'])
                    if family=='clough':
                        self.assertTrue(self.result(raw.converged(h))['values'])
                    else:
                        self.assertEqual(self.result(raw.get_dimensions(h))['values'],2)
                    called.add(name)
                    reference = references[family](self.points,values,**options)
                    expected = reference(self.queries).reshape(-1,c)
                    tolerance = 3e-8 if family=='clough' else 4e-12
                    actual = self.result(raw.evaluate_many(h,self.queries,
                        n_values1=len(self.queries),n_values2=c))['values']
                    np.testing.assert_allclose(actual,expected,rtol=tolerance,atol=tolerance,equal_nan=True)
                    one = self.result(raw.evaluate_one(h,self.queries[0],n_values1=c))['values']
                    np.testing.assert_allclose(one,actual[0],rtol=1e-14,atol=1e-14)
                    for channel in range(c):
                        scalar = self.result(raw.value(h,self.queries[0],channel=channel+1))['values']
                        np.testing.assert_allclose(scalar,one[channel],rtol=1e-14,atol=1e-14)
                    called.update(('evaluate_many','evaluate_one','value'))
                    if family!='nearest':
                        probe = raw.simplices(h)
                        self.assertEqual(probe.status,9)
                        shape = dict(n_values1=probe.outputs['used_values1'],n_values2=probe.outputs['used_values2'])
                        simplices = self.result(raw.simplices(h,**shape))['values']
                        self.assertEqual(simplices.shape[0],3)
                        self.assertTrue(np.all((simplices>=1)&(simplices<=len(self.points))))
                        called.add('simplices')
                    self.assertEqual(self.result(raw.get_channels(h))['values'],c)
                self.assertEqual(called,set(raw._specs))

    def test_all_griddata_overloads_and_methods(self):
        for cubic in (False,True):
            raw = self.groups['interpolate_griddata'+('_cubic' if cubic else '')]
            called = set()
            for kind in ('real','complex'):
                for matrix in (False,True):
                    y = self.data(kind=='complex')
                    if matrix: y = np.column_stack((y,2*y+1))
                    name = kind+('_matrix' if matrix else '_vector')
                    shape = dict(n_values1=len(self.queries))
                    if matrix: shape['n_values2']=2
                    for method in (('nearest','linear','cubic') if cubic else ('nearest','linear')):
                        result = self.result(getattr(raw,name)(self.points,y,self.queries,
                            method=method,rescale=True,**shape))
                        if cubic: self.assertEqual(result['native_code'],0)
                        expected = scipy_interpolate.griddata(self.points,y,self.queries,
                            method=method,rescale=True)
                        tolerance = 4e-6 if method=='cubic' else 4e-12
                        np.testing.assert_allclose(result['values'],expected,rtol=tolerance,
                                                   atol=tolerance,equal_nan=True)
                    probe = getattr(raw,name)(self.points,y,self.queries)
                    self.assertEqual(probe.status,9)
                    self.assertEqual(probe.outputs['used_values1'],len(self.queries))
                    called.add(name)
            self.assertEqual(called,set(raw._specs))

    def test_facade_shapes_fill_rescale_and_copied_simplices(self):
        factories = ('nearest_nd_interpolator','linear_nd_interpolator','clough_tocher_2d_interpolator')
        for complex_data in (False,True):
            values = np.arange(36.).reshape(9,2,2)
            if complex_data: values=values*(1+2j)
            for factory in factories:
                kwargs = dict(rescale=True)
                if not factory.startswith('nearest'):kwargs['fill_value']=-99
                with getattr(self.api,factory)(self.points.astype('>f8'),values,**kwargs) as model:
                    self.assertTrue(model.valid)
                    queries = np.broadcast_to(self.queries[:2,None,:],(2,3,2))
                    output = model(queries)
                    self.assertEqual(output.shape,(2,3,2,2))
                    np.testing.assert_allclose(model(self.queries[0]),output[0,0],atol=1e-13)
                    self.assertEqual(model(np.empty((0,2))).shape,(0,2,2))
                    self.assertEqual(model.construction_status,0)
                    if not factory.startswith('nearest'):
                        np.testing.assert_array_equal(model([4.,4.]),np.full((2,2),-99))
                        first = model.simplices
                        expected = first.copy()
                        first[:]=-100
                        np.testing.assert_array_equal(model.simplices,expected)
                self.assertFalse(model.valid)
                with self.assertRaises(ValueError):model(self.queries)
            expected = scipy_interpolate.griddata(self.points,values,self.queries,method='linear')
            np.testing.assert_allclose(self.api.griddata(self.points,values,self.queries),
                                       expected,atol=3e-12,equal_nan=True)

    def test_supplied_simplex_higher_dimensions_and_one_dimensional_nearest(self):
        for dimension in (2,3,6):
            points = np.vstack((np.zeros(dimension),np.eye(dimension)))
            queries = np.vstack((points.mean(axis=0),points[-1],np.full(dimension,2.)))
            for complex_data in (False,True):
                data = 1+points@np.arange(1,dimension+1)
                if complex_data:data=data*(1+2j)
                supplied = np.arange(dimension+1,dtype=np.uint64)[None,:]
                with self.api.linear_nd_interpolator(points,data,simplices=supplied,
                                                     fill_value=-99,rescale=True) as model:
                    expected = 1+queries[:2]@np.arange(1,dimension+1)
                    if complex_data:expected=expected*(1+2j)
                    np.testing.assert_allclose(model(queries[:2]),expected,atol=2e-12)
                    np.testing.assert_array_equal(model.simplices,supplied)
                    self.assertEqual(model(queries[-1]),-99)
                kind = 'complex' if complex_data else 'real'
                raw = self.groups['interpolate_linear_'+kind]
                handle = self.handle('linear_'+kind)
                self.result(raw.from_vector(points,data,destination=handle,
                                            simplices=np.asarray(supplied.T,dtype=np.intc)+1))
                actual = self.result(raw.evaluate_one(handle,queries[0],n_values1=1))['values']
                np.testing.assert_allclose(actual,[expected[0]],atol=2e-12)
            for bad in (supplied.astype(float),np.full_like(supplied,999),np.array([[-1,0,1]])):
                with self.assertRaises((TypeError,ValueError)):
                    self.api.linear_nd_interpolator(points,data,simplices=bad)
        x = np.array([[0.],[2.],[5.]])
        with self.api.nearest_nd_interpolator(x,[1.,3.,7.]) as nearest:
            np.testing.assert_array_equal(nearest([[-1.],[1.7],[9.]]),[1.,3.,7.])

    def test_usable_nonconverged_clough_tocher_and_rollback(self):
        for kind in ('real','complex'):
            raw = self.groups['interpolate_clough_'+kind]
            h = self.handle('clough_'+kind)
            data = self.data(kind=='complex')
            output = self.result(raw.from_vector(self.points,data,maxiter=1,tol=1e-15,destination=h))
            self.assertEqual(output['native_code'],3)
            self.assertTrue(self.result(raw.valid(h))['values'])
            self.assertFalse(self.result(raw.converged(h))['values'])
            np.testing.assert_allclose(self.result(raw.evaluate_one(h,self.points[0],n_values1=1))['values'],
                                       [data[0]],atol=2e-13)
            previous = self.result(raw.value(h,self.queries[0]))['values']
            self.assertEqual(raw.from_vector(self.points,data,maxiter=0,destination=h).status,1)
            self.assertEqual(self.result(raw.value(h,self.queries[0]))['values'],previous)
            with self.api.clough_tocher_2d_interpolator(self.points,data,maxiter=1,tol=1e-15) as model:
                self.assertEqual(model.construction_status,3)
                self.assertFalse(model.converged)
                np.testing.assert_allclose(model(self.points),data,atol=3e-13)

    def test_all_delaunay_routines_capacity_indices_and_invalid_inputs(self):
        raw = self.groups['interpolate_delaunay']
        cases = [('delaunay_2d',2),('delaunay_3d',3),('delaunay_nd',4),('delaunay_nd',5)]
        for name,dimension in cases:
            points = np.vstack((np.zeros(dimension),np.eye(dimension)))
            probe = getattr(raw,name)(points)
            self.assertEqual(probe.status,9)
            self.assertEqual(probe.outputs['used_simplices1'],dimension+1)
            self.assertEqual(probe.outputs['used_simplices2'],1)
            result = self.result(getattr(raw,name)(points,n_simplices1=dimension+1,n_simplices2=1))
            self.assertEqual(set(result['simplices'].ravel()),set(range(1,dimension+2)))
            np.testing.assert_array_equal(np.sort(self.api.delaunay(points)),[np.arange(dimension+1)])
        self.assertEqual({name for name,d in cases},set(raw._specs))
        for points in (np.empty((0,2)),np.zeros((2,2)),np.zeros((3,1)),np.zeros((3,3)),
                       np.full((3,2),np.nan),np.full((3,2),np.inf)):
            self.assertEqual(raw.delaunay_2d(points).status,1)
        self.assertEqual(raw.delaunay_3d(np.zeros((3,3))).status,1)
        self.assertEqual(raw.delaunay_nd(np.zeros((7,6))).status,1)

    def test_rejected_calls_preserve_fit_and_lifetime_guards(self):
        for family in ('nearest','linear','clough'):
            for kind in ('real','complex'):
                raw = self.groups['interpolate_'+family+'_'+kind]
                h = self.handle(family+'_'+kind)
                self.assertEqual(raw.value(h,self.queries[0]).status,1)
                data = self.data(kind=='complex')
                self.result(raw.from_vector(self.points,data,destination=h))
                previous = self.result(raw.value(h,self.queries[0]))['values']
                for points,values in ((self.points,data[:-1]),(self.points[:0],data[:0]),
                                       (np.full_like(self.points,np.nan),data)):
                    self.assertEqual(raw.from_vector(points,values,destination=h).status,1)
                    self.assertEqual(self.result(raw.value(h,self.queries[0]))['values'],previous)
                bad_options = []
                if family=='clough':
                    bad_options = [dict(tol=0.),dict(tol=np.nan),dict(maxiter=-1)]
                elif family=='linear':
                    bad_options = [dict(simplices=np.zeros((3,1),dtype=np.intc)),
                                   dict(simplices=np.ones((2,1),dtype=np.intc)),
                                   dict(simplices=np.full((3,1),999,dtype=np.intc))]
                for options in bad_options:
                    self.assertEqual(raw.from_vector(self.points,data,destination=h,**options).status,1)
                    self.assertEqual(self.result(raw.value(h,self.queries[0]))['values'],previous)
                for query in ([0.],[np.nan,0.],[np.inf,0.]):
                    self.assertEqual(raw.value(h,query).status,1)
                self.assertEqual(raw.value(h,self.queries[0],channel=0).status,1)
                self.assertEqual(raw.value(h,self.queries[0],channel=2).status,1)
                self.assertEqual(raw.evaluate_one(h,self.queries[0]).status,9)
                other = self.handle('rbf_real')
                with self.assertRaises((TypeError,ValueError)):raw.valid(other)
                h.close()
                h.close()
                with self.assertRaises(ValueError):raw.valid(h)

    def test_concurrent_calls_independent_fits_and_copy_guards(self):
        for family in ('nearest','linear','clough'):
            factory = getattr(self.api,dict(nearest='nearest_nd_interpolator',
                linear='linear_nd_interpolator',clough='clough_tocher_2d_interpolator')[family])
            with factory(self.points,self.data()) as model:
                for action in (copy.copy,copy.deepcopy,pickle.dumps):
                    with self.assertRaises(TypeError):action(model)
                expected = model(self.queries[:3])
                with ThreadPoolExecutor(max_workers=4) as pool:
                    for value in pool.map(lambda _:model(self.queries[:3]),range(8)):
                        np.testing.assert_array_equal(value,expected)
                def independent(index):
                    with factory(self.points,self.data()+index) as fit:
                        return fit(self.queries[:3])
                with ThreadPoolExecutor(max_workers=4) as pool:
                    for i,value in enumerate(pool.map(independent,range(8))):
                        np.testing.assert_allclose(value,expected+i,atol=4e-6)

    def test_existing_native_programs_and_direct_shape_guard(self):
        paths = sorted({*fixture.ROOT.glob('test/test_interpolate_scattered*.f90'),
                        *fixture.ROOT.glob('test/test_interpolate_clough_tocher*.f90'),
                        *fixture.ROOT.glob('test/test_interpolate_delaunay*.f90')})
        for path in paths:
            exe = self.folder/(path.stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,path,*self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_and_cpp_calling_conventions(self):
        def call(group,name,**changes):
            symbol = 'scifort_'+group+'_'+name
            header = (fixture.ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            signature = re.search(r'void '+symbol+r'\(([^;]*)\);',header).group(1)
            names = re.findall(r'arg_([a-z][a-z0-9_]*)',signature)
            values = dict(n_x1='4',n_x2='2',n_y1='4',n_y2='1',n_xi1='1',n_xi2='2',
                n_values1='1',n_values2='1',n_simplices1='0',n_simplices2='0',
                x='points',y='observations',xi='query',status='&status',code='&status',
                self='handle',destination='handle',values='answer',simplices='indices',
                used_values1='&used1',used_values2='&used2',used_simplices1='&used1',
                used_simplices2='&used2',native_code='&completion',rescale='0',
                fill_value='0',tol='0',maxiter='0',channel='0',method='0')
            values.update({n:'0' for n in names if n.startswith('has_')})
            values.update(changes)
            return symbol+'('+','.join(values[n] for n in names)+');\n'
        text = '#include <math.h>\n'
        text += '\n'.join('#include "scifort_generated_'+g+'.h"' for g in GROUPS)+'\n'
        text += '''int main(void) {
void *handle=0;
int status=-1,completion=-1,used1=-1,used2=-1,indices[4]={0};
double points[8]={0,1,0,1,0,0,1,1}, observations[4]={2,3,-1,0};
double complex_data[8]={2,5,3,7,-1,-1,0,1}, query[2]={.25,.5};
double answer[2]={777,777}, zero[2]={0,0};
'''
        for family in ('nearest','linear','clough'):
            for kind in ('real','complex'):
                label = family+'_'+kind
                group = 'interpolate_'+label
                text += 'scifort_interpolate_'+label+'_create(&handle,&status);\n'
                text += 'if(status || !handle) return 1;\n'
                options = dict(y='complex_data',fill_value='zero') if kind=='complex' else {}
                text += call(group,'from_vector',**options)
                text += 'if(status) return 2;\n'
                if family=='clough':text += 'if(completion) return 3;\n'
                text += call(group,'value',n_x1='2',x='query')
                expected = '2' if family=='nearest' else '.75'
                text += 'if(status || fabs(answer[0]-'+expected+')>2e-6) return 4;\n'
                if kind=='complex':
                    expected = '5' if family=='nearest' else '2.5'
                    text += 'if(fabs(answer[1]-'+expected+')>2e-6) return 5;\n'
                text += 'answer[0]=777;\n'
                text += call(group,'evaluate_one',n_x1='2',x='query',n_values1='0')
                text += 'if(status!=9 || used1!=1 || answer[0]!=777) return 6;\n'
                if family=='clough':
                    text += call(group,'from_vector',has_maxiter='1',maxiter='1',**options)
                    text += 'if(status || completion!=3) return 7;\n'
                text += 'scifort_interpolate_'+label+'_destroy(&handle,&status);\n'
                text += 'if(status || handle) return 8;\n'
        text += call('interpolate_griddata_cubic','real_vector',has_method='1',method='2')
        text += 'if(status || completion || fabs(answer[0]-.75)>2e-6) return 9;\n'
        text += 'answer[0]=777;\n'
        text += call('interpolate_delaunay','delaunay_2d',n_x1='0',n_x2='2')
        text += 'if(status!=1) return 10;\n'
        text += 'return 0;\n}\n'
        source = self.folder/'scattered_client.c'
        source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_scattered_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__ == '__main__':
    unittest.main()
