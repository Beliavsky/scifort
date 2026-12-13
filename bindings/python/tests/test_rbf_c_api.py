# SPDX-License-Identifier: MIT
"""Real/complex RBF ownership, native agreement, shape and numerical contracts."""
import copy
import pickle
import shutil
from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np
from scipy.interpolate import RBFInterpolator as Reference
from scifort import _generated
from scifort.interpolate import RBF_GROUPS as INTERPOLATE_GROUPS, Interpolation
import test_quadrature_c_api as fixture


class RBFTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in INTERPOLATE_GROUPS)
    build_label = 'rbf-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g:getattr(_generated, g[0].upper()+g[1:])(cls.library)
                      for g in INTERPOLATE_GROUPS}
        cls.owner = cls.groups[INTERPOLATE_GROUPS[0]]
        cls.api = Interpolation(cls.groups)
        cls.y = np.array([[0.,0.], [1.,0.], [0.,1.], [1.,1.], [.3,.2], [.7,.8], [.2,.7]])
        cls.x = np.array([[.2,.3], [.6,.4], [1.2,.7]])

    def outputs(self, result):
        self.assertEqual(result.status, 0)
        return result.outputs

    def handle(self, kind):
        handle = self.outputs(getattr(self.owner, 'rbf_'+kind+'_create')())['handle']
        self.addCleanup(handle.close)
        return handle

    def test_all_constructor_and_method_overloads(self):
        for kind in ('real', 'complex'):
            raw = self.groups['interpolate_rbf_'+kind]
            h = self.handle(kind)
            self.assertFalse(self.outputs(raw.valid(h))['values'])
            self.assertEqual(self.outputs(raw.get_dimensions(h))['values'], 0)
            self.assertEqual(self.outputs(raw.get_channels(h))['values'], 0)
            d = np.sin(self.y[:,0])+self.y[:,1]**2
            if kind == 'complex':
                d = d+1j*(self.y[:,0]**2-self.y[:,1])
            for matrix in (False, True):
                data = np.column_stack((d, 2*d+1)) if matrix else d
                name = 'from_matrix' if matrix else 'from_vector'
                self.outputs(getattr(raw, name)(self.y, data, destination=h))
                reference = Reference(self.y, data)
                channels = 2 if matrix else 1
                self.assertTrue(self.outputs(raw.valid(h))['values'])
                self.assertEqual(self.outputs(raw.get_dimensions(h))['values'], 2)
                self.assertEqual(self.outputs(raw.get_channels(h))['values'], channels)
                values = self.outputs(raw.evaluate_many(h, self.x,
                    n_values1=len(self.x), n_values2=channels))['values']
                np.testing.assert_allclose(values, reference(self.x).reshape(-1, channels),
                                           rtol=4e-12, atol=4e-13)
                one = self.outputs(raw.evaluate_one(h, self.x[0], n_values1=channels))['values']
                np.testing.assert_allclose(one, values[0], rtol=1e-14, atol=1e-14)
                for channel in range(channels):
                    actual = self.outputs(raw.value(h, self.x[0], channel=channel+1))['values']
                    np.testing.assert_allclose(actual, values[0,channel], atol=1e-14)
            self.assertEqual(set(raw._specs), {'from_vector', 'from_matrix', 'valid',
                'get_dimensions', 'get_channels', 'value', 'evaluate_one', 'evaluate_many'})

    def test_kernels_smoothing_neighbors_and_layouts(self):
        d = np.sin(self.y[:,0])+self.y[:,1]**2
        kernels = ('thin_plate_spline', 'linear', 'cubic', 'quintic', 'multiquadric',
                   'inverse_multiquadric', 'inverse_quadratic', 'gaussian')
        for kernel in kernels:
            for complex_data in (False, True):
                data = d if not complex_data else d+1j*(2*d-1)
                for neighbors in (None, 6):
                    options = dict(kernel=kernel, epsilon=1.2,
                                   smoothing_values=np.linspace(.01,.03,len(d)))
                    if neighbors is not None:
                        options['neighbors'] = neighbors
                    scipy_options = dict(kernel=kernel, epsilon=1.2,
                                         smoothing=options['smoothing_values'], neighbors=neighbors)
                    want = Reference(self.y, data, **scipy_options)(self.x)
                    with self.api.rbf_interpolator(self.y.astype('>f8'), data, **options) as rbf:
                        np.testing.assert_allclose(rbf(self.x[::-1])[::-1], want,
                                                   rtol=3e-10, atol=3e-11)
        # Independent affine reproduction checks the extension kernels as well.
        data = 2+self.y[:,0]-3*self.y[:,1]
        for kernel in ('matern1_2', 'matern3_2', 'matern5_2'):
            with self.api.rbf_interpolator(self.y, data, kernel=kernel,
                                           epsilon=.7, degree=1) as rbf:
                np.testing.assert_allclose(rbf(self.x), 2+self.x[:,0]-3*self.x[:,1], atol=2e-13)
        for complex_data in (False, True):
            data = np.arange(28.).reshape(7, 2, 2)
            if complex_data:
                data = data*(1+2j)
            with self.api.rbf_interpolator(self.y, data, smoothing=.03) as rbf:
                queries = np.broadcast_to(self.x[:,None,:], (3,2,2))
                want = Reference(self.y, data, smoothing=.03)(queries.reshape(-1,2)).reshape(3,2,2,2)
                np.testing.assert_allclose(rbf(queries), want, rtol=1e-12, atol=1e-12)
                self.assertEqual(rbf(np.empty((0,2))).shape, (0,2,2))
                np.testing.assert_allclose(rbf(self.x[0]), want[0,0], atol=1e-12)

    def test_rejected_calls_preserve_owner_and_report_capacity(self):
        for kind in ('real','complex'):
            raw = self.groups['interpolate_rbf_'+kind]
            h = self.handle(kind)
            data = np.arange(7.)*(1+1j) if kind=='complex' else np.arange(7.)
            self.outputs(raw.from_vector(self.y, data, destination=h))
            before = self.outputs(raw.value(h, self.x[0]))['values']
            for y,d,options in ((self.y[:0], data[:0], {}),
                    (self.y, data[:-1], {}), (self.y, data, dict(epsilon=0)),
                    (self.y, data, dict(degree=6)), (self.y, data, dict(neighbors=0)),
                    (self.y, data, dict(kernel='gaussian')),
                    (self.y, data, dict(smoothing=-1)),
                    (np.full_like(self.y,np.nan), data, {}),
                    (self.y, np.full_like(data,np.inf), {}),
                    (self.y, data, dict(smoothing_values=[.1])),
                    (self.y, data, dict(smoothing=.1, smoothing_values=np.ones(7)))):
                self.assertEqual(raw.from_vector(y,d,destination=h,**options).status, 1)
                self.assertEqual(self.outputs(raw.value(h,self.x[0]))['values'], before)
            duplicate_y = np.zeros((3,2))
            self.assertEqual(raw.from_vector(duplicate_y, np.ones(3), degree=-1,
                                             kernel='gaussian', epsilon=1., destination=h).status, 2)
            self.assertEqual(self.outputs(raw.value(h,self.x[0]))['values'], before)
            probe = raw.evaluate_many(h, self.x)
            self.assertEqual(probe.status, 9)
            self.assertEqual(probe.outputs['used_values1'], 3)
            self.assertEqual(probe.outputs['used_values2'], 1)
            self.assertEqual(raw.value(h,[0.]).status, 1)
            self.assertEqual(raw.value(h,[np.nan,0.]).status, 1)
            self.assertEqual(raw.value(h,[np.inf,0.]).status, 1)
            self.assertEqual(raw.value(h,self.x[0],channel=0).status, 1)
            self.assertEqual(raw.value(h,self.x[0],channel=2).status, 1)
            for kernel in ('bad', 999):
                with self.assertRaises((TypeError, ValueError)):
                    raw.from_vector(self.y,data,destination=h,kernel=kernel)

    def test_documented_facade_example_and_invalid_shapes(self):
        sites = np.array([[0.,0.], [1.,0.], [0.,1.], [1.,1.]])
        data = 2.+sites[:,0]-3.*sites[:,1]
        with self.api.rbf_interpolator(sites, data) as fit:
            np.testing.assert_allclose(fit([[.25,.5], [.75,.25]]), [.75,2.], atol=1e-13)
            for query in (1., [1.], np.zeros((2,3))):
                with self.assertRaises(ValueError): fit(query)
        for values in (data[:-1], np.empty((4,0)), 1.):
            with self.assertRaises(ValueError): self.api.rbf_interpolator(sites,values)

    def test_owner_lifetime_types_copying_and_concurrent_calls(self):
        owner_labels = ('rbf_real','rbf_complex','nearest_real','nearest_complex',
                        'linear_real','linear_complex','clough_real','clough_complex')
        self.assertEqual(set(self.owner._specs),
                         {label+'_'+action for label in owner_labels for action in ('create','destroy')})
        for label in owner_labels:
            handle = self.outputs(getattr(self.owner,label+'_create')())['handle']
            handle.close()
            handle.close()
            self.assertTrue(handle.closed)
        with self.api.rbf_interpolator(self.y,np.arange(7.)) as rbf:
            expected = rbf(self.x)
            for operation in (copy.copy, copy.deepcopy, pickle.dumps):
                with self.assertRaises(TypeError): operation(rbf)
            with ThreadPoolExecutor(max_workers=4) as pool:
                for actual in pool.map(lambda _:rbf(self.x),range(12)):
                    np.testing.assert_array_equal(actual,expected)
            def independent(index):
                with self.api.rbf_interpolator(self.y,np.arange(7.)+index,neighbors=7) as other:
                    return other(self.x)
            with ThreadPoolExecutor(max_workers=4) as pool:
                for i,actual in enumerate(pool.map(independent,range(8))):
                    np.testing.assert_allclose(actual,expected+i,atol=5e-13)
        with self.assertRaises(ValueError): rbf(self.x)
        raw = self.groups['interpolate_rbf_real']
        wrong = self.handle('complex')
        with self.assertRaises((TypeError,ValueError)): raw.valid(wrong)

    def test_all_native_rbf_programs(self):
        # Reuse the same reviewed dependency closure for existing numerical regressions.
        root = fixture.ROOT
        for path in sorted((root/'test').glob('test_interpolate_rbf*.f90')):
            source = path.read_text()
            # The umbrella module is only a re-export; keep this focused build bounded.
            source = source.replace('use scifort_interpolate, only', 'use scifort_interpolate_rbf, only')
            target = self.folder/path.name
            target.write_text(source, encoding='ascii')
            exe = target.with_suffix('.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,target,*self.objects,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_and_cpp_clients(self):
        source = self.folder/'rbf_client.c'
        source.write_text(C_CLIENT, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_rbf_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


C_CLIENT = r'''
#include <math.h>
#include "scifort_generated_interpolate_scattered_ownership.h"
#include "scifort_generated_interpolate_rbf_real.h"
#include "scifort_generated_interpolate_rbf_complex.h"
int main(void) {
    void *real_fit=0, *complex_fit=0;
    int status=-1, used=-1;
    double y[8]={0,1,0,1,0,0,1,1}, d[4]={2,3,-1,0};
    double z[8]={2,5,3,7,-1,-1,0,1}, x[2]={.25,.5}, dummy=0;
    double answer=777, complex_answer[2]={777,777};
    scifort_interpolate_rbf_real_create(&real_fit,&status);
    if(status || !real_fit) return 1;
    scifort_interpolate_rbf_complex_create(&complex_fit,&status);
    if(status || !complex_fit) return 2;
    scifort_interpolate_rbf_real_from_vector(4,2,4,0,y,d,0,0,0,0,0,0,0,0,0,&dummy,0,0,&status,real_fit);
    if(status) return 3;
    scifort_interpolate_rbf_complex_from_vector(4,2,4,0,y,z,0,0,0,0,0,0,0,0,0,&dummy,0,0,&status,complex_fit);
    if(status) return 4;
    scifort_interpolate_rbf_real_value(2,real_fit,x,0,0,&status,&answer);
    if(status || fabs(answer-.75)>1e-12) return 5;
    scifort_interpolate_rbf_complex_value(2,complex_fit,x,0,0,&status,complex_answer);
    if(status || fabs(complex_answer[0]-.75)>1e-12 || fabs(complex_answer[1]-2.5)>1e-12) return 6;
    answer=777;
    scifort_interpolate_rbf_real_evaluate_one(2,0,real_fit,x,&status,&used,&answer);
    if(status!=9 || used!=1 || answer!=777) return 7;
    scifort_interpolate_rbf_real_destroy(&real_fit,&status);
    if(status || real_fit) return 8;
    scifort_interpolate_rbf_complex_destroy(&complex_fit,&status);
    if(status || complex_fit) return 9;
    scifort_interpolate_rbf_real_destroy(&real_fit,&status);
    return status;
}
'''


if __name__ == '__main__':
    unittest.main()
