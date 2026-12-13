# SPDX-License-Identifier: MIT
"""Generated distance interfaces: all metrics, native agreement and buffer contracts."""
import json
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.spatial import distance as reference
from build_library import ROOT
from scifort import _generated
from scifort.spatial import Distances, DISTANCE_METRICS
import test_quadrature_c_api as fixture


class DistanceTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',
             'src/c_api/generated/spatial_distance_generated.f90')
    build_label = 'spatial-distance-c-api'
    setup_fixture = staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.raw = _generated.Spatial_distance(cls.library)
        cls.api = Distances(cls.raw)
        cls.x = np.array([[.2, 1.1, 2.7], [1.4, .3, 1.9], [2.3, 3.2, .7],
                          [.8, 2.6, 4.1], [3.6, 1.8, 2.2]])

    def test_all_metrics_scalar_condensed_cross_and_weights(self):
        self.assertTrue(set(DISTANCE_METRICS) <= set(dir(self.api)))
        boolean = {'jaccard', 'dice', 'rogerstanimoto', 'russellrao', 'sokalsneath', 'yule'}
        for metric in DISTANCE_METRICS:
            x = (self.x > 1.5).astype(float) if metric in boolean else self.x
            for weighted in (False, True):
                if weighted and metric in ('seuclidean', 'mahalanobis', 'jensenshannon'):
                    continue
                options = {}
                if weighted:
                    options['w'] = np.array([1.3, 0., 2.1])
                if metric == 'minkowski':
                    options['p'] = .7
                if metric == 'seuclidean':
                    options['V'] = np.array([1.1, 2., .8])
                if metric == 'mahalanobis':
                    options['VI'] = np.array([[2., .1, -.2], [.1, 1., .05], [-.2, .05, 1.5]])
                ref_x = x.astype(bool) if metric in boolean else x
                with self.subTest(metric=metric, weighted=weighted):
                    expected = reference.pdist(ref_x, metric, **options)
                    np.testing.assert_allclose(self.api.pdist(x, metric, **options), expected,
                                               rtol=3e-13, atol=2e-14, equal_nan=True)
                    np.testing.assert_allclose(self.api.cdist(x[:2], x[2:], metric, **options),
                        reference.cdist(ref_x[:2], ref_x[2:], metric, **options),
                        rtol=3e-13, atol=2e-14, equal_nan=True)
                    np.testing.assert_allclose(getattr(self.api, metric)(x[0], x[1], **options),
                        expected[0], rtol=3e-13, atol=2e-14, equal_nan=True)

    def test_estimated_covariance_optional_presence_layouts_and_js_base(self):
        for x in (self.x, self.x.astype('>f8'), np.repeat(self.x, 2, axis=0)[::2], self.x[::-1]):
            for metric in (None, 'seuclidean', 'mahalanobis'):
                kw = {} if metric is None else dict(metric=metric)
                np.testing.assert_allclose(self.api.pdist(x, metric), reference.pdist(x, **kw), rtol=2e-12)
                np.testing.assert_allclose(self.api.cdist(x[:2], x[2:], metric),
                    reference.cdist(x[:2], x[2:], **kw), rtol=2e-12)
        for base in (2., 10.):
            expected = reference.jensenshannon(self.x[0], self.x[1], base=base)
            self.assertAlmostEqual(self.api.jensenshannon(self.x[0], self.x[1], base=base), expected)
        # Omitted optional arrays and present arrays use distinct generated branches.
        self.assertAlmostEqual(self.api.euclidean([0, 0], [3, 4]), 5.)
        self.assertAlmostEqual(self.api.euclidean([0, 0], [3, 4], w=[1, 0]), 3.)

    def test_squareform_empty_shapes_and_force(self):
        for n in range(1, 9):
            y = np.arange(n*(n-1)//2, dtype=float)
            square = reference.squareform(y)
            np.testing.assert_array_equal(self.api.squareform(y), square)
            np.testing.assert_array_equal(self.api.squareform(square), y)
            np.testing.assert_array_equal(self.api.squareform(y, force='tomatrix'), square)
            np.testing.assert_array_equal(self.api.squareform(square, force='tovector'), y)
        self.assertEqual(self.api.squareform(np.empty((0, 0))).shape, (0,))
        self.assertEqual(self.api.pdist(np.empty((0, 3))).shape, (0,))
        self.assertEqual(self.api.pdist(np.empty((1, 3))).shape, (0,))
        self.assertEqual(self.api.cdist(np.empty((0, 3)), self.x).shape, (0, 5))
        bad = np.array([[9., 2.], [7., 8.]])
        with self.assertRaises(ValueError):
            self.api.squareform(bad)
        np.testing.assert_array_equal(self.api.squareform(bad, checks=False), [2.])
        for value in ([1., 2.], np.ones((2, 3)), np.ones((2, 2, 2))):
            with self.assertRaises(ValueError):
                self.api.squareform(value)
        with self.assertRaises(ValueError):
            self.api.squareform([1.], force='tovector')
        with self.assertRaises(ValueError):
            self.api.squareform([1.], force='invalid')
        with self.assertRaises(TypeError):
            self.api.squareform([1.], checks=3)

    def test_invalid_inputs_and_undefined_distances(self):
        for options in (dict(p=0), dict(w=[-1, 1]), dict(w=[]), dict(base=2),
                        dict(V=[1, 1]), dict(VI=np.eye(2)), dict(metric='unknown')):
            with self.assertRaises(ValueError):
                self.api.point_distance([1, 2], [3, 4], **options)
        for value in (np.nan, np.inf, -np.inf):
            with self.assertRaises(ValueError):
                self.api.euclidean([1, value], [3, 4])
        with self.assertRaises(ValueError):
            self.api.euclidean([1], [2, 3])
        with self.assertRaises(ValueError):
            self.api.euclidean([], [])
        with self.assertRaises(TypeError):
            self.api.euclidean([1j], [1])
        with self.assertRaises(ValueError):
            self.api.pdist([1, 2])
        with self.assertRaises(ValueError):
            self.api.cdist(self.x, np.ones((2, 4)))
        with self.assertRaises(ValueError):
            self.api.seuclidean([1, 2], [2, 3])
        with self.assertRaises(ValueError):
            self.api.mahalanobis([1, 2], [2, 3])
        with self.assertRaises(AttributeError):
            self.api.unknown
        self.assertTrue(np.isnan(self.api.cosine([0, 0], [1, 2])))
        self.assertTrue(np.isnan(self.api.correlation([1, 1], [2, 3])))
        self.assertTrue(np.isnan(self.api.braycurtis([0, 0], [0, 0])))
        self.assertEqual(self.api.braycurtis([1, -1], [-1, 1]), np.inf)
        self.assertEqual(self.api.jaccard([0, 0], [0, 0]), 0.)
        self.assertEqual(self.api.yule([0, 0], [0, 0]), 0.)

    def test_raw_capacity_enum_presence_and_concurrency(self):
        result = self.raw.pdist(self.x, n_values1=1)
        self.assertEqual(result.status, 9)
        self.assertEqual(result.outputs['used_values1'], 10)
        for metric in (999, 'unknown', True):
            with self.assertRaises(ValueError):
                self.raw.point_distance([0, 0], [3, 4], metric=metric)
        self.assertEqual(self.raw.point_distance([0, 0], [3, 4], metric=None).status, 0)
        expected = reference.pdist(self.x)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual in pool.map(lambda _: self.api.pdist(self.x), range(24)):
                np.testing.assert_allclose(actual, expected)
        cfg = json.loads((ROOT/'bindings/cabi_config/forwarding/spatial_distance.json').read_text())
        self.assertEqual({r['name'] for r in cfg['entries']}, set(self.raw._specs))

    def test_direct_native_and_c_cpp_clients(self):
        source = self.folder/'distance_reference.f90'
        source.write_text(NATIVE, encoding='ascii')
        exe = self.folder/'distance_reference.exe'
        fixture.run([self.compiler, *self.flags, '-I', self.folder, source, *self.objects, '-o', exe], cwd=self.folder)
        native = np.array(fixture.run([exe], cwd=self.folder, env=self.environment).split(), dtype=float)
        x = np.array([[0., 0.], [3., 4.], [2., 1.]])
        y = self.api.pdist(x)
        actual = np.r_[self.api.euclidean(x[0], x[1]), y,
                       self.api.cdist(x[:1], x[1:]).ravel(order='F'),
                       self.api.squareform(y).ravel(order='F'), self.api.squareform(self.api.squareform(y))]
        np.testing.assert_allclose(actual, native, rtol=2e-14)
        if not shutil.which('gcc'):
            self.skipTest('GCC C/C++ clients require GCC')
        client = self.folder/'distance_client.c'
        client.write_text(CLIENT, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            executable = self.folder/(compiler+'_distance_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', ROOT/'include', client, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)


NATIVE = '''program direct_distance
    use scifort_kinds, only: dp
    use scifort_spatial_distance, only: point_distance, pdist, cdist, squareform
    implicit none
    real(dp) :: x(3,2)
    real(dp), allocatable :: y(:), m(:,:)
    integer :: status
    x(1,:)=[0.0_dp,0.0_dp]
    x(2,:)=[3.0_dp,4.0_dp]
    x(3,:)=[2.0_dp,1.0_dp]
    print *, point_distance(x(1,:),x(2,:),status=status)
    if (status/=0) stop 1
    y=pdist(x,status=status)
    if (status/=0) stop 2
    print *, y
    m=cdist(x(:1,:),x(2:,:),status=status)
    if (status/=0) stop 3
    print *, m
    m=squareform(y,status=status)
    if (status/=0) stop 4
    print *, m
    print *, squareform(m,status=status)
    if (status/=0) stop 5
end program direct_distance
'''

CLIENT = r'''#include "scifort_generated_spatial_distance.h"
#include <math.h>
int main(void) {
    double u[2]={0,0}, v[2]={3,4}, placeholder=0, value=-77;
    int status=-1, used=-1, rows=-1, cols=-1;
    double x[6]={0,3,2,0,4,1}, y[3]={-1,-1,-1}, square[9]={0}, back[3]={0};
    scifort_spatial_distance_point_distance(2,2,0,0,0,0,u,v,0,999,0,0,0,&placeholder,
        &status,0,&placeholder,0,&placeholder,0,0,&value);
    if(status || value!=5) return 1;
    value=-77;
    scifort_spatial_distance_point_distance(2,2,0,0,0,0,u,v,2,0,0,0,0,&placeholder,
        &status,0,&placeholder,0,&placeholder,0,0,&value);
    if(status!=9 || value!=-77) return 2;
    scifort_spatial_distance_point_distance(2,2,0,0,0,0,u,v,1,999,0,0,0,&placeholder,
        &status,0,&placeholder,0,&placeholder,0,0,&value);
    if(status!=9 || value!=-77) return 8;
    scifort_spatial_distance_point_distance(2,2,0,0,0,0,u,v,0,0,0,0,2,&placeholder,
        &status,0,&placeholder,0,&placeholder,0,0,&value);
    if(status!=9 || value!=-77) return 9;
    scifort_spatial_distance_point_distance(-1,2,0,0,0,0,u,v,0,0,0,0,0,&placeholder,
        &status,0,&placeholder,0,&placeholder,0,0,&value);
    if(status!=9 || value!=-77) return 10;
    scifort_spatial_distance_pdist(3,2,0,0,0,0,3,x,0,0,0,0,0,&placeholder,&status,
        0,&placeholder,0,&placeholder,0,0,&used,y);
    if(status || used!=3 || fabs(y[0]-5)>1e-14) return 3;
    scifort_spatial_distance_squareform_to_matrix(3,3,3,y,&status,&rows,&cols,square);
    if(status || rows!=3 || cols!=3 || square[1]!=5 || square[3]!=5) return 4;
    scifort_spatial_distance_squareform_to_vector(3,3,3,square,0,0,&status,&used,back);
    if(status || used!=3 || back[0]!=5) return 5;
    scifort_spatial_distance_cdist(3,2,1,2,0,0,0,0,3,1,x,u,0,0,0,0,0,&placeholder,&status,
        0,&placeholder,0,&placeholder,0,0,&rows,&cols,back);
    if(status || rows!=3 || cols!=1 || back[0]!=0 || back[1]!=5) return 7;
    scifort_spatial_distance_pdist(3,2,0,0,0,0,1,x,0,0,0,0,0,&placeholder,&status,
        0,&placeholder,0,&placeholder,0,0,&used,y);
    if(status!=9 || used!=3) return 6;
    return 0;
}
'''
