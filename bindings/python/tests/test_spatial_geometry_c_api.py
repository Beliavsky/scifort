# SPDX-License-Identifier: MIT
"""Generated symmetry and point geometry, with independent numerical references."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
import io
import re
import shutil
from types import SimpleNamespace
import unittest
import numpy as np
from scipy.spatial import procrustes, geometric_slerp
from scipy.spatial.distance import directed_hausdorff
from scipy.linalg import orthogonal_procrustes
from scipy.spatial.transform import Rotation as Reference
from scifort import _generated
from scifort.spatial import Spatial
from scifort._spatial_geometry import GEOMETRY_GROUPS
from scifort._spatial_transforms import SPATIAL_TRANSFORM_GROUPS
from scifort._spatial_extended import EXTENDED_TRANSFORM_GROUPS
import test_spline_nd_c_api as spline
import test_quadrature_c_api as fixture


class SpatialGeometryTests(unittest.TestCase):
    roots = spline.SplineNDTests.roots+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GEOMETRY_GROUPS)
    build_label = 'spatial-geometry-c-api'
    setup_fixture = spline.SplineNDTests.setup_fixture
    handle = spline.SplineNDTests.handle
    result = spline.SplineNDTests.result

    @classmethod
    def setUpClass(cls):
        spline.SplineNDTests.setUpClass.__func__(cls)
        cls.raw = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
                   for g in GEOMETRY_GROUPS}
        groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
                  for g in SPATIAL_TRANSFORM_GROUPS+EXTENDED_TRANSFORM_GROUPS}
        groups.update(cls.raw)
        cls.spatial = Spatial(object(), groups)
        cls.factory = cls.spatial.transform.rotation
        cls.symmetry = cls.raw['spatial_symmetry']

    def own(self, value):
        self.addCleanup(value.close)
        return value

    def test_group_strings_and_native_sets(self):
        for name in ('T', 'O', 'I', 'C1', 'C7', 'D5'):
            for axis in ('X', 'Y', 'Z'):
                with self.subTest(name=name, axis=axis):
                    group = self.own(self.factory.create_group(name, axis=axis))
                    reference = Reference.create_group(name, axis=axis)
                    self.assertEqual(len(group), len(reference))
                    dots = np.abs(group.as_quat()@reference.as_quat().T)
                    np.testing.assert_allclose(dots.max(axis=1), 1., atol=3e-14)
        self.assertEqual(len(self.own(self.factory.create_group('D10000'))), 20000)
        target = self.handle('rotation_stack')
        self.result(self.symmetry, 'create_group', 'C4', destination=target)
        for bad in ('bad', 'C0', 'D10001', 'C-1'):
            self.assertEqual(self.symmetry.create_group(bad, destination=target).status, 1)
            self.assertEqual(self.result(self.rotstack, 'get_size', target)['values'], 4)
        for bad in ('', '\x00', 'C\u00e9', 'C\n'):
            with self.assertRaises((ValueError, UnicodeError)):
                self.symmetry.create_group(bad, destination=target)

    def test_all_reduction_overloads_and_witness_indices(self):
        called = {'create_group'}
        left = self.own(self.factory.create_group('C4'))
        right = self.own(self.factory.create_group('D3', axis='Y'))
        rv = np.array([[.3, -.4, .6], [1.2, -.3, .1]])
        for single in (True, False):
            p = self.own(self.factory.from_rotvec(rv[0] if single else rv))
            reference = Reference.from_rotvec(rv[0] if single else rv)
            for l, r, suffix in ((None, None, 'none'), (left, None, 'left'),
                                  (None, right, 'right'), (left, right, 'both')):
                want = reference.reduce(
                    left=None if l is None else Reference.from_quat(l.as_quat()),
                    right=None if r is None else Reference.from_quat(r.as_quat()))
                for indices in (False, True):
                    with self.subTest(single=single, suffix=suffix, indices=indices):
                        options = {}
                        if l is not None:
                            options['left'] = l._handle
                        if r is not None:
                            options['right'] = r._handle
                        if indices and not single:
                            options.update(n_index_left1=2, n_index_right1=2)
                        name = 'reduce_'+('rotation' if single else 'stack')+'_'+suffix
                        if indices:
                            name += '_indices'
                        target = self.handle('rotation' if single else 'rotation_stack')
                        result = self.result(self.symmetry, name, p._handle,
                                             destination=target, **options)
                        raw = self.rotation if single else self.rotstack
                        shape = {} if single else {'n_values1':2, 'n_values2':4}
                        q = self.result(raw, 'as_quat', target, **shape)['values']
                        np.testing.assert_allclose(Reference.from_quat(q).magnitude(),
                                                   want.magnitude(), atol=3e-14)
                        if indices:
                            reconstructed = reference
                            for group, key, first in ((l, 'index_left', True),
                                                      (r, 'index_right', False)):
                                index = result[key]
                                if group is None:
                                    np.testing.assert_array_equal(index, 0)
                                else:
                                    chosen = Reference.from_quat(group.as_quat()[np.asarray(index)-1])
                                    reconstructed = (chosen*reconstructed if first else reconstructed*chosen)
                            np.testing.assert_allclose(Reference.from_quat(q).as_matrix(),
                                                       reconstructed.as_matrix(), atol=4e-14)
                        called.add(name)
                reduced, li, ri = p.reduce(l, r, return_indices=True)
                self.own(reduced)
                np.testing.assert_allclose(reduced.magnitude(), want.magnitude(), atol=3e-14)
                self.assertEqual(li is None, l is None)
                self.assertEqual(ri is None, r is None)
                if li is not None:
                    self.assertTrue(np.all(np.asarray(li)>=0))
                if ri is not None:
                    self.assertTrue(np.all(np.asarray(ri)>=0))
        self.assertEqual(called, set(self.symmetry._specs))

    def test_reduction_capacity_alias_and_destination_preservation(self):
        p = self.own(self.factory.from_rotvec([[.4, .2, -.1], [.1, .2, .3]]))
        group = self.own(self.factory.create_group('C4'))
        destination = self.own(self.factory.from_rotvec([[.7, .8, .9]]))
        before = destination.as_quat().copy()
        result = self.symmetry.reduce_stack_left_indices(p._handle, group._handle,
            destination._handle, n_index_left1=1, n_index_right1=2)
        self.assertEqual(result.status, 9)
        np.testing.assert_array_equal(destination.as_quat(), before)
        self.assertEqual(self.symmetry.reduce_stack_both(p._handle, group._handle,
            group._handle, destination._handle).status, 9)
        # The facade copies repeated read handles using native concatenation.
        reduced = self.own(p.reduce(group, group))
        np.testing.assert_allclose(reduced.magnitude(),
            Reference.from_quat(p.as_quat()).reduce(Reference.from_quat(group.as_quat()),
                Reference.from_quat(group.as_quat())).magnitude(), atol=3e-14)
        reduced2 = self.own(p.reduce(p, group))
        self.assertEqual(len(reduced2), len(p))
        np.testing.assert_array_equal(destination.as_quat(), before)
        invalid = self.handle('rotation_stack')
        self.assertEqual(self.symmetry.reduce_stack_left(p._handle, invalid,
                                                        destination._handle).status, 1)
        np.testing.assert_array_equal(destination.as_quat(), before)

    def test_hausdorff_references_witnesses_and_invalid_inputs(self):
        u = np.array([[0., 0.], [1., 0.], [2., 3.]])
        v = np.array([[.1, 0.], [1., 2.]])
        distances = np.linalg.norm(u[:, None, :]-v[None, :, :], axis=2)
        for early in (None, False, True):
            value, i, j = self.spatial.directed_hausdorff(u[::-1], v, early_break=early)
            self.assertAlmostEqual(value, directed_hausdorff(u, v)[0], places=14)
            self.assertAlmostEqual(value, np.linalg.norm(u[::-1][i]-v[j]), places=14)
        value, i, j, forward = self.spatial.hausdorff_distance(u, v)
        self.assertAlmostEqual(value, max(distances.min(1).max(), distances.min(0).max()), places=14)
        self.assertAlmostEqual(value, distances[i, j], places=14)
        self.assertEqual(forward, distances.min(1).max()>=distances.min(0).max())
        self.assertEqual(self.spatial.directed_hausdorff([[0.], [0.]], [[1.], [1.]]), (1., 0, 0))
        value = self.spatial.directed_hausdorff([[1e308]], [[-1e308]])[0]
        self.assertTrue(np.isinf(value))
        raw = self.raw['spatial_hausdorff']
        for name in raw._specs:
            for a, b in ((np.empty((0, 2)), v), (u, np.ones((1, 3))),
                         ([[np.nan, 0.]], v), (u, [[np.inf, 0.]])):
                self.assertEqual(getattr(raw, name)(a, b).status, 1)

    def test_procrustes_references_capacities_and_degenerate_inputs(self):
        a = np.array([[0., 0.], [1., 0.], [1., 2.], [-1., 1.]])
        b = 2.*a@np.array([[0., -1.], [1., 0.]])+[3., -2.]
        for got, want in zip(self.spatial.procrustes(a, b), procrustes(a, b)):
            np.testing.assert_allclose(got, want, atol=2e-14)
        for got, want in zip(self.spatial.orthogonal_procrustes(a, b), orthogonal_procrustes(a, b)):
            np.testing.assert_allclose(got, want, atol=2e-13)
        # Rank-deficient maps are not unique; compare the optimal cost and orthogonality.
        rank_one = np.array([[1., 0.], [2., 0.], [3., 0.]])
        rotation, scale = self.spatial.orthogonal_procrustes(rank_one, rank_one[:, ::-1])
        np.testing.assert_allclose(rotation.T@rotation, np.eye(2), atol=4e-14)
        np.testing.assert_allclose(rank_one@rotation, rank_one[:, ::-1], atol=4e-14)
        self.assertAlmostEqual(scale, 14.)
        raw = self.raw['spatial_procrustes']
        self.assertEqual(raw.procrustes(a, b, n_mtx11=3, n_mtx12=2,
            n_mtx21=4, n_mtx22=2).status, 9)
        self.assertEqual(raw.orthogonal_procrustes(a, b, n_rotation1=1,
                                                 n_rotation2=2).status, 9)
        for name in raw._specs:
            self.assertEqual(getattr(raw, name)(a, np.ones((2, 2))).status, 1)
            self.assertEqual(getattr(raw, name)(a, b*np.nan).status, 1)
        self.assertEqual(raw.procrustes(a, np.ones_like(a)).status, 1)

    def test_sphere_paths_empty_queries_and_invalid_inputs(self):
        a, b = np.array([1., 0., 0.]), np.array([0., 1., 0.])
        t = np.array([0., .2, .7, 1.])
        np.testing.assert_allclose(self.spatial.geometric_slerp(a, b, t),
                                   geometric_slerp(a, b, t), atol=3e-14)
        np.testing.assert_allclose(self.spatial.geometric_slerp(a, b, .2),
                                   geometric_slerp(a, b, .2), atol=3e-14)
        extrapolate = np.array([-1., 2., .5])
        want = np.column_stack((np.cos(extrapolate*np.pi/2),
                                np.sin(extrapolate*np.pi/2), np.zeros(3)))
        np.testing.assert_allclose(self.spatial.geometric_slerp(a, b, extrapolate), want, atol=3e-14)
        self.assertEqual(self.spatial.geometric_slerp(a, b, []).shape, (0, 3))
        np.testing.assert_array_equal(self.spatial.geometric_slerp(a, a, [0., .5, 1.]), [a]*3)
        raw = self.raw['spatial_slerp']
        for name in raw._specs:
            fraction = .5 if name.endswith('scalar') else [.5]
            for start, end, options in ((a, -a, {}), (a, b, {'tol':-1.}),
                                       ([0., 0., 0.], b, {}), ([1., 0.], b, {})):
                self.assertEqual(getattr(raw, name)(start, end, fraction, **options).status, 1)
            self.assertEqual(getattr(raw, name)(a, b, np.nan if name.endswith('scalar')
                                               else [np.nan]).status, 1)
        self.assertEqual(raw.geometric_slerp_scalar(a, b, .5, n_value1=2).status, 9)

    def test_python_input_conversion_lifetime_and_shared_storage(self):
        values = np.arange(24., dtype='>f8').reshape(6, 4)[::2, ::2]
        for got, want in zip(self.spatial.procrustes(values, values), procrustes(values, values)):
            np.testing.assert_allclose(got, want, atol=3e-14)
        self.assertEqual(self.spatial.directed_hausdorff(values, values)[0], 0.)
        self.assertEqual(self.spatial.hausdorff_distance(values, values)[0], 0.)
        # The query vector can itself be a view into the sphere endpoint.
        point = np.array([1., 0.])
        got = self.spatial.geometric_slerp(point, [0., 1.], point[:1])
        np.testing.assert_array_equal(got, [[0., 1.]])
        p = self.own(self.factory.identity())
        scalar_group = self.own(self.factory.identity())
        with self.assertRaises(TypeError):
            p.reduce(scalar_group)
        group = self.own(self.factory.create_group(b'C3'))
        group.close()
        with self.assertRaises(ValueError):
            p.reduce(group)
        with self.assertRaises(ValueError):
            self.symmetry.reduce_rotation_left(p._handle, group._handle,
                                               destination=self.handle('rotation'))
        with self.assertRaises(ValueError):
            self.symmetry.reduce_rotation_left(p._handle, p._handle,
                                               destination=self.handle('rotation'))

    def test_independent_concurrent_calls(self):
        def work(i):
            with self.factory.create_group('C4') as group:
                with self.factory.from_rotvec([.1*i, .2, -.3]) as rotation:
                    with rotation.reduce(group, group) as reduced:
                        q = reduced.as_quat()
            value = self.spatial.directed_hausdorff([[float(i)]], [[0.]])[0]
            path = self.spatial.geometric_slerp([1., 0.], [0., 1.], .5)
            return q, value, path
        sequential = [work(i) for i in range(12)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            concurrent = list(pool.map(work, range(12)))
        for first, second in zip(sequential, concurrent):
            for a, b in zip(first, second):
                np.testing.assert_array_equal(a, b)

    def test_strict_c_and_cpp_clients(self):
        groups = ('spatial_transform_ownership', 'spatial_rotation_stack')+GEOMETRY_GROUPS
        symmetry_header = (fixture.ROOT/'include/scifort_generated_spatial_symmetry.h').read_text()
        self.assertIn('Text inputs use printable ASCII bytes with explicit lengths', symmetry_header)
        self.assertIn('text inputs use separate byte buffers', symmetry_header)
        self.assertNotIn('no character buffers cross the ABI', symmetry_header)
        headers = ''.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text()
                          for g in groups)
        def call(family, name, **changes):
            symbol = 'scifort_'+family+'_'+name
            names = re.findall(r'\barg_(\w+)\b', re.search(r'void '+symbol+r'\(([^;]+)\);', headers)[1])
            values = dict(handle='&group', status='&status', destination='group', self='group',
                n_group1='2', group='"C4"', has_axis='0', axis='0', p='group', left='left', right='right',
                n_index_left1='4', n_index_right1='4', index_left='li', index_right='ri',
                used_index_left1='&used1', used_index_right1='&used2', n_values1='4', n_values2='4',
                values='quats', used_values1='&used1', used_values2='&used2', has_canonical='0', canonical='0',
                has_scalar_first='0', scalar_first='0', n_u1='2', n_u2='2', n_v1='1', n_v2='2',
                u='u', v='v', index_u='&iu', index_v='&iv', value='&distance',
                has_early_break='0', early_break='0', from_u='&forward',
                n_a1='2', n_a2='2', n_b1='2', n_b2='2', a='a', b='b', n_rotation1='2', n_rotation2='2',
                rotation='rotation', scale='&scale', used_rotation1='&used1', used_rotation2='&used2',
                n_data11='3', n_data12='2', n_data21='3', n_data22='2', data1='data1', data2='data2',
                n_mtx11='3', n_mtx12='2', n_mtx21='3', n_mtx22='2', mtx1='mtx1', mtx2='mtx2',
                disparity='&disparity', used_mtx11='&used1', used_mtx12='&used2',
                used_mtx21='&used3', used_mtx22='&used4', n_start1='2', n_finish1='2',
                start='start', finish='finish', t='.5', n_t1='2', n_value1='2', n_value2='2',
                has_tol='0', tol='0', used_value1='&used1', used_value2='&used2')
            values.update(changes)
            return symbol+'('+','.join(values[n] for n in names)+');'
        lines = ['#include <math.h>']+['#include "scifort_generated_'+g+'.h"' for g in groups]
        lines += ['int main(void){', 'void *group=0,*left=0,*right=0,*out=0;',
            'int status,used1,used2,used3,used4,li[4],ri[4],iu,iv,forward;',
            'double quats[16],distance,scale,disparity,rotation[4],point[4];',
            'double u[4]={0,2,0,0},v[2]={0,0},a[4]={1,0,0,1},b[4]={0,1,-1,0};',
            'double data1[6]={0,1,0,0,0,1},data2[6]={0,1,0,0,0,1},mtx1[6],mtx2[6];',
            'double start[2]={1,0},finish[2]={0,1},times[2]={0,1};',
            call('spatial', 'rotation_stack_create'),
            call('spatial', 'rotation_stack_create', handle='&left'),
            call('spatial', 'rotation_stack_create', handle='&right'),
            call('spatial', 'rotation_stack_create', handle='&out'),
            call('spatial_symmetry', 'create_group'), 'if(status)return 1;',
            call('spatial_symmetry', 'create_group', destination='left'),
            call('spatial_symmetry', 'create_group', destination='right'),
            call('spatial_symmetry', 'reduce_stack_both_indices', destination='out'),
            'if(status||used1!=4||used2!=4||li[0]<1||ri[0]<1)return 2;',
            call('spatial_symmetry', 'reduce_stack_both_indices', destination='out', n_index_left1='3'),
            'if(status!=9)return 3;',
            call('spatial_rotation_stack', 'as_quat', self='out'),
            'if(status||used1!=4||used2!=4)return 4;',
            call('spatial_symmetry', 'create_group', group='"C0"', destination='out'),
            'if(status!=1)return 5;',
            call('spatial_symmetry', 'create_group', group='"C\\0"', destination='out'),
            'if(status!=9)return 6;',
            call('spatial_hausdorff', 'directed_hausdorff'),
            'if(status||distance!=2||iu!=2||iv!=1)return 7;',
            call('spatial_hausdorff', 'hausdorff_distance'),
            'if(status||distance!=2||!forward)return 8;',
            call('spatial_procrustes', 'orthogonal_procrustes'),
            'if(status||fabs(scale-2)>1e-13||fabs(rotation[1]-1)>1e-13)return 9;',
            call('spatial_procrustes', 'procrustes'),
            'if(status||fabs(disparity)>1e-25||used1!=3||used2!=2)return 10;',
            call('spatial_slerp', 'geometric_slerp_scalar', value='point'),
            'if(status||fabs(point[0]-sqrt(.5))>1e-14||used1!=2)return 11;',
            call('spatial_slerp', 'geometric_slerp_array', t='times', value='point'),
            'if(status||point[0]!=1||point[3]!=1||used1!=2||used2!=2)return 12;',
            call('spatial', 'rotation_stack_destroy', handle='&out'),
            call('spatial', 'rotation_stack_destroy', handle='&right'),
            call('spatial', 'rotation_stack_destroy', handle='&left'),
            call('spatial', 'rotation_stack_destroy'), 'return 0;}']
        client = self.folder/'spatial_geometry_client.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            executable = self.folder/(compiler+'-spatial-geometry-client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                '-I', fixture.ROOT/'include', client, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)

    def test_documented_example(self):
        guide = (fixture.ROOT/'docs/spatial_geometry_c_api.md').read_text(encoding='utf-8')
        example = re.search(r'```python\n(.*?)```', guide, re.S)[1]
        with redirect_stdout(io.StringIO()) as printed:
            exec(compile(example, 'spatial_geometry_c_api.md', 'exec'),
                 {'api': SimpleNamespace(spatial=self.spatial)})
        self.assertTrue(printed.getvalue())


if __name__ == '__main__':
    unittest.main()
