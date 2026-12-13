# SPDX-License-Identifier: MIT
"""Generated spline/tensor operations, all runtime ranks and owned conveniences."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import copy
import io
import pickle
import re
import shutil
import unittest
from contextlib import redirect_stdout
from types import SimpleNamespace
import numpy as np
from scipy.spatial.transform import Rotation as Reference, RotationSpline as ReferenceSpline
from scifort import _generated, RotationSpline, TransformArray
from scifort._spatial_extended import EXTENDED_TRANSFORM_GROUPS
from scifort._spatial_transforms import SpatialTransforms, SPATIAL_TRANSFORM_GROUPS
import test_transform_grid_c_api as grids
import test_quadrature_c_api as fixture


class SplineNDTests(unittest.TestCase):
    roots = grids.TransformGridTests.roots+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in EXTENDED_TRANSFORM_GROUPS)
    build_label = 'spline-nd-c-api'
    setup_fixture = grids.TransformGridTests.setup_fixture
    handle = grids.TransformGridTests.handle
    result = grids.TransformGridTests.result

    @classmethod
    def setUpClass(cls):
        grids.TransformGridTests.setUpClass.__func__(cls)
        cls.spline = _generated.Spatial_rotation_spline(cls.library)
        cls.rnd = _generated.Spatial_rotation_nd(cls.library)
        cls.tnd = _generated.Spatial_rigid_nd(cls.library)
        cls.transforms = SpatialTransforms({g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
            for g in SPATIAL_TRANSFORM_GROUPS+EXTENDED_TRANSFORM_GROUPS})

    def own(self, value):
        self.addCleanup(value.close)
        return value

    def tensor_values(self, raw, name, h, shape, **options):
        options.update({'n_values'+str(i+1):n for i, n in enumerate(shape)})
        return self.result(raw, name, h, **options)['values']

    def test_every_rotation_nd_overload_and_all_constructor_ranks(self):
        h, out = self.handle('rotation_nd'), self.handle('rotation_nd')
        self.assertFalse(self.result(self.rnd, 'valid', h)['values'])
        self.assertEqual(self.result(self.rnd, 'get_size', h)['values'], 0)
        called = {'valid', 'get_size'}
        for rank in range(1, 16):
            batch = () if rank==1 else (2,)+(1,)*(rank-2)
            n = 1 if not batch else 2
            rv = (np.arange(n*3)*.03-.1).reshape(batch+(3,), order='F')
            want = Reference.from_rotvec(rv.reshape(n, 3, order='F'))
            self.result(self.rnd, 'from_rotvec', rotvecs=rv.ravel(order='F'),
                        rotvecs_shape=np.array(rv.shape, dtype=np.intc), destination=h)
            np.testing.assert_allclose(self.tensor_values(self.rnd, 'as_rotvec', h, (n, 3)),
                                       rv.reshape(n, 3, order='F'), atol=5e-14)
            q = want.as_quat().reshape(batch+(4,), order='F')
            self.result(self.rnd, 'from_quat', quats=q.ravel(order='F'),
                        quats_shape=np.array(q.shape, dtype=np.intc), destination=out)
            np.testing.assert_allclose(self.tensor_values(self.rnd, 'as_matrix', out, (n, 3, 3)),
                                       want.as_matrix(), atol=7e-14)
            points = np.arange(n*3, dtype=float).reshape(batch+(3,), order='F')
            result = self.result(self.rnd, 'apply', rotation_nd=h, points=points.ravel(order='F'),
                points_shape=np.array(points.shape, dtype=np.intc), n_values1=n, n_values2=3,
                n_result_shape1=len(batch))
            np.testing.assert_allclose(result['values'], want.apply(points.reshape(n, 3, order='F')), atol=8e-14)
            np.testing.assert_array_equal(result['result_shape'], batch)
            if rank>=2:
                mbatch = () if rank==2 else (2,)+(1,)*(rank-3)
                mn = 1 if not mbatch else 2
                matrices = Reference.from_rotvec(np.full((mn, 3), .1)).as_matrix().reshape(mbatch+(3, 3), order='F')
                self.result(self.rnd, 'from_matrix', matrices=matrices.ravel(order='F'),
                    matrices_shape=np.array(matrices.shape, dtype=np.intc), destination=out)
        called.update(('from_rotvec', 'from_quat', 'from_matrix', 'as_rotvec', 'as_matrix', 'apply'))
        self.result(self.rnd, 'identity', np.array([2, 1], dtype=np.intc), destination=h)
        shape = self.result(self.rnd, 'get_shape', h, n_values1=2)
        np.testing.assert_array_equal(shape['values'], [2, 1])
        self.result(self.rnd, 'inverse', h, destination=out)
        self.result(self.rnd, 'compose', h, out, destination=self.handle('rotation_nd'))
        scalar = self.handle('rotation')
        self.result(self.rnd, 'at', h, np.array([2, 1], dtype=np.intc), destination=scalar)
        self.result(self.rnd, 'from_rotations', [scalar, scalar], np.array([2, 1], dtype=np.intc), destination=out)
        q = self.tensor_values(self.rnd, 'as_quat', out, (2, 4))
        np.testing.assert_array_equal(q, [[0., 0., 0., 1.]]*2)
        called.update(('identity', 'get_shape', 'inverse', 'compose', 'at', 'from_rotations', 'as_quat'))
        self.assertEqual(called, set(self.rnd._specs))

    def test_every_rigid_nd_overload_and_all_constructor_ranks(self):
        h, out = self.handle('rigid_nd'), self.handle('rigid_nd')
        called = set()
        self.assertFalse(self.result(self.tnd, 'valid', h)['values'])
        self.assertEqual(self.result(self.tnd, 'get_size', h)['values'], 0)
        called.update(('valid', 'get_size'))
        identity_rotation = self.handle('rotation_nd')
        self.result(self.rnd, 'identity', np.empty(0, dtype=np.intc), destination=identity_rotation)
        for rank in range(1, 16):
            batch = () if rank==1 else (2,)+(1,)*(rank-2)
            n = 1 if not batch else 2
            coords = (np.arange(n*6)*.02-.1).reshape(batch+(6,), order='F')
            self.result(self.tnd, 'from_exp_coords', coords=coords.ravel(order='F'),
                        coords_shape=np.array(coords.shape, dtype=np.intc), destination=h)
            matrix = self.tensor_values(self.tnd, 'as_matrix', h, (n, 4, 4))
            dq = self.tensor_values(self.tnd, 'as_dual_quat', h, (n, 8))
            self.result(self.tnd, 'from_dual_quat', dual_quats=dq.ravel(order='F'),
                        dual_quats_shape=np.array(batch+(8,), dtype=np.intc), destination=out)
            np.testing.assert_allclose(self.tensor_values(self.tnd, 'as_matrix', out, (n, 4, 4)), matrix, atol=9e-14)
            np.testing.assert_allclose(self.tensor_values(self.tnd, 'as_exp_coords', out, (n, 6)),
                                       coords.reshape(n, 6, order='F'), atol=9e-14)
            np.testing.assert_allclose(self.tensor_values(self.tnd, 'translation', out, (n, 3)), matrix[:, :3, 3], atol=8e-14)
            points = np.arange(n*3, dtype=float).reshape(batch+(3,), order='F')
            result = self.result(self.tnd, 'apply', rigid_nd=h, points=points.ravel(order='F'),
                points_shape=np.array(points.shape, dtype=np.intc), n_values1=n, n_values2=3,
                n_result_shape1=len(batch))
            expected = np.einsum('nij,nj->ni', matrix[:, :3, :3], points.reshape(n, 3, order='F'))+matrix[:, :3, 3]
            np.testing.assert_allclose(result['values'], expected, atol=1e-13)
            self.result(self.tnd, 'from_components', translations=points.ravel(order='F'),
                translations_shape=np.array(points.shape, dtype=np.intc), rotations=identity_rotation, destination=out)
            np.testing.assert_allclose(self.tensor_values(self.tnd, 'translation', out, (n, 3)),
                                       points.reshape(n, 3, order='F'), atol=8e-14)
            if rank>=2:
                mbatch = () if rank==2 else (2,)+(1,)*(rank-3)
                mn = 1 if not mbatch else 2
                matrices = np.broadcast_to(np.eye(4), (mn, 4, 4)).copy()
                matrices[:, :3, 3] = [1., 2., 3.]
                shaped = matrices.reshape(mbatch+(4, 4), order='F')
                self.result(self.tnd, 'from_matrix', matrices=shaped.ravel(order='F'),
                    matrices_shape=np.array(shaped.shape, dtype=np.intc), destination=out)
                np.testing.assert_array_equal(self.tensor_values(self.tnd, 'as_matrix', out, (mn, 4, 4)), matrices)
        called.update(('from_exp_coords', 'from_dual_quat', 'from_matrix', 'as_exp_coords', 'as_dual_quat', 'as_matrix', 'translation'))
        rotation = self.handle('rotation_nd')
        self.result(self.rnd, 'identity', np.array([2, 1], dtype=np.intc), destination=rotation)
        self.result(self.tnd, 'from_components', translations=np.array([1., 2., 3., 4., 5., 6.]),
            translations_shape=np.array([2, 1, 3], dtype=np.intc), rotations=rotation, destination=h)
        self.result(self.tnd, 'get_shape', h, n_values1=2)
        matrix = self.tensor_values(self.tnd, 'as_matrix', h, (2, 4, 4))
        self.result(self.tnd, 'inverse', h, destination=out)
        np.testing.assert_allclose(self.tensor_values(self.tnd, 'as_matrix', out, (2, 4, 4)), np.linalg.inv(matrix), atol=9e-14)
        self.result(self.tnd, 'compose', h, out, destination=self.handle('rigid_nd'))
        self.result(self.tnd, 'power', h, .5, destination=out)
        half = self.tensor_values(self.tnd, 'as_matrix', out, (2, 4, 4))
        np.testing.assert_allclose(half@half, matrix, atol=1e-13)
        scalar = self.handle('rigid')
        self.result(self.tnd, 'at', h, np.array([1, 1], dtype=np.intc), destination=scalar)
        self.result(self.tnd, 'from_transforms', [scalar, scalar], np.array([2, 1], dtype=np.intc), destination=out)
        result = self.result(self.tnd, 'apply', rigid_nd=h, points=np.array([1., 2., 3.]),
            points_shape=np.array([3], dtype=np.intc), n_values1=2, n_values2=3, n_result_shape1=2)
        np.testing.assert_allclose(result['values'], [1., 2., 3.]+matrix[:, :3, 3], atol=8e-14)
        self.result(self.tnd, 'identity', np.empty(0, dtype=np.intc), destination=out)
        called.update(('from_components', 'get_shape', 'inverse', 'compose', 'power', 'at', 'from_transforms', 'apply', 'identity'))
        self.assertEqual(called, set(self.tnd._specs))

    def test_tensor_failures_joint_capacities_and_owned_facade(self):
        env = self.transforms
        rv = np.arange(18).reshape(2, 3, 3)*.01-.1
        value = self.own(env.rotation_array.from_rotvec(rv.astype('>f8')))
        self.assertIsInstance(value, TransformArray)
        self.assertEqual(value.shape, (2, 3))
        self.assertEqual(value.size, 6)
        np.testing.assert_allclose(value.as_rotvec(), rv, atol=6e-14)
        other = self.own(env.rotation_array.from_quat(value.as_quat()))
        for item in (value.copy(), value.inv(), value*other, value*value):
            self.own(item)
        q = self.own(value[-1, -1])
        np.testing.assert_allclose(q.as_matrix(), value.as_matrix()[-1, -1], atol=7e-14)
        with self.assertRaises(IndexError):
            value[0]
        before = value.as_quat().copy()
        h = value._handle
        for shape in ([], [1]*16, [-2, 4], [2**30, 2**30]):
            result = self.rnd.from_quat(quats=np.arange(8, dtype=float),
                quats_shape=np.array(shape, dtype=np.intc), destination=h)
            self.assertEqual(result.status, 9)
            np.testing.assert_array_equal(value.as_quat(), before)
        self.assertEqual(self.rnd.identity(np.array([0], dtype=np.intc), destination=h).status, 1)
        self.assertEqual(self.rnd.from_quat(quats=np.zeros(6), quats_shape=np.array([2, 3], dtype=np.intc), destination=h).status, 1)
        self.assertEqual(self.rnd.inverse(h, destination=h).status, 9)
        self.assertEqual(self.rnd.apply(rotation_nd=h, points=np.array([1., 2., 3.]), points_shape=np.array([3], dtype=np.intc),
            n_values1=6, n_values2=3, n_result_shape1=1).status, 9)
        points = np.arange(9).reshape(1, 3, 3)
        np.testing.assert_allclose(value.apply(points), np.einsum('...ij,...j->...i', value.as_matrix(), points), atol=9e-14)
        rotations = self.own(env.rotation_array.from_rotvec(rv[:, :1]))
        rigid = self.own(env.rigid_array.from_components(np.arange(9).reshape(1, 3, 3), rotations))
        self.assertEqual(rigid.shape, (2, 3))
        matrix = rigid.as_matrix()
        for item in (rigid.copy(), rigid.inv(), rigid**.5, rigid*rigid):
            self.own(item)
        extracted = self.own(rigid.rotation)
        np.testing.assert_allclose(extracted.as_matrix(), matrix[..., :3, :3], atol=9e-14)
        np.testing.assert_allclose(rigid.apply(points), points+matrix[..., :3, 3]
                                   +np.einsum('...ij,...j->...i', matrix[..., :3, :3]-np.eye(3), points), atol=1e-13)
        scalar = self.own(env.rotation_array.identity())
        self.assertEqual(scalar.shape, ())
        self.own(scalar[()])
        with self.assertRaises(TypeError):
            len(scalar)
        for operation in (copy.copy, copy.deepcopy, pickle.dumps):
            with self.assertRaises(TypeError):
                operation(value)
        values = self.own(env.rotation_array.from_values((self.own(value[i, j]) for j in range(3) for i in range(2)), (2, 3)))
        np.testing.assert_allclose(values.as_matrix(), value.as_matrix(), atol=9e-14)
        largest = self.own(env.rigid_array.identity((1,)*14))
        largest_rotation = self.own(largest.rotation)
        self.assertEqual(largest_rotation.shape, (1,)*14)

    def test_spline_every_overload_reference_and_failure_rollback(self):
        times = np.array([0., .37, 1.1, 2.5, 3.3])
        rv = np.array([[0., .1, .2], [.4, -.7, .5], [-.2, .3, .9], [.2, 0., -.1], [.7, .5, -.3]])
        keys = [self.handle('rotation') for _ in rv]
        for key, vector in zip(keys, rv):
            self.result(self.rotation, 'from_rotvec', vector, destination=key)
        spline = self.handle('rotation_spline')
        self.assertFalse(self.result(self.spline, 'valid', spline)['values'])
        self.result(self.spline, 'from_rotations', times, keys, destination=spline)
        expected = ReferenceSpline(times, Reference.from_rotvec(rv))
        query = np.array([3.4, .37, -.2, .37])
        slots = [self.handle('rotation') for _ in range(len(query)+1)]
        full_options = dict(n_angular_rates1=4, n_angular_rates2=3,
                            n_angular_accelerations1=4, n_angular_accelerations2=3)
        result = self.result(self.spline, 'evaluate_path_derivatives', spline, query, slots, **full_options)
        self.assertEqual(result['used_values'], len(query))
        np.testing.assert_allclose(result['angular_rates'], expected(query, 1), rtol=2e-8, atol=2e-8)
        np.testing.assert_allclose(result['angular_accelerations'], expected(query, 2), rtol=2e-8, atol=2e-8)
        self.result(self.spline, 'evaluate_path', spline, query, slots)
        actual = np.array([self.result(self.rotation, 'as_matrix', h)['values'] for h in slots[:-1]])
        np.testing.assert_allclose(actual, expected(query).as_matrix(), rtol=2e-10, atol=2e-10)
        for t in query:
            self.result(self.spline, 'at', spline, t, destination=slots[0])
            for name, order in (('angular_rate', 1), ('angular_acceleration', 2)):
                np.testing.assert_allclose(self.result(self.spline, name, spline, t)['values'], expected(t, order), atol=2e-8)
        before = self.result(self.rotation, 'as_quat', slots[0])['values'].copy()
        for options in (dict(full_options, n_angular_rates1=3), dict(full_options, n_angular_accelerations1=3)):
            result = self.spline.evaluate_path_derivatives(spline, query, slots, **options)
            self.assertEqual(result.status, 9)
            np.testing.assert_array_equal(self.result(self.rotation, 'as_quat', slots[0])['values'], before)
        self.assertEqual(self.spline.evaluate_path(spline, query, slots[:2]).status, 9)
        self.assertEqual(self.spline.evaluate_path(spline, query, [slots[0]]*4).status, 9)
        self.assertEqual(self.spline.from_rotations([0., 0.], keys[:2], destination=spline).status, 1)
        self.assertEqual(self.spline.at(spline, np.nan, destination=slots[0]).status, 1)
        self.result(self.spline, 'evaluate_path', spline, [], [])
        self.assertEqual(set(self.spline._specs), {'from_rotations', 'valid', 'at', 'angular_rate',
            'angular_acceleration', 'evaluate_path', 'evaluate_path_derivatives'})
        with self.transforms.rotation.from_rotvec(rv) as stack:
            owned = self.own(self.transforms.spline(times, stack))
        self.assertIsInstance(owned, RotationSpline)
        self.own(owned(query))
        for order in (1, 2):
            np.testing.assert_allclose(owned(query, order), expected(query, order), atol=2e-8)
            self.assertEqual(owned([], order).shape, (0, 3))
        self.assertEqual(len(self.own(owned([]))), 0)
        with self.assertRaises(ValueError):
            owned([np.nan])
        self.own(owned(.5))
        with self.assertRaises(ValueError):
            owned(query, 3)
        owned.close()
        with self.assertRaises(ValueError):
            owned(.5)

    def test_strict_c_cpp_runtime_rank_and_joint_spline_clients(self):
        groups = ('spatial_transform_ownership', 'spatial_rotation_spline',
                  'spatial_rotation_nd', 'spatial_rigid_nd')
        headers = ''.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text()
                          for g in groups)
        def call(group, name, **changes):
            symbol = 'scifort_'+group+'_'+name
            names = re.findall(r'\barg_(\w+)\b', re.search(r'void '+symbol+r'\(([^;]+)\);', headers)[1])
            values = dict(handle='&rotation', status='&status', destination='rotation', self='rotation',
                n_rotvecs1='6', n_rotvecs_shape1='15', rotvecs='data', rotvecs_shape='dims',
                has_degrees='0', degrees='0', n_coords1='12', n_coords_shape1='15', coords='data', coords_shape='dims',
                n_values1='2', n_values2='4', n_values3='4', values='buffer',
                used_values1='&used1', used_values2='&used2', used_values3='&used3',
                has_scalar_first='0', scalar_first='0', n_times1='2', times='times',
                n_rotations1='2', rotations='keys', n_sample_times1='2', sample_times='times',
                used_values='&used1', n_angular_rates1='2', n_angular_rates2='3', angular_rates='rates',
                used_angular_rates1='&rr', used_angular_rates2='&rc',
                n_angular_accelerations1='2', n_angular_accelerations2='3', angular_accelerations='accelerations',
                used_angular_accelerations1='&ar', used_angular_accelerations2='&ac')
            values.update(changes)
            return symbol+'('+','.join(values[n] for n in names)+');'
        lines = ['#include <limits.h>']+['#include "scifort_generated_'+g+'.h"' for g in groups]
        lines += ['int main(void){', 'void *rotation=0,*rigid=0,*spline=0,*one=0,*two=0;',
            'int status,used1,used2,used3,rr,rc,ar,ac,dims[15];',
            'double data[12]={0},buffer[32],times[2]={0,1},rates[6],accelerations[6];',
            'for(int i=0;i<15;i++){dims[i]=1;}dims[0]=2;dims[14]=3;',
            call('spatial', 'rotation_nd_create'), call('spatial', 'rigid_nd_create', handle='&rigid'),
            call('spatial', 'rotation_spline_create', handle='&spline'),
            call('spatial', 'rotation_create', handle='&one'), call('spatial', 'rotation_create', handle='&two'),
            'if(status)return 1;',call('spatial_rotation_nd', 'from_rotvec'), 'if(status)return 2;',
            call('spatial_rotation_nd', 'as_quat'),
            'if(status||used1!=2||used2!=4||buffer[6]!=1||buffer[7]!=1)return 3;',
            'dims[14]=6;',call('spatial_rigid_nd', 'from_exp_coords', destination='rigid'),
            'if(status)return 4;',call('spatial_rigid_nd', 'as_matrix', self='rigid'),
            'if(status||used1!=2||used2!=4||used3!=4||buffer[0]!=1)return 5;',
            'void *keys[2]={one,two};',call('spatial_rotation_spline', 'from_rotations', destination='spline'),
            'if(status)return 6;',
            call('spatial_rotation_spline', 'evaluate_path_derivatives', self='spline', values='keys'),
            'if(status||used1!=2||rr!=2||rc!=3||ar!=2||ac!=3||rates[0]!=0)return 7;',
            call('spatial_rotation_spline', 'evaluate_path_derivatives', self='spline', values='keys', n_angular_rates1='1'),
            'if(status!=9||used1!=2)return 8;',
            'dims[0]=INT_MAX;dims[1]=INT_MAX;dims[14]=3;',call('spatial_rotation_nd', 'from_rotvec'),
            'if(status!=9)return 9;',call('spatial', 'rotation_destroy', handle='&one'),
            call('spatial', 'rotation_destroy', handle='&two'),
            call('spatial', 'rotation_spline_destroy', handle='&spline'),
            call('spatial', 'rigid_nd_destroy', handle='&rigid'),
            call('spatial', 'rotation_nd_destroy'), 'return 0;}']
        client = self.folder/'spline_nd_client.c'
        client.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            executable = self.folder/(compiler+'-spline-nd-client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                '-I', fixture.ROOT/'include', client, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)

    def test_documented_tensor_spline_example_and_independent_concurrency(self):
        guide = (fixture.ROOT/'docs/spatial_spline_nd_c_api.md').read_text(encoding='utf-8')
        example = re.search(r'```python\n(.*?)```', guide, re.S)[1]
        api = SimpleNamespace(spatial=SimpleNamespace(transform=self.transforms))
        with redirect_stdout(io.StringIO()) as printed:
            exec(compile(example, 'spatial_spline_nd_c_api.md', 'exec'), {'api':api})
        self.assertTrue(printed.getvalue())
        times = [0., .5, 1.5, 3.]
        def work(phase):
            vectors = np.array([[.1, -.1, .2], [.2, .1, -.1], [-.1, .3, .2], [.3, -.2, .1]])+phase*.001
            with ExitStack() as context:
                keys = context.enter_context(self.transforms.rotation.from_rotvec(vectors))
                spline = context.enter_context(self.transforms.spline(times, keys))
                value = context.enter_context(self.transforms.rotation_array.from_rotvec(vectors[:2].reshape(2, 1, 3)))
                return spline([.2, 1., 2.], 1), value.apply(np.ones((1, 3, 3)))
        wanted = [work(i) for i in range(8)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual, expected in zip(pool.map(work, range(8)), wanted):
                for x, y in zip(actual, expected):
                    np.testing.assert_array_equal(x, y)
