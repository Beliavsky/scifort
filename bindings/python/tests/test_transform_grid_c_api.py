# SPDX-License-Identifier: MIT
"""Generated rank-two transform grids, alignment and owned Python rigid values."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import copy
import pickle
import re
import shutil
import unittest
import numpy as np
from scipy.spatial.transform import Rotation as Reference
from scifort import _generated, RigidTransform
from scifort._spatial_transforms import SpatialTransforms, SPATIAL_TRANSFORM_GROUPS
import test_rotation_stream_c_api as streams
import test_quadrature_c_api as fixture


class TransformGridTests(unittest.TestCase):
    roots = streams.RotationStreamTests.roots+tuple(
        'src/c_api/generated/'+g+'_generated.f90'
        for g in ('spatial_rotation_grid', 'spatial_rigid_grid'))
    build_label = 'transform-grid-c-api'
    setup_fixture = streams.RotationStreamTests.setup_fixture
    handle = streams.RotationStreamTests.handle
    result = streams.RotationStreamTests.result

    @classmethod
    def setUpClass(cls):
        streams.RotationStreamTests.setUpClass.__func__(cls)
        cls.rotgrid = _generated.Spatial_rotation_grid(cls.library)
        cls.riggrid = _generated.Spatial_rigid_grid(cls.library)
        cls.transforms = SpatialTransforms({g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
                                           for g in SPATIAL_TRANSFORM_GROUPS})

    def array(self, raw, name, handle, expected, **options):
        options.update({'n_values'+str(i+1):n for i, n in enumerate(np.shape(expected))})
        actual = self.result(raw, name, handle, **options)['values']
        np.testing.assert_allclose(actual, expected, rtol=5e-13, atol=8e-14)
        return actual

    def rotation_grid(self, vectors):
        handle = self.handle('rotation_grid')
        self.result(self.rotgrid, 'from_rotvec', vectors, destination=handle)
        return handle

    def test_every_rotation_grid_overload(self):
        rv = np.arange(18).reshape(2, 3, 3)*.013-.1
        ref = Reference.from_rotvec(rv.reshape(-1, 3))
        matrix = ref.as_matrix().reshape(2, 3, 3, 3)
        grid = self.handle('rotation_grid')
        self.assertFalse(self.result(self.rotgrid, 'valid', grid)['values'])
        np.testing.assert_array_equal(self.result(self.rotgrid, 'get_shape', grid)['values'], [0, 0])
        called = {'valid', 'get_shape'}
        cases = dict(from_rotvec=(rv, {}), from_quat=(ref.as_quat().reshape(2, 3, 4), {}),
                     from_matrix=(matrix, {}), from_mrp=(ref.as_mrp().reshape(2, 3, 3), {}),
                     from_euler=('xyz', dict(angles=ref.as_euler('xyz').reshape(2, 3, 3))),
                     from_davenport=(np.eye(3), dict(order='extrinsic', angles=ref.as_euler('xyz').reshape(2, 3, 3))))
        for name, (data, options) in cases.items():
            self.result(self.rotgrid, name, data, destination=grid, **options)
            self.array(self.rotgrid, 'as_matrix', grid, matrix)
            called.add(name)
        values = []
        for j in range(3):
            for i in range(2):
                h = self.handle('rotation')
                self.result(self.rotation, 'from_rotvec', rv[i, j], destination=h)
                values.append(h)
        self.result(self.rotgrid, 'from_rotations', values, [2, 3], destination=grid)
        called.add('from_rotations')
        self.array(self.rotgrid, 'as_matrix', grid, matrix)
        self.array(self.rotgrid, 'as_quat', grid, ref.as_quat().reshape(2, 3, 4))
        self.array(self.rotgrid, 'as_rotvec', grid, rv)
        self.array(self.rotgrid, 'as_mrp', grid, ref.as_mrp().reshape(2, 3, 3))
        self.array(self.rotgrid, 'magnitude', grid, ref.magnitude().reshape(2, 3))
        called.update(('as_matrix', 'as_quat', 'as_rotvec', 'as_mrp', 'magnitude'))
        angles = ref.as_euler('xyz').reshape(2, 3, 3)
        for name, options in (('as_euler', dict(seq='xyz')),
                              ('as_davenport', dict(axes=np.eye(3), order='extrinsic'))):
            self.array(self.rotgrid, name, grid, angles,
                       n_gimbal_lock1=2, n_gimbal_lock2=3, **options)
            called.add(name)
        point = np.array([1., 2., 3.])
        expected = np.einsum('...ij,j->...i', matrix, point)
        self.array(self.rotgrid, 'apply_vector', grid, expected, vector=point)
        self.array(self.rotgrid, 'apply_vectors', grid, expected, vectors=point.reshape(1, 1, 3))
        called.update(('apply_vector', 'apply_vectors'))
        out = self.handle('rotation_grid')
        self.result(self.rotgrid, 'inverse', grid, destination=out)
        self.array(self.rotgrid, 'as_matrix', out, np.swapaxes(matrix, -1, -2))
        self.result(self.rotgrid, 'compose_grid', grid, out, destination=self.handle('rotation_grid'))
        self.result(self.rotgrid, 'compose_rotation', grid, values[0], destination=out)
        self.array(self.rotgrid, 'as_matrix', out, matrix@matrix[0, 0])
        self.result(self.rotgrid, 'at', grid, 2, 3, destination=values[0])
        np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', values[0])['values'], matrix[1, 2], atol=8e-14)
        stack = self.handle('rotation_stack')
        self.result(self.rotgrid, 'mean', grid, 1, weights=[1., 2.], destination=stack)
        means = np.array([Reference.from_rotvec(rv[:, j]).mean(weights=[1, 2]).as_matrix() for j in range(3)])
        self.array(self.rotstack, 'as_matrix', stack, means)
        called.update(('inverse', 'compose_grid', 'compose_rotation', 'at', 'mean'))
        state = self.handle('rotation_rng')
        self.result(self.stream, 'from_seed', 77, destination=state)
        self.result(self.rotgrid, 'random', [2, 3], state, destination=out)
        quats = self.result(self.rotgrid, 'as_quat', out, n_values1=2, n_values2=3, n_values3=4)['values']
        np.testing.assert_allclose(np.linalg.norm(quats, axis=-1), 1., atol=5e-15)
        self.result(self.stream, 'from_seed', 77, destination=state)
        self.result(self.stream, 'random_stack', 6, state, destination=stack)
        expected_quats = self.result(self.rotstack, 'as_quat', stack, n_values1=6, n_values2=4)['values']
        np.testing.assert_array_equal(np.array([quats[i, j] for j in range(3) for i in range(2)]), expected_quats)
        called.add('random')
        self.assertEqual(called, set(self.rotgrid._specs))

    def test_grid_failure_alias_capacity_and_stream_rollback(self):
        grid = self.rotation_grid(np.zeros((2, 3, 3)))
        destination = self.rotation_grid(np.full((1, 1, 3), .1))
        before = self.result(self.rotgrid, 'as_quat', destination, n_values1=1, n_values2=1, n_values3=4)['values']
        self.assertEqual(self.rotgrid.from_rotvec(np.zeros((0, 2, 3)), destination=destination).status, 1)
        self.assertEqual(self.rotgrid.inverse(grid, destination=grid).status, 9)
        self.assertEqual(self.rotgrid.as_matrix(grid, n_values1=1, n_values2=3, n_values3=3, n_values4=3).status, 9)
        r = self.handle('rotation')
        self.assertEqual(self.rotgrid.from_rotations([r], [2, 3], destination=destination).status, 9)
        self.assertEqual(self.rotgrid.from_rotations([r], [1], destination=destination).status, 9)
        for shape in ([-1, 1], [0, 2]):
            state = self.handle('rotation_rng')
            control = self.handle('rotation_rng')
            for value in (state, control):
                self.result(self.stream, 'from_seed', -2**63, destination=value)
            self.assertEqual(self.rotgrid.random(shape, state, destination=destination).status, 1)
            self.assertEqual(self.result(self.stream, 'uniform', state), self.result(self.stream, 'uniform', control))
        np.testing.assert_array_equal(before, self.result(self.rotgrid, 'as_quat', destination,
                                                        n_values1=1, n_values2=1, n_values3=4)['values'])
        def work(seed):
            with ExitStack() as context:
                value = context.enter_context(self.transforms.rng(seed))
                output = self.owner.rotation_grid_create().outputs['handle']
                context.callback(output.close)
                self.result(self.rotgrid, 'random', [2, 3], value._handle, destination=output)
                return self.result(self.rotgrid, 'as_quat', output, n_values1=2, n_values2=3, n_values3=4)['values']
        expected = work(77)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual in pool.map(work, [77]*8):
                np.testing.assert_array_equal(actual, expected)

    def test_grid_gimbal_joint_capacities_and_rigid_failures(self):
        grid = self.handle('rotation_grid')
        angles = np.array([[[0., 90., 0.], [10., 20., 30.]],
                           [[5., 90., 0.], [20., 30., 40.]]])
        self.result(self.rotgrid, 'from_euler', 'xyz', angles, degrees=True, destination=grid)
        options = dict(degrees=True, n_values1=2, n_values2=2, n_values3=3,
                       n_gimbal_lock1=2, n_gimbal_lock2=2)
        result = self.result(self.rotgrid, 'as_euler', grid, 'xyz', **options)
        np.testing.assert_array_equal(result['gimbal_lock'], [[True, False], [True, False]])
        self.assertEqual(result['gimbal_lock'].dtype, np.bool_)
        too_small = dict(options, n_gimbal_lock1=1)
        self.assertEqual(self.rotgrid.as_euler(grid, 'xyz', **too_small).status, 9)
        too_small = dict(options, n_values2=1)
        self.assertEqual(self.rotgrid.as_euler(grid, 'xyz', **too_small).status, 9)
        out = self.handle('rigid_grid')
        self.result(self.riggrid, 'identity', [2, 2], destination=out)
        expected = self.result(self.riggrid, 'as_matrix', out,
                              n_values1=2, n_values2=2, n_values3=4, n_values4=4)['values']
        for dims in ([0, 2], [-1, 2]):
            self.assertEqual(self.riggrid.identity(dims, destination=out).status, 1)
        self.assertEqual(self.riggrid.inverse(out, destination=out).status, 9)
        h = self.handle('rigid')
        self.assertEqual(self.riggrid.at(out, 0, 1, destination=h).status, 1)
        self.assertEqual(self.riggrid.from_transforms([h], [1, 2], destination=out).status, 9)
        self.assertEqual(self.riggrid.mean_axis(out, 3, destination=self.handle('rigid_stack')).status, 1)
        self.assertEqual(self.riggrid.mean(out, weights=[[-1.]], destination=h).status, 1)
        np.testing.assert_array_equal(expected, self.result(self.riggrid, 'as_matrix', out,
            n_values1=2, n_values2=2, n_values3=4, n_values4=4)['values'])
        def mean_translation(offset):
            owner = self.owner.rigid_grid_create().outputs['handle']
            result = self.owner.rigid_create().outputs['handle']
            try:
                translations = np.arange(12).reshape(2, 2, 3)*.1+offset
                self.result(self.riggrid, 'from_translation', translations, destination=owner)
                self.result(self.riggrid, 'mean', owner, weights=[[1.], [2.]], destination=result)
                return self.result(self.rigid, 'translation', result)['values']
            finally:
                owner.close()
                result.close()
        with ThreadPoolExecutor(max_workers=4) as pool:
            for offset, actual in enumerate(pool.map(mean_translation, range(8))):
                weighted = (np.arange(12).reshape(2, 2, 3)*.1+offset)*np.array([1., 2.])[:, None, None]
                np.testing.assert_allclose(actual, weighted.sum(axis=(0, 1))/6, atol=5e-14)

    def test_every_rigid_grid_overload(self):
        rv = np.arange(18).reshape(2, 3, 3)*.013-.1
        rotations = self.rotation_grid(rv)
        matrices = np.broadcast_to(np.eye(4), (2, 3, 4, 4)).copy()
        matrices[..., :3, :3] = Reference.from_rotvec(rv.reshape(-1, 3)).as_matrix().reshape(2, 3, 3, 3)
        translation = np.arange(18).reshape(2, 3, 3)*.1
        matrices[..., :3, 3] = translation
        grid = self.handle('rigid_grid')
        self.assertFalse(self.result(self.riggrid, 'valid', grid)['values'])
        np.testing.assert_array_equal(self.result(self.riggrid, 'get_shape', grid)['values'], [0, 0])
        called = {'valid', 'get_shape'}
        self.result(self.riggrid, 'identity', [2, 3], destination=grid)
        self.array(self.riggrid, 'as_matrix', grid, np.broadcast_to(np.eye(4), (2, 3, 4, 4)))
        called.add('identity')
        for name, data, wanted in (
                ('from_matrix', matrices, matrices),
                ('from_translation', translation, np.broadcast_to(np.eye(4), (2, 3, 4, 4)).copy()),
                ('from_rotation', rotations, np.broadcast_to(np.eye(4), (2, 3, 4, 4)).copy())):
            if name=='from_translation':
                wanted[..., :3, 3] = translation
            if name=='from_rotation':
                wanted[..., :3, :3] = matrices[..., :3, :3]
            self.result(self.riggrid, name, data, destination=grid)
            self.array(self.riggrid, 'as_matrix', grid, wanted)
            called.add(name)
        values, rvalues = [], []
        for j in range(3):
            for i in range(2):
                h, r = self.handle('rigid'), self.handle('rotation')
                self.result(self.rigid, 'from_matrix', matrices[i, j], destination=h)
                self.result(self.rotation, 'from_rotvec', rv[i, j], destination=r)
                values.append(h)
                rvalues.append(r)
        self.result(self.riggrid, 'from_transforms', values, [2, 3], destination=grid)
        called.add('from_transforms')
        self.array(self.riggrid, 'as_matrix', grid, matrices)
        for name, args in (('from_components_array', (translation, rvalues, [2, 3])),
                            ('from_components_rotation_grid', (translation, rotations))):
            self.result(self.riggrid, name, *args, destination=grid)
            self.array(self.riggrid, 'as_matrix', grid, matrices)
            called.add(name)
        self.array(self.riggrid, 'translation', grid, translation)
        for output, constructor, width in (('as_exp_coords', 'from_exp_coords', 6),
                                            ('as_dual_quat', 'from_dual_quat', 8)):
            data = self.result(self.riggrid, output, grid, n_values1=2, n_values2=3, n_values3=width)['values']
            self.result(self.riggrid, constructor, data, destination=grid)
            self.array(self.riggrid, 'as_matrix', grid, matrices)
            called.update((output, constructor))
        called.update(('as_matrix', 'translation'))
        scalar, stack = self.handle('rigid'), self.handle('rigid_stack')
        self.result(self.riggrid, 'at', grid, 2, 3, destination=scalar)
        self.array(self.rigid, 'as_matrix', scalar, matrices[1, 2])
        self.result(self.riggrid, 'row', grid, 1, destination=stack)
        self.array(self.stack, 'as_matrix', stack, matrices[0])
        self.result(self.riggrid, 'column', grid, 2, destination=stack)
        self.array(self.stack, 'as_matrix', stack, matrices[:, 1])
        called.update(('at', 'row', 'column'))
        out = self.handle('rigid_grid')
        self.result(self.riggrid, 'inverse', grid, destination=out)
        self.array(self.riggrid, 'as_matrix', out, np.linalg.inv(matrices))
        self.result(self.riggrid, 'power', grid, 1., destination=out)
        self.array(self.riggrid, 'as_matrix', out, matrices)
        self.result(self.riggrid, 'compose_grid', grid, out, destination=self.handle('rigid_grid'))
        self.result(self.riggrid, 'compose_single', grid, scalar, destination=out)
        self.array(self.riggrid, 'as_matrix', out, matrices@matrices[1, 2])
        self.result(self.riggrid, 'row', grid, 1, destination=stack)
        self.result(self.riggrid, 'compose_stack', grid, stack, destination=out)
        self.array(self.riggrid, 'as_matrix', out, matrices@matrices[0])
        called.update(('inverse', 'power', 'compose_grid', 'compose_single', 'compose_stack'))
        point = np.array([1., 2., 3.])
        expected = np.einsum('...ij,j->...i', matrices[..., :3, :3], point)+translation
        for name, arg in (('apply_vector', point), ('apply_points', point.reshape(1, 3)),
                           ('apply_grid_points', point.reshape(1, 1, 3))):
            key = 'point' if name=='apply_vector' else 'points'
            self.array(self.riggrid, name, grid, expected, **{key:arg})
            called.add(name)
        self.result(self.riggrid, 'mean', grid, destination=scalar)
        wanted = np.eye(4)
        wanted[:3, :3] = Reference.from_rotvec(rv.reshape(-1, 3)).mean().as_matrix()
        wanted[:3, 3] = translation.mean(axis=(0, 1))
        self.array(self.rigid, 'as_matrix', scalar, wanted)
        self.result(self.riggrid, 'mean_axis', grid, 1, weights=[[1.], [2.]], destination=stack)
        wanted = matrices[0].copy()
        for j in range(3):
            wanted[j, :3, :3] = Reference.from_rotvec(rv[:, j]).mean(weights=[1, 2]).as_matrix()
            wanted[j, :3, 3] = np.average(translation[:, j], axis=0, weights=[1, 2])
        self.array(self.stack, 'as_matrix', stack, wanted)
        called.update(('mean', 'mean_axis'))
        self.assertEqual(called, set(self.riggrid._specs))

    def test_alignment_optional_sensitivity_and_failures(self):
        b = np.array([[1., 0., .2], [0., 1., .1], [.3, .2, 1.], [1., 1., 1.]])
        a = Reference.from_rotvec([.2, -.1, .3]).apply(b)
        a[0] += [.001, -.002, .003]
        weights = [1., 2., 3., 4.]
        want, residual, sensitivity = Reference.align_vectors(a, b, weights, return_sensitivity=True)
        r = self.handle('rotation')
        for name in ('align_vectors', 'align_vectors_sensitivity'):
            result = self.result(self.rotation, name, a, b, weights=weights, destination=r)
            np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', r)['values'], want.as_matrix(), atol=1e-12)
            self.assertAlmostEqual(result['rssd'], residual, delta=1e-10)
            if name.endswith('sensitivity'):
                np.testing.assert_allclose(result['sensitivity'], sensitivity, rtol=3e-12, atol=1e-12)
        before = self.result(self.rotation, 'as_quat', r)['values'].copy()
        for aa, bb, ww in ((a, b[:2], weights), (a, b, [1]), (a, b, [-1]*4),
                            (np.full((4, 3), np.nan), b, weights)):
            self.assertEqual(self.rotation.align_vectors(aa, bb, weights=ww, destination=r).status, 1)
            np.testing.assert_array_equal(self.result(self.rotation, 'as_quat', r)['values'], before)
        self.result(self.rotation, 'align_vectors', [[1., 0., 0.]], [[0., 1., 0.]], destination=r)
        self.assertEqual(self.rotation.align_vectors_sensitivity([[1., 0., 0.]], [[0., 1., 0.]], destination=r).status, 1)
        infinite_weights = [np.inf, 2., 3., 4.]
        infinite_fit, infinite_residual = Reference.align_vectors(a, b, infinite_weights)
        result = self.result(self.rotation, 'align_vectors', a, b,
                             weights=infinite_weights, destination=r)
        np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', r)['values'],
                                   infinite_fit.as_matrix(), atol=2e-12)
        self.assertAlmostEqual(result['rssd'], infinite_residual, delta=1e-10)
        self.assertEqual(self.rotation.align_vectors_sensitivity(a, b,
            weights=infinite_weights, destination=r).status, 1)
        owned, rssd, ss = self.transforms.rotation.align_vectors(a, b, weights, return_sensitivity=True)
        with owned:
            np.testing.assert_allclose(owned.as_matrix(), want.as_matrix(), atol=1e-12)
            self.assertAlmostEqual(rssd, residual, delta=1e-10)
            np.testing.assert_allclose(ss, sensitivity, atol=1e-12)

    def test_owned_rigid_facade_operations(self):
        factory = self.transforms.rigid
        with ExitStack() as context:
            rotation = context.enter_context(self.transforms.rotation.from_rotvec([.2, -.1, .3]))
            tf = context.enter_context(factory.from_components([1., 2., 3.], rotation))
            self.assertIsInstance(tf, RigidTransform)
            matrix = np.eye(4)
            matrix[:3, :3] = rotation.as_matrix()
            matrix[:3, 3] = [1., 2., 3.]
            np.testing.assert_allclose(tf.as_matrix(), matrix, atol=5e-14)
            translation_only = np.eye(4)
            translation_only[:3, 3] = [1., 2., 3.]
            rotation_only = matrix.copy()
            rotation_only[:3, 3] = 0
            for item, wanted in ((factory.identity(), np.eye(4)),
                         (factory.from_translation([1., 2., 3.]), translation_only),
                         (factory.from_rotation(rotation), rotation_only),
                         (factory.from_matrix(matrix), matrix),
                         (factory.from_exp_coords(tf.as_exp_coords()), matrix),
                         (factory.from_dual_quat(tf.as_dual_quat()), matrix),
                         (factory.from_dual_quat(tf.as_dual_quat(scalar_first=True), scalar_first=True), matrix)):
                context.enter_context(item)
                np.testing.assert_allclose(item.as_matrix(), wanted, atol=1e-13)
            for item in (tf.copy(), tf**1, tf.inv()):
                context.enter_context(item)
            product = context.enter_context(tf*tf)
            np.testing.assert_allclose(product.as_matrix(), matrix@matrix, atol=1e-13)
            inverse = context.enter_context(tf.inv())
            np.testing.assert_allclose(inverse.as_matrix(), np.linalg.inv(matrix), atol=1e-13)
            half = context.enter_context(tf**.5)
            np.testing.assert_allclose(half.as_matrix()@half.as_matrix(), matrix, atol=1e-13)
            extracted = context.enter_context(tf.rotation)
            np.testing.assert_allclose(extracted.as_matrix(), matrix[:3, :3], atol=1e-13)
            for points in ([1., 2., 3.], [[1., 2., 3.], [3., 2., 1.]]):
                wanted = np.asarray(points)@matrix[:3, :3].T+matrix[:3, 3]
                np.testing.assert_allclose(tf.apply(points), wanted, atol=1e-13)
                np.testing.assert_allclose(tf.apply(wanted, inverse=True), points, atol=1e-13)
            stack = context.enter_context(factory.from_matrix(np.stack([matrix, matrix])))
            self.assertEqual(len(stack), 2)
            for item in (stack[0], stack[-1], stack[::-1], stack.copy(), stack.inv(), stack**.5,
                         stack*tf, tf*stack, stack*stack, stack.mean(), tf.mean(),
                         factory.from_translation([[1., 2., 3.], [2., 3., 4.]]), factory.identity(2)):
                context.enter_context(item)
            for method, data in (('from_exp_coords', stack.as_exp_coords()),
                                 ('from_dual_quat', stack.as_dual_quat())):
                item = context.enter_context(getattr(factory, method)(data))
                np.testing.assert_allclose(item.as_matrix(), stack.as_matrix(), atol=1e-13)
            r = context.enter_context(stack.rotation)
            broadcast = context.enter_context(factory.from_components([1., 2., 3.], r))
            np.testing.assert_allclose(broadcast.as_matrix(), stack.as_matrix(), atol=1e-13)
            np.testing.assert_allclose(stack.translation, np.tile([1., 2., 3.], (2, 1)))
            np.testing.assert_allclose(stack.apply([1., 2., 3.]), np.tile(tf.apply([1., 2., 3.]), (2, 1)))
            np.testing.assert_allclose(stack.apply([[1., 2., 3.]]), stack.apply([1., 2., 3.]))
            for operation in (copy.copy, copy.deepcopy, pickle.dumps):
                with self.assertRaises(TypeError):
                    operation(tf)
            with self.assertRaises(IndexError):
                stack[2]
            with self.assertRaises(TypeError):
                len(tf)
            with self.assertRaises(ValueError):
                factory.identity(0)
            with self.assertRaises(ValueError):
                stack[[]]
            with self.assertRaises(ValueError):
                stack.mean(weights=[0., 0.])
        self.assertTrue(tf.closed)
        with self.assertRaises(ValueError):
            tf.as_matrix()

    def test_strict_c_cpp_grid_and_alignment_clients(self):
        headers = ''.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text()
                          for g in ('spatial_transform_ownership', 'spatial_rotation',
                                    'spatial_rotation_grid', 'spatial_rigid_grid'))
        def call(group, name, **changes):
            symbol = 'scifort_'+group+'_'+name
            params = re.search(r'void '+symbol+r'\(([^;]+)\);', headers)[1]
            names = re.findall(r'\barg_(\w+)\b', params)
            values = dict(handle='&r', status='&status', self='grid', destination='grid',
                n_rotations1='4', n_rotations_shape1='2', rotations='rotations', rotations_shape='shape',
                n_values1='2', n_values2='2', n_values3='3', n_values4='3', values='matrix',
                used_values1='&used1', used_values2='&used2', used_values3='&used3', used_values4='&used4',
                n_a1='3', n_a2='3', n_b1='3', n_b2='3', a='eye', b='eye',
                has_weights='0', n_weights1='0', weights='weights', rssd='&rssd',
                n_sensitivity1='3', n_sensitivity2='3', sensitivity='sensitivity', n_dims1='2', dims='shape')
            values.update(changes)
            return symbol+'('+','.join(values[n] for n in names)+');'
        lines = ['#include "scifort_generated_spatial_transform_ownership.h"',
            '#include "scifort_generated_spatial_rotation.h"',
            '#include "scifort_generated_spatial_rotation_grid.h"',
            '#include "scifort_generated_spatial_rigid_grid.h"', 'int main(void){',
            'void *r=0,*grid=0,*rigid=0;int status,used1,used2,used3,used4,shape[2]={2,2};',
            'double matrix[64],eye[9]={1,0,0,0,1,0,0,0,1},weights[1]={1},rssd,sensitivity[9];',
            call('spatial', 'rotation_create'), 'if(status)return 1;',
            call('spatial_rotation', 'align_vectors_sensitivity', destination='r'),
            'if(status||rssd>1e-12||sensitivity[0]<=0)return 2;',
            call('spatial', 'rotation_grid_create', handle='&grid'),
            call('spatial', 'rigid_grid_create', handle='&rigid'), 'if(status)return 3;',
            'void *rotations[4]={r,r,r,r};', call('spatial_rotation_grid', 'from_rotations'),
            'if(status)return 4;', call('spatial_rotation_grid', 'as_matrix'),
            'if(status||used1!=2||used2!=2||used3!=3||used4!=3||matrix[0]!=1)return 5;',
            call('spatial_rigid_grid', 'identity', destination='rigid'), 'if(status)return 6;',
            call('spatial_rigid_grid', 'as_matrix', self='rigid', n_values3='4', n_values4='4'),
            'if(status||used3!=4||used4!=4||matrix[0]!=1)return 7;',
            'shape[0]=3;', call('spatial_rotation_grid', 'from_rotations'),
            'if(status!=9)return 8;',
            call('spatial', 'rigid_grid_destroy', handle='&rigid'),
            call('spatial', 'rotation_grid_destroy', handle='&grid'),
            call('spatial', 'rotation_destroy'), 'return 0;}']
        source = self.folder/'grid_client.c'
        source.write_text('\n'.join(lines)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            executable = self.folder/(compiler+'-grid-client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', fixture.ROOT/'include', source, self.path, '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)
