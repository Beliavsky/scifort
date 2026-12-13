# SPDX-License-Identifier: MIT
"""Owned Python rotation conveniences exercise generated native interfaces."""
import copy
import io
import pickle
import re
import unittest
import warnings
from contextlib import redirect_stdout
from types import SimpleNamespace
import numpy as np
from scipy.spatial.transform import Rotation as Reference, Slerp
from scifort import Rotation, RotationRNG, RotationSlerp, _generated
from scifort._spatial_transforms import SpatialTransforms, SPATIAL_TRANSFORM_GROUPS
from scifort.spatial import Spatial
from build_library import ROOT
import test_rotation_stream_c_api as stream_tests


class RotationFacadeTests(unittest.TestCase):
    roots = stream_tests.RotationStreamTests.roots
    build_label = stream_tests.RotationStreamTests.build_label
    setup_fixture = stream_tests.RotationStreamTests.setup_fixture

    @classmethod
    def setUpClass(cls):
        stream_tests.RotationStreamTests.setUpClass.__func__(cls)
        groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library)
                  for g in SPATIAL_TRANSFORM_GROUPS}
        cls.transforms = Spatial(object(), groups).transform

    def own(self, value):
        self.addCleanup(value.close)
        return value

    def same(self, value, reference):
        self.assertIsInstance(value, Rotation)
        np.testing.assert_allclose(value.as_matrix(), reference.as_matrix(),
                                   rtol=3e-13, atol=5e-14)

    def test_constructors_conversions_and_layouts(self):
        factory = self.transforms.rotation
        for vectors in (np.array([.2, -.1, .3]),
                        np.array([[.2, -.1, .3], [-.3, .4, .1]])):
            reference = Reference.from_rotvec(vectors)
            for name, data in (('from_quat', reference.as_quat()),
                               ('from_matrix', reference.as_matrix()),
                               ('from_rotvec', vectors), ('from_mrp', reference.as_mrp())):
                for array in (data, data.astype('>f8'), data[::-1][::-1]):
                    value = self.own(getattr(factory, name)(array))
                    self.same(value, reference)
                    np.testing.assert_allclose(value.as_rotvec(), vectors, atol=5e-14)
                    np.testing.assert_allclose(value.as_mrp(), reference.as_mrp(), atol=5e-14)
                    np.testing.assert_allclose(value.as_quat(scalar_first=True),
                                               reference.as_quat(scalar_first=True), atol=5e-14)
        for seq, angles in (('z', .3), ('z', [.1, .2]), ('z', [[.1], [.2]]),
                            ('xyz', [.1, .2, .3]), ('XYZ', [[.1, .2, .3], [.2, .1, -.1]])):
            value = self.own(factory.from_euler(seq, angles))
            self.same(value, Reference.from_euler(seq, angles))
        for axes, angles in (([0., 0., 1.], .2), (np.eye(3), [.1, .2, .3]),
                             ([[0., 0., 1.]], [.1, .2]),
                             (np.eye(3), [[.1, .2, .3], [.2, .1, .4]])):
            value = self.own(factory.from_davenport(axes, 'extrinsic', angles))
            self.same(value, Reference.from_davenport(axes, 'extrinsic', angles))
        self.same(self.own(factory.identity()), Reference.identity())
        self.same(self.own(factory.identity(2)), Reference.identity(2))
        self.assertEqual(self.own(factory.identity(0)).as_quat().shape, (0, 4))
        for bad in (-1, True, 1.5):
            with self.assertRaises((TypeError, ValueError)):
                factory.identity(bad)
        with self.assertRaises(TypeError):
            factory.from_quat([0j, 0, 0, 1])
        with self.assertRaises(ValueError):
            factory.from_rotvec([1., 2.])

    def test_operations_broadcasting_and_indexing(self):
        factory = self.transforms.rotation
        reference = Reference.from_rotvec([[.2, -.1, .3], [-.3, .4, .1], [.1, .2, -.2]])
        value = self.own(factory.from_quat(reference.as_quat()))
        single = self.own(factory.from_rotvec([.1, .2, .3]))
        scalar = Reference.from_rotvec([.1, .2, .3])
        self.assertEqual(len(value), 3)
        for key in (0, -1, slice(None, None, -1), [2, 0], np.array([True, False, True])):
            self.same(self.own(value[key]), reference[key])
        self.assertEqual(len(self.own(value[[]])), 0)
        with self.assertRaises(IndexError):
            value[3]
        with self.assertRaises(TypeError):
            len(single)
        with self.assertRaises(TypeError):
            single[0]
        for left, right, wanted in ((value, single, reference*scalar),
                                    (single, value, scalar*reference),
                                    (value, value, reference*reference),
                                    (single, single, scalar*scalar)):
            self.same(self.own(left*right), wanted)
        for native, wanted in ((value, reference), (single, scalar)):
            self.same(self.own(native.inv()), wanted.inv())
            self.same(self.own(native**.5), wanted**.5)
            self.same(self.own(native.copy()), wanted)
            np.testing.assert_allclose(native.magnitude(), wanted.magnitude(), atol=5e-14)
            self.assertTrue(np.all(native.approx_equal(native, atol=1e-10)))
            for vectors in ([1., 2., 3.], [[1., 2., 3.]], np.eye(3)):
                np.testing.assert_allclose(native.apply(vectors, inverse=True),
                                           wanted.apply(vectors, inverse=True), atol=5e-14)
        self.same(self.own(value.mean(weights=[1., 2., 3.])), reference.mean(weights=[1., 2., 3.]))
        self.same(self.own(single.mean()), scalar)
        self.same(self.own(factory.concatenate([single, value])), Reference.concatenate([scalar, reference]))
        self.assertEqual(len(self.own(factory.concatenate([]))), 0)

    def test_angles_gimbal_flags_and_lifetimes(self):
        factory = self.transforms.rotation
        for angles in ([.1, .2, .3], [[.1, .2, .3], [.2, .3, .1]]):
            value = self.own(factory.from_euler('xyz', angles))
            np.testing.assert_allclose(value.as_euler('xyz'), angles, atol=5e-14)
            np.testing.assert_allclose(value.as_davenport(np.eye(3), 'extrinsic'), angles, atol=5e-14)
        for angles in ([0., 90., 0.], [[0., 90., 0.], [10., 20., 30.]]):
            value = self.own(factory.from_euler('xyz', angles, degrees=True))
            with self.assertWarns(UserWarning):
                value.as_euler('xyz', degrees=True)
            with warnings.catch_warnings(record=True) as emitted:
                result, flags = value.as_euler('xyz', degrees=True, return_gimbal_lock=True)
            self.assertEqual(len(emitted), 0)
            self.assertTrue(np.any(flags))
            self.same(self.own(factory.from_euler('xyz', result, degrees=True)),
                      Reference.from_euler('xyz', angles, degrees=True))
        value = factory.identity()
        for operation in (copy.copy, copy.deepcopy, pickle.dumps):
            with self.assertRaises(TypeError):
                operation(value)
        with value:
            self.assertFalse(value.closed)
        value.close()
        self.assertTrue(value.closed)
        with self.assertRaises(ValueError):
            value.as_matrix()

    def test_explicit_stream_replay_and_full_width_seeds(self):
        factory = self.transforms.rotation
        for seed in (-2**63, -1, 0, 2**53+1, 2**63-1):
            state = self.own(self.transforms.rng(seed))
            self.assertIsInstance(state, RotationRNG)
            first = self.own(factory.random(state=state))
            second = self.own(factory.random(4, state=state))
            following = state.uniform()
            state.reseed(seed)
            self.assertEqual(len(self.own(factory.random(0, state=state))), 0)
            np.testing.assert_array_equal(first.as_quat(), self.own(factory.random(state=state)).as_quat())
            np.testing.assert_array_equal(second.as_quat(), self.own(factory.random(4, state=state)).as_quat())
            self.assertEqual(state.uniform(), following)
        with self.assertRaises(TypeError):
            factory.random()
        with self.assertRaises(TypeError):
            factory.random(state=np.random.default_rng(0))
        for seed in (True, 1.5, 2**63, -2**63-1):
            with self.assertRaises((TypeError, ValueError, OverflowError)):
                self.transforms.rng(seed)
        other = SpatialTransforms({g: getattr(_generated, g[0].upper()+g[1:])(self.library)
                                   for g in SPATIAL_TRANSFORM_GROUPS})
        state = self.own(other.rng(0))
        with self.assertRaises(TypeError):
            factory.random(state=state)
        state.close()
        with self.assertRaises(ValueError):
            state.uniform()

    def test_slerp_independent_keyframes_and_reuse(self):
        reference = Reference.from_rotvec([[.2, -.1, .3], [-.3, .4, .1], [.1, .2, -.2]])
        source = self.transforms.rotation.from_quat(reference.as_quat())
        interpolator = self.own(self.transforms.slerp([0., 1., 2.], source))
        self.assertIsInstance(interpolator, RotationSlerp)
        source.close()
        expected = Slerp([0., 1., 2.], reference)
        for query in (.4, [0., .4, 1., 1.8, 2.]):
            self.same(self.own(interpolator(query)), expected(query))
        self.assertEqual(len(self.own(interpolator([]))), 0)
        for query in (-1., 3., [np.nan], [[.5]]):
            with self.assertRaises(ValueError):
                interpolator(query)
        self.same(self.own(interpolator(.7)), expected(.7))
        for operation in (copy.copy, copy.deepcopy, pickle.dumps):
            with self.assertRaises(TypeError):
                operation(interpolator)
        interpolator.close()
        with self.assertRaises(ValueError):
            interpolator(.5)

    def test_documented_owned_object_example(self):
        guide = (ROOT/'docs/spatial_transform_c_api.md').read_text(encoding='utf-8')
        example = next(block for block in re.findall(r'```python\n(.*?)```', guide, re.S)
                       if block.startswith('transform = api.spatial.transform'))
        api = SimpleNamespace(spatial=SimpleNamespace(transform=self.transforms))
        with redirect_stdout(io.StringIO()) as printed:
            exec(compile(example, 'spatial_transform_c_api.md', 'exec'), {'api': api})
        self.assertTrue(printed.getvalue())


if __name__ == '__main__':
    unittest.main()
