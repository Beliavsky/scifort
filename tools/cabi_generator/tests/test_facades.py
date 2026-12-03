# SPDX-License-Identifier: MIT
"""Independent named facade policy, aliases and typed-partner validation."""
import copy
import unittest
from test_generator import HERE
import generate_facades
import generate_python
import test_reductions as fixtures


class FacadeTests(unittest.TestCase):
    def setUp(self):
        info = lambda category, rank=0: dict(category=category, rank=rank, intent='in')
        spec = dict(inputs=['packed', 'extents', 'trials', 'shift', 'along', 'retained'],
            outputs=['totals', 'shape_out', 'rank_out'], metadata=dict(
                packed=info('real', 1), extents=info('integer', 1), trials=info('real'),
                shift=info('real'), along=info('integer'), retained=info('integer')))
        typed = copy.deepcopy(spec)
        for arg in ('packed', 'trials'):
            typed['metadata'][arg]['category'] = 'integer'
        rule = dict(method='raw_sum', name='sum_nd', input='packed', shape='extents',
                    output='totals', output_shape='shape_out', output_rank='rank_out',
                    axis='along', keepdims='retained', count='k', max_rank=4)
        self.metadata = dict(tensors=dict(specs=dict(raw_sum=spec, typed_sum=typed),
            reductions=dict(sum_nd=rule, typed_nd=dict(rule, method='typed_sum', name='typed_nd')),
            defaults=dict(raw_sum=dict(shift=0.), typed_sum=dict(shift=0.))))
        self.policy = dict(NamedMethods=dict(group='tensors', methods=dict(
            weighted_nd=dict(method='sum_nd', integer_method='typed_nd',
                             parameters=dict(N='trials', loc='shift')))))

    def emit(self, policy=None, metadata=None):
        return generate_facades.prepare(self.policy if policy is None else policy,
            self.metadata if metadata is None else metadata, generate_python.py_name)

    def test_explicit_signatures_aliases_and_opt_in(self):
        source = self.emit()
        self.assertEqual(source, self.emit())
        self.assertIn('def weighted_nd(self, data, *, N, loc=0.0, axis=None, keepdims=False, out=None):', source)
        self.assertIn("{'trials': N, 'shift': loc}", source)
        self.assertIn("'integer_parameters': ['trials']", source)
        compile(source, 'generated facade', 'exec')
        self.assertEqual(self.emit({}), '')

    def test_emission_from_independent_reviewed_array_fixture(self):
        fixtures.ReductionTests.setUp(self)
        self.policy['reduction_facades'] = dict(NamedMethods=dict(group='tensors', methods=dict(
            weighted_nd=dict(method='sum_nd', parameters=dict(weight='factor', offset='bias')))))
        outputs = fixtures.ReductionTests.emit(self)
        path = self.root/'python/example/_facades.py'
        self.assertIn('def weighted_nd(self, data, *, weight, offset=0.0, axis=None, keepdims=False, out=None):',
                      outputs[path])
        compile(outputs[path], str(path), 'exec')
        self.policy.pop('reduction_facades')
        plain = fixtures.ReductionTests.emit(self)
        self.assertNotIn(path, plain)
        for name in ('_generated.py', '_runtime.py', '_reductions.py'):
            unchanged = path.with_name(name)
            self.assertEqual(outputs[unchanged], plain[unchanged])

    def test_bad_names_aliases_roles_and_partners(self):
        entry = self.policy['NamedMethods']['methods']['weighted_nd']
        with self.assertRaises(ValueError):
            generate_facades.prepare(None, self.metadata, generate_python.py_name)
        for bad in ([], dict(Unknown={}), dict(np=self.policy['NamedMethods'])):
            with self.subTest(policy=bad), self.assertRaises(ValueError):
                self.emit(bad)
        for change in (dict(method='missing'), dict(method='typed_nd'),
                       dict(integer_method='missing'), dict(integer_method='sum_nd'),
                       dict(parameters=[]), dict(parameters={'N': 'missing', 'loc': 'shift'}),
                       dict(parameters={'N': 'trials', 'loc': 'trials'}),
                       dict(parameters={'axis': 'trials', 'loc': 'shift'}),
                       dict(parameters={'class': 'trials', 'loc': 'shift'}),
                       dict(parameters={'True': 'trials', 'loc': 'shift'}),
                       dict(parameters={'None': 'trials', 'loc': 'shift'}),
                       dict(parameters={'\u212a': 'trials', 'loc': 'shift'}),
                       dict(parameters={'_invoke': 'trials', 'loc': 'shift'}),
                       dict(parameters={'N': [], 'loc': 'shift'}), dict(typo=True)):
            policy = copy.deepcopy(self.policy)
            policy['NamedMethods']['methods']['weighted_nd'] = dict(entry, **change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.emit(policy)
        for mutate in (lambda g: g['reductions']['typed_nd'].update(max_rank=5),
                       lambda g: g['defaults']['typed_sum'].update(shift=2.),
                       lambda g: g['specs']['typed_sum']['metadata']['shift'].update(rank=1),
                       lambda g: g['specs']['typed_sum']['inputs'].reverse()):
            metadata = copy.deepcopy(self.metadata)
            mutate(metadata['tensors'])
            with self.assertRaises(ValueError):
                self.emit(metadata=metadata)

    def test_runtime_without_optional_numpy_dependency(self):
        # The generator environment intentionally has no NumPy. Exercise the
        # emitted runtime in the normal Python interpreter, as compiled fixtures do.
        import subprocess
        script = r'''
from types import SimpleNamespace
from unittest.mock import Mock
import numpy as np
scope = {}
exec(SOURCE, scope)
owner = scope['NamedMethods']()
result = SimpleNamespace(status=0, outputs={})
owner._nd = SimpleNamespace(sum_nd=Mock(return_value=result), typed_nd=Mock(return_value=result))
data = np.array([[0, 1], [1, 0]], dtype=np.int64)
assert owner.weighted_nd(data, N=4, axis=-1) is result
kw = owner._nd.typed_nd.call_args.kwargs
assert kw['trials'] == 4 and kw['shift'] == 0. and kw['axis'] == -1
assert owner._nd.typed_nd.call_args.args[0] is data
owner.weighted_nd(data, N=4.)
assert owner._nd.sum_nd.call_count == 1
owner.weighted_nd(data.astype(float), N=4)
assert owner._nd.sum_nd.call_count == 2
for bad in ([[0, 2**63]], [[np.int64(-1), np.uint64(2**64-1)]],
            [np.array([-1], dtype='i8'), np.array([2**64-1], dtype='u8')],
            [[0., 2**40]], np.array([[2**31]], dtype=np.uint64)):
    try: owner.weighted_nd(bad, N=4.)
    except ValueError: pass
    else: raise AssertionError('unsafe integer conversion accepted')
owner._nd.sum_nd.return_value = SimpleNamespace(status=2)
try: owner.weighted_nd(data, N=4.)
except ValueError: pass
else: raise AssertionError('call status ignored')
'''
        result = subprocess.run(['python', '-c', 'SOURCE = '+repr(self.emit())+'\n'+script],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
