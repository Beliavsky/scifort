# SPDX-License-Identifier: MIT
"""Independent validation of the per-draw sampling protocol and public aliases."""
import copy
import subprocess
import unittest

from test_generator import HERE
import generate_python
import generate_sampling_facades


def specification(vector=False):
    shapes = dict(samples=['n_samples'], loc=['n_samples'])
    shapes['p' if vector else 'scale'] = ['n_prob', 'n_samples'] if vector else ['n_samples']
    metadata = {arg: dict(category='real', rank=len(shape),
        intent='out' if arg == 'samples' else 'in') for arg, shape in shapes.items()}
    metadata['state'] = dict(category='state', rank=0, intent='inout')
    definitions = dict(n_samples=dict(argument='loc', axis=None))
    if vector:
        definitions['n_prob'] = dict(argument='p', axis=1)
    return dict(shapes=shapes, dimensions=list(definitions), definitions=definitions,
        minimums={dim: 0 for dim in definitions}, metadata=metadata, status='status',
        inputs=['state', 'loc', 'p' if vector else 'scale'], outputs=['samples'],
        state_codecs=dict(state=dict(length=6)))


class SamplingFacadeTests(unittest.TestCase):
    def setUp(self):
        self.options = dict(group='draws', methods=dict(
            normal_nd=dict(method='normal', parameters=dict(loc='loc', scale='scale'),
                           defaults=dict(loc=0., scale=1.), probabilities=None),
            trials_nd=dict(method='trials', parameters=dict(P='p', loc='loc'),
                           defaults=dict(loc=0.), probabilities='p')))
        self.metadata = dict(draws=dict(reductions={}, defaults={},
            specs=dict(normal=specification(), trials=specification(True))))

    def emit(self, options=None, metadata=None):
        return generate_sampling_facades.prepare(self.options if options is None else options,
            self.metadata if metadata is None else metadata, generate_python.py_name)

    def test_signature_aliases_and_repeatability(self):
        source = self.emit()
        self.assertEqual(source, self.emit())
        compile(source, 'sampling facades', 'exec')
        self.assertIn('def normal_nd(self, state, size=None, *, loc=0.0, scale=1.0, out=None):', source)
        self.assertIn('def trials_nd(self, state, size=None, *, P, loc=0.0, out=None):', source)
        self.assertIn("{'p': P, 'loc': loc}", source)

    def test_reject_invalid_policy_and_protocol(self):
        for bad in ({}, [], dict(group='missing', methods={}), dict(self.options, typo=True)):
            with self.assertRaises(ValueError):
                self.emit(bad)
        mutations = [lambda s: s['shapes'].update(scale=['n_prob']),
                     lambda s: s['metadata']['state'].update(intent='in'),
                     lambda s: s['metadata']['scale'].update(category='integer'),
                     lambda s: s['definitions']['n_samples'].update(argument='samples'),
                     lambda s: s['minimums'].update(n_samples=1),
                     lambda s: s.update(synthetic_status=True),
                     lambda s: s.update(output_dimensions=dict(n_samples=1)),
                     lambda s: s['state_codecs']['state'].update(length=0)]
        for mutate in mutations:
            metadata = copy.deepcopy(self.metadata)
            mutate(metadata['draws']['specs']['normal'])
            with self.assertRaises(ValueError):
                self.emit(metadata=metadata)
        for field, value in [('method', 'missing'), ('parameters', dict(out='loc', scale='scale')),
                             ('parameters', dict(loc='loc', scale='loc')),
                             ('defaults', dict(loc=True)), ('defaults', dict(typo=1.)),
                             ('probabilities', 'loc'), ('probabilities', 'missing')]:
            options = copy.deepcopy(self.options)
            options['methods']['normal_nd'][field] = value
            with self.assertRaises(ValueError):
                self.emit(options)

    def test_independent_numpy_packing_and_output_aliases(self):
        source = self.emit().replace('from ._runtime import StateBuffer',
                                    'from types import SimpleNamespace as StateBuffer')
        script = r'''
import numpy as np
from types import SimpleNamespace
scope = {}
exec(SOURCE, scope)
owner = object()
state = SimpleNamespace(_library=owner, _state=np.ones(6, dtype=np.int64))
class Bridge:
    _library = owner
    def normal(self, state, loc, scale):
        np.testing.assert_equal(loc, [1, 3, 2, 4])
        np.testing.assert_equal(scale, [5, 5, 6, 6])
        assert not np.shares_memory(loc, original)
        state._state += 1
        return SimpleNamespace(status=0, outputs=dict(samples=loc+scale))
    def trials(self, state, p, loc):
        assert p.shape == (3, 4) and p.flags.f_contiguous
        np.testing.assert_equal(p, [[.1, .1, .4, .4], [.2, .2, .5, .5], [.3, .3, .6, .6]])
        return SimpleNamespace(status=0, outputs=dict(samples=p.sum(axis=0)+loc))
api = scope['SamplingNDMethods']()
api._nd_bridge = Bridge()
original = np.array([[1., 2.], [3., 4.]])
out = np.empty((2, 2), order='C')
assert api.normal_nd(state, loc=original, scale=[5, 6], out=out) is out
np.testing.assert_equal(out, original+[5, 6])
np.testing.assert_equal(state._state, 2)
result = api.trials_nd(state, (2, 2), P=[[.1, .2, .3], [.4, .5, .6]])
np.testing.assert_allclose(result, [[.6, 1.5], [.6, 1.5]])
try:
    api.normal_nd(state, loc=original, scale=[5, 6], out=original)
except ValueError:
    pass
else:
    raise AssertionError('original alias was hidden')
np.testing.assert_equal(state._state, 2)
'''
        result = subprocess.run(['python', '-c', 'SOURCE='+repr(source)+'\n'+script],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
