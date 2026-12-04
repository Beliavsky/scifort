# SPDX-License-Identifier: MIT
"""Review summary batch/event roles independently of SciFort's numerical modules."""
import copy
import subprocess
import unittest

from test_generator import HERE
import generate_python
import generate_summary_facades


class SummaryFacadeTests(unittest.TestCase):
    def setUp(self):
        shapes = dict(alpha=['k', 'nbatch'], n=['nbatch'], value=['k', 'k', 'nbatch'])
        self.spec = dict(shapes=shapes, dimensions=['k', 'nbatch'],
            definitions=dict(k=dict(argument='alpha', axis=1), nbatch=dict(argument='alpha', axis=2)),
            minimums=dict(k=1, nbatch=0), status='status', inputs=['alpha', 'n'], outputs=['value'],
            metadata={arg: dict(category='integer' if arg == 'n' else 'real', rank=len(shape),
                               intent='out' if arg == 'value' else 'in') for arg, shape in shapes.items()})
        self.metadata = dict(summaries=dict(specs=dict(covariance=self.spec), defaults={}, reductions={}))
        self.options = dict(group='summaries', methods=dict(covariance=dict(method='covariance',
            parameters=dict(alpha=['k'], n=[]), outputs=dict(value=['k', 'k']), defaults=dict(n=2))))

    def emit(self, options=None, metadata=None):
        return generate_summary_facades.prepare(self.options if options is None else options,
            self.metadata if metadata is None else metadata, generate_python.py_name)

    def test_density_boolean_protocol_and_original_storage(self):
        options = copy.deepcopy(self.options)
        rule = options['methods']['covariance']
        rule.update(booleans=['n'], defaults=dict(n=False))
        def emit():
            return generate_summary_facades.prepare(options,self.metadata,
                generate_python.py_name,kind='density')
        source = emit()
        self.assertIn('class DensityMethods(_EventFacade):',source)
        self.assertIn('def covariance(self, *, alpha, n=False, out=None):',source)
        source = source.replace('from ._runtime import ArrayResult',
            'from collections import namedtuple\nArrayResult = namedtuple("ArrayResult", "status outputs")')
        script = r'''
import numpy as np
from types import SimpleNamespace
scope={};exec(SOURCE,scope)
class Bridge:
    def covariance(self,alpha,n):
        assert n.dtype==np.intc
        np.testing.assert_equal(n,[0,1])
        return SimpleNamespace(status=0,outputs=dict(value=np.zeros((2,2,2))))
api=scope['DensityMethods']();api._bridge=Bridge()
assert api.covariance(alpha=[1.,2.],n=[False,True]).outputs['value'].shape==(2,2,2)
for bad in (0,1,[0,1],[False,1]):
    try:api.covariance(alpha=[1.,2.],n=bad)
    except TypeError:pass
    else:raise AssertionError('nonboolean flag accepted')
out=np.zeros((2,2,2));original=out.view(np.bool_).reshape(-1)[:2]
try:api.covariance(alpha=[1.,2.],n=original,out=dict(value=out))
except ValueError:pass
else:raise AssertionError('boolean conversion hid an original alias')
'''
        result=subprocess.run(['python','-c','SOURCE='+repr(source)+'\n'+script],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        for bad in (['alpha'], ['n','n'], [dict(n=1)], 'n', ['missing']):
            rule['booleans']=bad
            with self.assertRaises(ValueError):emit()
        rule['booleans']=['n'];rule['defaults']['n']=0
        with self.assertRaises(ValueError):emit()
        rule['defaults']['n']=False
        with self.assertRaises(ValueError):self.emit(options)

    def test_signature_roles_and_repeatability(self):
        source = self.emit()
        self.assertEqual(source, self.emit())
        self.assertIn('def covariance(self, *, alpha, n=2, out=None):', source)
        self.assertIn("'integers': ['n']", source)
        compile(source, 'summary facade', 'exec')

    def test_matrix_inputs_repeated_dimensions_and_packing(self):
        rule = self.options['methods']['covariance']
        rule['parameters'] = dict(alpha=['k', 'k'], n=[])
        self.spec['shapes']['alpha'] = ['k', 'k', 'nbatch']
        self.spec['metadata']['alpha']['rank'] = 3
        self.spec['definitions']['nbatch']['axis'] = 3
        source = self.emit().replace('from ._runtime import ArrayResult',
            'from collections import namedtuple\nArrayResult = namedtuple("ArrayResult", "status outputs")')
        script = r'''
import numpy as np
from types import SimpleNamespace
scope = {}
exec(SOURCE, scope)
class Bridge:
    def covariance(self, alpha, n):
        assert alpha.shape == (2, 2, 6) and alpha.flags.f_contiguous
        for i in range(2):
            for j in range(3):
                np.testing.assert_equal(alpha[:, :, i+2*j], original[i, 0])
        return SimpleNamespace(status=0, outputs=dict(value=alpha*n))
api = scope['SummaryMethods']()
api._bridge = Bridge()
original = np.arange(8.).reshape(2, 1, 2, 2)
for value in (original, np.asfortranarray(original), original.astype('>f8')):
    out = np.empty((2, 3, 2, 2))
    result = api.covariance(alpha=value, n=[2, 3, 5], out=dict(value=out))
    assert result.outputs['value'] is out
    np.testing.assert_equal(out, original*np.array([2, 3, 5])[None, :, None, None])
try:
    api.covariance(alpha=np.ones((2, 3)))
except ValueError:
    pass
else:
    raise AssertionError('repeated event dimension was not enforced')
'''
        result = subprocess.run(['python', '-c', 'SOURCE='+repr(source)+'\n'+script],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)

    def test_policy_and_protocol_rejections(self):
        for bad in ({}, [], dict(group='missing', methods={}), dict(self.options, typo=1)):
            with self.assertRaises(ValueError):
                self.emit(bad)
        mutations = [lambda s: s['shapes'].update(value=['k', 'nbatch']),
                     lambda s: s['definitions']['nbatch'].update(axis=1),
                     lambda s: s['minimums'].update(nbatch=1),
                     lambda s: s['metadata']['value'].update(category='integer'),
                     lambda s: s['metadata']['n'].update(rank=0),
                     lambda s: s.update(state_codecs=dict(state=dict(length=6))),
                     lambda s: s.update(output_dimensions=dict(nbatch=1)),
                     lambda s: s.update(synthetic_status=True)]
        for mutate in mutations:
            metadata = copy.deepcopy(self.metadata)
            mutate(metadata['summaries']['specs']['covariance'])
            with self.assertRaises(ValueError):
                self.emit(metadata=metadata)
        for field, value in [('defaults', dict(n=True)), ('defaults', dict(n=1.5)),
                             ('defaults', dict(alpha=1.)), ('method', 'missing'),
                             ('outputs', dict(value=['k', 'missing']))]:
            options = copy.deepcopy(self.options)
            options['methods']['covariance'][field] = value
            with self.assertRaises(ValueError):
                self.emit(options)

    def test_independent_numpy_event_packing_and_original_aliases(self):
        source = self.emit().replace('from ._runtime import ArrayResult',
                                    'from collections import namedtuple\nArrayResult = namedtuple("ArrayResult", "status outputs")')
        script = r'''
import numpy as np
from types import SimpleNamespace
scope = {}
exec(SOURCE, scope)
class Bridge:
    def covariance(self, alpha, n):
        assert alpha.shape == (2, 6) and alpha.flags.f_contiguous
        np.testing.assert_equal(alpha, [[1, 3, 1, 3, 1, 3], [2, 4, 2, 4, 2, 4]])
        np.testing.assert_equal(n, [2, 2, 3, 3, 5, 5])
        result = np.empty((2, 2, 6), order='F')
        for j in range(6):
            result[:, :, j] = np.outer(alpha[:, j], alpha[:, j])*n[j]
        return SimpleNamespace(status=0, outputs=dict(value=result))
api = scope['SummaryMethods']()
api._bridge = Bridge()
alpha = np.array([[[1., 2.]], [[3., 4.]]])
out = np.empty((2, 3, 2, 2), order='C')
result = api.covariance(alpha=alpha, n=[2, 3, 5], out=dict(value=out))
assert result.outputs['value'] is out
for i in range(2):
    for j in range(3):
        np.testing.assert_equal(out[i, j], np.outer(alpha[i, 0], alpha[i, 0])*[2, 3, 5][j])
alias = np.empty((2, 3, 2, 2))
original = alias[:, 0:1, 0, :]
original[...] = alpha
try:
    api.covariance(alpha=original, n=[2, 3, 5], out=dict(value=alias))
except ValueError:
    pass
else:
    raise AssertionError('original input alias was hidden by conversion')
'''
        result = subprocess.run(['python', '-c', 'SOURCE='+repr(source)+'\n'+script],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
