# SPDX-License-Identifier: MIT
"""Grouped-reduction protocol validation and independent named-array runtime fixture."""
import copy
import subprocess
import unittest

from test_generator import HERE
import generate_censored_reductions
import generate_python


class CensoredReductionTests(unittest.TestCase):
    def setUp(self):
        shapes = dict(uncensored=['nu'], left=['nl'], right=['nr'], lower=['ni'], upper=['ni'],
            dims_u=['ndim'], dims_l=['ndim'], dims_r=['ndim'], dims_i=['ndim'],
            values=['nout'], out_shape=['ndim'])
        dimensions = ['nu', 'nl', 'nr', 'ni', 'ndim', 'nout']
        metadata = {}
        for arg in [*shapes, 'axis', 'keepdims', 'rank_out', 'weight', 'bias']:
            category = 'integer' if arg.startswith('dims_') or arg in (
                'out_shape', 'rank_out', 'status', 'axis', 'keepdims') else 'real'
            metadata[arg] = dict(category=category, rank=int(arg in shapes),
                intent='out' if arg in ('values', 'out_shape', 'rank_out', 'status') else 'in')
        definitions = {dim: dict(argument=arg, axis=None) for dim, arg in zip(dimensions,
            ['uncensored', 'left', 'right', 'lower', 'dims_u', 'values'])}
        spec = dict(status='status', shapes=shapes, dimensions=dimensions, minimums={d: 0 for d in dimensions},
            output_dimensions=dict(nout=1), outputs=['values', 'out_shape', 'rank_out'],
            inputs=[arg for arg, info in metadata.items() if info['intent']=='in'],
            metadata=metadata, definitions=definitions)
        self.metadata = dict(tensors=dict(specs=dict(weighted=spec), reductions={},
            defaults=dict(weighted=dict(axis=0, keepdims=0, bias=0.))))
        self.options = dict(group='tensors', methods=dict(
            weighted_nd=dict(method='weighted', parameters=dict(factor='weight', offset='bias'))))

    def emit(self, options=None, metadata=None):
        return generate_censored_reductions.prepare(self.options if options is None else options,
            self.metadata if metadata is None else metadata, generate_python.py_name)

    def test_signature_aliases_defaults_and_opt_in(self):
        source = self.emit()
        self.assertEqual(source, self.emit())
        self.assertIn('def weighted_nd(self, uncensored=None, *, factor, offset=0.0, left=None, right=None, interval=None, axis=None, keepdims=False, out=None):', source)
        self.assertIn("{'weight': factor, 'bias': offset}", source)
        compile(source, 'censored reductions', 'exec')
        self.assertEqual(generate_censored_reductions.prepare(None, {}, generate_python.py_name), '')

    def test_invalid_policy_and_declarations(self):
        for bad in ([], {}, dict(group='missing', methods={}), dict(self.options, typo=True)):
            with self.subTest(policy=bad), self.assertRaises(ValueError):
                self.emit(bad)
        for entry in (dict(method='missing', parameters={}), dict(method='weighted', parameters=[]),
                      dict(method='weighted', parameters=dict(factor='bias', offset='bias')),
                      dict(method='weighted', parameters=dict(axis='weight', offset='bias')),
                      dict(method='weighted', parameters={'True': 'weight', 'offset': 'bias'})):
            with self.subTest(entry=entry), self.assertRaises(ValueError):
                self.emit(dict(group='tensors', methods=dict(weighted_nd=entry)))
        mutations = [lambda s: s['shapes'].update(upper=['nu']),
                     lambda s: s['minimums'].update(ni=1),
                     lambda s: s['output_dimensions'].update(nout=0),
                     lambda s: s['metadata']['lower'].update(category='integer'),
                     lambda s: s['metadata']['weight'].update(rank=1),
                     lambda s: s['metadata'].pop('axis'),
                     lambda s: s['inputs'].remove('dims_i'),
                     lambda s: s['definitions']['ni'].update(argument='upper'),
                     lambda s: s.update(optional_arrays=dict(left='has_left'))]
        for mutate in mutations:
            metadata = copy.deepcopy(self.metadata)
            mutate(metadata['tensors']['specs']['weighted'])
            with self.assertRaises(ValueError):
                self.emit(metadata=metadata)
        changed = copy.deepcopy(self.metadata)
        changed['tensors']['defaults']['weighted']['keepdims'] = 1
        with self.assertRaises(ValueError):
            self.emit(metadata=changed)

    def test_independent_numpy_group_reduction_and_buffers(self):
        source = self.emit().replace('from ._runtime import ArrayResult',
                                    'from types import SimpleNamespace as ArrayResult')
        # SimpleNamespace uses keywords; use an explicit two-field value class instead.
        source = source.replace('return ArrayResult(result.status, shaped)',
                                'return ArrayResult(status=result.status, outputs=shaped)')
        script = r'''
import numpy as np
from types import SimpleNamespace
scope = {}
exec(SOURCE, scope)
class Independent:
    def weighted(self, **kw):
        axis = None if kw['axis']==0 else kw['axis']-1
        total = 0.
        groups = ['uncensored', 'left', 'right', 'lower', 'upper']
        dims = ['dims_u', 'dims_l', 'dims_r', 'dims_i', 'dims_i']
        for arg, dim in zip(groups, dims):
            data = kw[arg].reshape(tuple(kw[dim]), order='F')
            total = total+np.sum(data, axis=axis, keepdims=bool(kw['keepdims']))
        for i, arg in enumerate(groups):
            for other in groups[i+1:]:
                assert not np.may_share_memory(kw[arg], kw[other])
        total = kw['weight']*total+kw['bias']
        if kw['out'] is not None:
            kw['out']['values'][:] = total.ravel(order='F')
        return SimpleNamespace(status=0, outputs=dict(values=total.ravel(order='F'),
            rank_out=total.ndim, out_shape=np.array([*total.shape, *([0]*(len(kw['dims_u'])-total.ndim))])))
owner = scope['CensoredNDMethods']()
owner._censored_nd = Independent()
u = np.arange(6.).reshape(2,3)
l = np.array([[1.],[2.]])
r = np.arange(8.).reshape(2,4)
interval = np.arange(8.).reshape(2,2,2)
expected = 2*(u.sum(1)+l.sum(1)+r.sum(1)+interval.sum((1,2)))+3
out = np.empty(2)
result = owner.weighted_nd(u, factor=2., offset=3., left=l, right=r, interval=interval, axis=-1, out=out)
assert result.outputs['values'] is out
np.testing.assert_equal(out, expected)
np.testing.assert_equal(owner.weighted_nd(left=l, factor=1., axis=1).outputs['values'], l.sum(1))
np.testing.assert_equal(owner.weighted_nd(u, factor=1.).outputs['values'], u.sum())
empty = np.empty((0, np.iinfo(np.intc).max))
assert owner.weighted_nd(empty, factor=1., left=empty, axis=1).outputs['values'].shape == (0,)
for bad in [dict(left=np.ones((3,1)),axis=1),dict(interval=np.ones((2,2,3))),
            dict(axis=True),dict(keepdims=1),dict(out=u[0],axis=0)]:
    try: owner.weighted_nd(u, factor=1., **bad)
    except (ValueError,TypeError): pass
    else: raise AssertionError('invalid group contract accepted')
'''
        result = subprocess.run(['python', '-c', 'SOURCE='+repr(source)+'\n'+script],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
