# SPDX-License-Identifier: MIT
"""Reviewed fit protocol validation without NumPy or a Fortran compiler."""
import copy
import unittest

from test_generator import HERE
import generate_fit_batches
import generate_python


def specification(integer=False, censored=False):
    samples = dict(uncensored='nu', left='nl', right='nr', interval_lower='ni',
                   interval_upper='ni') if censored else dict(data='n')
    shapes = {key: [dim, 'nbatch'] for key, dim in samples.items()}
    shapes.update(lower=['np'], upper=['np'], guess=['np', 'nbatch'], params=['np', 'nbatch'])
    outputs = ['nllf', 'iterations', 'evaluations', 'fit_status', 'success', 'adapter_status']
    shapes.update({key: ['nbatch'] for key in outputs})
    dims = list(dict.fromkeys(samples.values()))+['np', 'nbatch']
    definitions = {dim: dict(argument=key, axis=1) for key, dim in samples.items()
                   if key != 'interval_upper'}
    definitions.update(np=dict(argument='lower', axis=None),
                       nbatch=dict(argument=next(iter(samples)), axis=2))
    metadata = {key: dict(category='integer' if key in outputs[1:]+['has_guess', 'max_iter']
                         or integer and key == 'data' else 'real',
                         rank=len(shapes.get(key, [])),
                         intent='out' if key in ['params', *outputs] else 'in')
                for key in [*shapes, 'has_guess', 'max_iter', 'tolerance']}
    return dict(shapes=shapes, dimensions=dims, definitions=definitions, status='status',
                minimums={dim: int(dim == 'np') for dim in dims}, outputs=['params', *outputs],
                inputs=[key for key, info in metadata.items() if info['intent'] == 'in'],
                metadata=metadata)


class FitBatchGeneratorTests(unittest.TestCase):
    def setUp(self):
        self.options = dict(group='fits', methods=dict(
            norm_batch=dict(method='norm', parameter_count=2, censored=False),
            count_batch=dict(method='count', integer_method='count_int', parameter_count=2, censored=False),
            norm_censored_batch=dict(method='norm_censored', parameter_count=2, censored=True)))
        self.metadata = dict(fits=dict(reductions={}, specs=dict(norm=specification(),
            count=specification(), count_int=specification(True), norm_censored=specification(censored=True)),
            defaults={name: dict(has_guess=0, max_iter=1000, tolerance=1e-8)
                      for name in ('norm', 'count', 'count_int', 'norm_censored')}))

    def emit(self, options=None, metadata=None):
        return generate_fit_batches.prepare(self.options if options is None else options,
            self.metadata if metadata is None else metadata, generate_python.py_name)

    def test_signatures_and_repeatability(self):
        source = self.emit()
        self.assertEqual(source, self.emit())
        compile(source, 'batch fits', 'exec')
        self.assertIn('def norm_batch(self, data, *, lower, upper, guess=None, max_iter=1000', source)
        self.assertIn('def norm_censored_batch(self, uncensored=None, *', source)
        self.assertIn('class BatchFitResult:', source)

    def test_reject_incompatible_protocols(self):
        for bad in ({}, [], dict(group='missing', methods={}), dict(self.options, extra=1)):
            with self.assertRaises(ValueError):
                self.emit(bad)
        mutations = [lambda s: s['shapes'].update(guess=['np']),
                     lambda s: s['minimums'].update(n=1),
                     lambda s: s['definitions']['nbatch'].update(axis=1),
                     lambda s: s['metadata']['success'].update(category='real'),
                     lambda s: s['inputs'].remove('tolerance'),
                     lambda s: s.update(optional_arrays=dict(data='has_data')),
                     lambda s: s.update(status=None)]
        for mutate in mutations:
            metadata = copy.deepcopy(self.metadata)
            mutate(metadata['fits']['specs']['norm'])
            with self.assertRaises(ValueError):
                self.emit(metadata=metadata)

    def test_integer_partner_and_policy_guards(self):
        for bad in (dict(method='missing', parameter_count=2, censored=False),
                    dict(method='norm', parameter_count=0, censored=False),
                    dict(method='norm', parameter_count=True, censored=False),
                    dict(method='norm_censored', integer_method='count_int', parameter_count=2, censored=True)):
            with self.assertRaises(ValueError):
                self.emit(dict(group='fits', methods=dict(example=bad)))
        metadata = copy.deepcopy(self.metadata)
        metadata['fits']['defaults']['count_int']['max_iter'] = 2
        with self.assertRaises(ValueError):
            self.emit(metadata=metadata)
        metadata = copy.deepcopy(self.metadata)
        metadata['fits']['specs']['count_int']['metadata']['data']['category'] = 'real'
        with self.assertRaises(ValueError):
            self.emit(metadata=metadata)


if __name__ == '__main__':
    unittest.main()
