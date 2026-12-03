# SPDX-License-Identifier: MIT
"""All-family high-level ND aliases, typed dispatch and original-buffer contracts."""
import ctypes as C
import inspect
import os
from pathlib import Path
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np

import test_core_probability_special as core
import test_continuous_likelihood_nd as continuous
import test_discrete_likelihood_nd as discrete
import test_likelihood_continuous as old_continuous
import test_likelihood_discrete as old_discrete
from test_fitting import FIXTURES as CONTINUOUS
from test_fitting_discrete import FIXTURES as DISCRETE
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.likelihood import Likelihoods


class LikelihoodFacadeNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)
        cls.interfaces = []
        for path, meta, _ in cls.builds:
            nd = _generated.Likelihood_nd(C.CDLL(str(path)))
            baseline = os.environ.get('SCIFORT_SPECIAL_BASELINE')
            old_path = Path(baseline).resolve()/'scifort.dll' if baseline else path
            bridge = _generated.Likelihood_bridge(C.CDLL(str(old_path)))
            api = types.SimpleNamespace(likelihood_bridge=bridge, likelihood_nd=nd)
            api.likelihood = Likelihoods(api)
            cls.interfaces.append((path, meta, nd, bridge, old_path, api))

    def test_all_260_methods_aliases_axes_and_typed_agreement(self):
        self.assertEqual(len(Likelihoods._facade_specs), 260)
        for _, _, nd, _, _, api in self.interfaces:
            for fixtures, integer in ((CONTINUOUS, False), (DISCRETE, False), (DISCRETE, True)):
                for family, fixture in fixtures.items():
                    if fixtures is CONTINUOUS:
                        values, obs = fixture['params'], [.2, .4, .7]
                        native_kw = old_continuous.parameters(family, values)
                        kw = old_continuous.parameters(family, values, python=True)
                    else:
                        values, obs, _ = fixture
                        native_kw = old_discrete.parameters(family, values, integer)
                        kw = old_discrete.parameters(family, values, integer, python=True)
                    data = np.resize(obs, 12).reshape(2, 3, 2).astype(np.int64 if integer else float)
                    for method in ('loglikelihood', 'nnlf'):
                        name = family+'_'+method
                        fn = getattr(api.likelihood, name+'_nd')
                        # Model parameters retain the old facade's keyword-only names/defaults.
                        before = inspect.signature(getattr(api.likelihood, name)).parameters
                        after = inspect.signature(fn).parameters
                        for arg, info in before.items():
                            self.assertEqual(info, after[arg])
                        typed = getattr(nd, name+('_int' if integer else '')+'_nd')
                        for axis in (None, 0, 1, -1):
                            for keep in (False, True):
                                actual = fn(data, axis=axis, keepdims=keep, **kw)
                                expected = typed(data, axis=axis, keepdims=keep, **native_kw)
                                self.assertEqual(actual.status, 0)
                                for key in expected.outputs:
                                    np.testing.assert_equal(actual.outputs[key], expected.outputs[key])

    def test_independent_all_family_references_and_native_slices(self):
        continuous.ContinuousLikelihoodNDTests.test_all_families_scipy_references_and_native_agreement(self)
        discrete.DiscreteLikelihoodNDTests.test_all_families_typed_references_axes_and_native_values(self)

    def test_dispatch_keeps_noninteger_parameters_and_original_arrays(self):
        for _, _, nd, _, _, api in self.interfaces:
            owner = api.likelihood
            for family, (p, obs, _) in DISCRETE.items():
                for integer_params in (False, True):
                    kw = old_discrete.parameters(family, p, integer_params, python=True)
                    data = np.resize(obs, 6).reshape(2, 3).astype(np.int64)
                    expect_int = integer_params or family not in old_discrete.INT_ARGS
                    name = family+'_nnlf'+('_int' if expect_int else '')+'_nd'
                    with patch.object(nd, name, wraps=getattr(nd, name)) as spy:
                        owner_fn = getattr(owner, family+'_nnlf_nd')
                        owner_fn(data, **kw)
                        self.assertEqual(spy.call_count, 1)
                        self.assertIs(spy.call_args.args[0], data)
            data = np.array([[0, 1], [2, 3]])
            result = owner.negative_binomial_nnlf_nd(data, n=2.5, p=.4)
            expected = nd.negative_binomial_nnlf_int_nd(data, n=2.5, p=.4)
            np.testing.assert_equal(result.outputs['values'], expected.outputs['values'])
            self.assertTrue(np.isnan(owner.binomial_nnlf_nd(data, n=5.5, p=.4).outputs['values']))
            for bad in ([[0, 2**63]], [[np.int64(-1), np.uint64(2**64-1)]],
                        [np.array([-1], dtype='i8'), np.array([2**64-1], dtype='u8')],
                        [[0., 2**40]], np.array([[2**31]], dtype=np.int64),
                        np.array([[2**64-1]], dtype=np.uint64)):
                for n in (5, 5.):
                    with self.assertRaises(ValueError):
                        owner.binomial_nnlf_nd(bad, n=n, p=.4)
            for boundary in (np.iinfo(np.intc).min, np.iinfo(np.intc).max):
                self.assertTrue(np.isinf(owner.bernoulli_nnlf_nd([[boundary]], p=.4).outputs['values']))
            # Continuous observations do not have the discrete C-int restriction.
            self.assertEqual(owner.normal_nnlf_nd([[2**40]]).status, 0)

    def test_layouts_out_buffers_empty_and_numerical_results(self):
        for _, _, nd, _, _, api in self.interfaces:
            owner = api.likelihood
            base = np.arange(24.).reshape(2, 3, 4)/10
            for data in (base, base[::-1], np.asfortranarray(base), base.astype('>f8')):
                out = np.empty((2, 1, 4), order='F')
                result = owner.normal_nnlf_nd(data, axis=1, keepdims=True, out=out)
                self.assertIs(result.outputs['values'], out)
                np.testing.assert_equal(out, nd.normal_nnlf_nd(data, axis=1, keepdims=True).outputs['values'])
            for method in ('normal_nnlf_nd', 'binomial_nnlf_nd', 'poisson_binom_nnlf_nd'):
                kw = {} if method.startswith('normal') else dict(n=5, p=.4) if method.startswith('binomial') else dict(p=[.2, .4])
                for shape in ((0,), (0, 3), (2, 0, 3)):
                    for axis in (None, *range(len(shape))):
                        data = np.empty(shape)
                        result = getattr(owner, method)(data, axis=axis, loc=np.nan, **kw)
                        expected = np.sum(data, axis=axis)
                        self.assertEqual(result.outputs['values'].shape, expected.shape)
                        np.testing.assert_equal(result.outputs['values'], 0.)
                        np.testing.assert_equal(np.signbit(result.outputs['values']), True)
            data = np.array([[0., 1.], [1., 0.]])
            for method, kw in (('normal_nnlf_nd', {}), ('poisson_binom_nnlf_nd', dict(p=[.2, .4]))):
                with self.assertRaises(ValueError):
                    getattr(owner, method)(data, axis=0, out=data[0], **kw)
            probabilities = np.array([.2, .4])
            with self.assertRaises(TypeError):
                owner.poisson_binom_nnlf_nd(data, probabilities, axis=0)  # keyword-only model args
            with self.assertRaises(ValueError):
                owner.poisson_binom_nnlf_nd(data, p=probabilities, axis=0, out=probabilities)
            np.testing.assert_equal(owner.poisson_binom_nnlf_nd(data, p=data[0], axis=0).outputs['values'],
                nd.poisson_binom_nnlf_nd(data, p=data[0].copy(), axis=0).outputs['values'])
            for bad in (True, '0', (0, 1), 3):
                with self.assertRaises((TypeError, ValueError)):
                    owner.normal_nnlf_nd(data, axis=bad)
            for bad in ([True], [1j], ['a'], np.array([object()], dtype=object), 1.):
                with self.assertRaises((TypeError, ValueError)):
                    owner.normal_nnlf_nd(bad)
            for x in (np.nan, np.inf, -np.inf):
                np.testing.assert_equal(owner.normal_nnlf_nd([[x]]).outputs['values'],
                    nd.normal_nnlf_nd([[x]]).outputs['values'])

    def test_public_registration_and_unchanged_vector_facade(self):
        with patch.object(Library, '__init__', lambda self, *args, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
            self.assertIs(api.likelihood._nd, api.likelihood_nd)
            self.assertTrue(callable(api.likelihood.normal_nnlf_nd))
        for _, _, _, _, _, api in self.interfaces:
            self.assertIsInstance(api.likelihood.normal_nnlf([.2, .4]), float)
            self.assertIsInstance(api.likelihood.binomial_nnlf([0, 1], n=5, p=.4), float)
            for family, (p, observations, _) in DISCRETE.items():
                kw = old_discrete.parameters(family, p, True, python=True)
                for method in ('loglikelihood', 'nnlf'):
                    name = family+'_'+method
                    expected = getattr(api.likelihood, name)(observations, **kw)
                    result = getattr(api.likelihood, name+'_nd')(observations, **kw)
                    np.testing.assert_equal(result.outputs['values'], expected)


if __name__ == '__main__':
    unittest.main()
