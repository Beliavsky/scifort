# SPDX-License-Identifier: MIT
"""Independent references, native transport and explicit streams for distribution batches."""
import ctypes as C
from fractions import Fraction
import importlib.util
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import stats
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library, StateBuffer
from scifort.random import RandomState
from scifort.distribution_batch import PoissonBinomialBatch, NormalInverseGammaBatch

ROOT = helpers.ROOT
PROBABILITY = ('pmf', 'logpmf', 'cdf', 'sf', 'logcdf', 'logsf', 'ppf', 'isf')


def exact_mass(p):
    """Enumerate Bernoulli outcomes with rational arithmetic; no native recurrence."""
    p = [Fraction(float(value)) for value in p]
    values = [Fraction(0)]*(len(p)+1)
    for outcome in itertools.product((0, 1), repeat=len(p)):
        values[sum(outcome)] += math.prod(prob if bit else 1-prob for prob, bit in zip(p, outcome))
    return values


class DistributionBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds, cls.handles = [], []
        base = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            if os.name != 'nt':
                raise ValueError('focused baseline mode is Windows-only')
            baseline = Path(base).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('distribution-batch-checked' if checked else 'distribution-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'distribution_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                 ROOT/'src/c_api/distribution_batch_bridge.f90',
                 ROOT/'src/c_api/generated/distribution_batch_generated.f90',
                 baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            library = C.CDLL(str(path))
            owner = types.SimpleNamespace(_library=C.CDLL(str(baseline/'scifort.dll')))
            if hasattr(_generated, 'Distribution_batch'):
                group = _generated.Distribution_batch
            else:
                spec = importlib.util.spec_from_file_location('scifort._focused_distribution',
                                                              ROOT/'build/distribution-python/_generated.py')
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                group = module.Distribution_batch
            owner.distribution_batch = group(library)
            owner.poisson_binom_batch = PoissonBinomialBatch(owner)
            owner.normal_inverse_gamma_batch = NormalInverseGammaBatch(owner)
            owner.poisson_binom = _generated.Poisson_binom(owner._library)
            owner.normal_inverse_gamma = _generated.Normal_inverse_gamma(owner._library)
            cls.builds = [(owner, dict(meta, flags=flags, folder=str(folder), baseline=str(baseline),
                                      baseline_library=str(baseline/'scifort.dll'), path=str(path)))]
        else:
            for checked in (True, False):
                path, meta = helpers.build(checked=checked)
                cls.builds.append((Scifort(path, dll_directories=meta['dll_directories']),
                                   dict(meta, folder=str(path.parent), path=str(path), baseline=str(path.parent),
                                        baseline_library=str(path))))

    def streams(self, api):
        reference = RandomState(api, 12345)
        return StateBuffer(api.distribution_batch._library, reference.state), reference

    def test_probability_broadcast_independent_enumeration_and_native(self):
        parameters = np.array([[[.2, .5, .8]], [[0., 1., .4]]])
        loc = np.array([[.25], [-.5]])
        for api, _ in self.builds:
            for method in PROBABILITY:
                quantile = method in ('ppf', 'isf')
                # Interior probabilities avoid exact CDF jumps; native jump decisions
                # are compared separately without imposing a new rounding guarantee.
                observations = np.array([[0., .1, .37, .9, 1.]]) if quantile else np.arange(5.)[None]+loc
                result = getattr(api.poisson_binom_batch, method)(observations, parameters, loc)
                self.assertEqual(result.outputs['value'].shape, (2, 5))
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                for i, j in np.ndindex((2, 5)):
                    p = parameters[i, 0].copy()
                    table = exact_mass(p)
                    q = observations[0, j] if quantile else observations[i, j]
                    native = getattr(api.poisson_binom, method)(q, p, loc[i, 0])
                    self.assertEqual(result.outputs['value'][i, j], native)
                    if quantile:
                        if q in (0., 1.):
                            expected = -1 if (q == 0.) == (method == 'ppf') else 3
                        elif method == 'ppf':
                            expected = next(k for k in range(4) if sum(table[:k+1]) >= Fraction(float(q)))
                        else:
                            expected = next(k for k in range(4) if sum(table[k+1:]) <= Fraction(float(q)))
                        expected += loc[i, 0]
                    else:
                        mass = float(table[j]) if j <= 3 else 0.
                        lower = float(sum(table[:j+1]))
                        upper = float(sum(table[j+1:]))
                        expected = mass if method in ('pmf', 'logpmf') else lower if method in ('cdf', 'logcdf') else upper
                        if method.startswith('log'):
                            expected = math.log(expected) if expected > 0 else -np.inf
                    np.testing.assert_allclose(result.outputs['value'][i, j], expected, rtol=3e-14, atol=2e-15)

    def test_probability_endpoints_invalid_slices_and_small_log_tails(self):
        for api, _ in self.builds:
            family = api.poisson_binom_batch
            for method in PROBABILITY:
                observations = [.2, .5, .8] if method in ('ppf', 'isf') else [-np.inf, .5, np.inf]
                result = getattr(family, method)(observations, [[.2, .8], [np.nan, .5], [.1, .9]])
                self.assertEqual(result.status, 0)
                np.testing.assert_array_equal(result.outputs['point_status'], [0, 1, 0])
                self.assertTrue(np.isnan(result.outputs['value'][1]))
            for method in ('ppf', 'isf'):
                result = getattr(family, method)([-.1, np.nan, 1.1], [.2, .8])
                np.testing.assert_array_equal(result.outputs['point_status'], 1)
            logmass = family.logpmf(3., [1e-200]*3)
            np.testing.assert_allclose(logmass.outputs['value'], 3*math.log(1e-200), rtol=2e-15)
            self.assertEqual(float(family.pmf(3., [1e-200]*3).outputs['value']), 0.)
            logtail = family.logsf(2., [1e-200]*3)
            np.testing.assert_allclose(logtail.outputs['value'], logmass.outputs['value'], rtol=2e-15)
            self.assertEqual(int(logtail.outputs['point_status']), 0)
            for k in (-np.inf, -1., 0., .5, 1., 2., np.inf):
                total = family.cdf(k, [.2, .8]).outputs['value']+family.sf(k, [.2, .8]).outputs['value']
                np.testing.assert_allclose(total, 1., atol=2e-15)

    def test_score_independent_rational_derivatives_and_endpoint_trials(self):
        for api, _ in self.builds:
            for p in ([.2, .5, .8], [0., 1., .4]):
                result = api.poisson_binom_batch.logpmf_derivative_p(np.arange(4.), p)
                table = exact_mass(p)
                for k in range(4):
                    native = api.poisson_binom.logpmf_derivative_p(float(k), p)
                    np.testing.assert_array_equal(result.outputs['dpvec'][k], native.outputs['dpvec'])
                    if not table[k]:
                        self.assertEqual(result.outputs['point_status'][k], 1)
                        self.assertTrue(np.isnan(result.outputs['dpvec'][k]).all())
                        continue
                    expected = []
                    for i in range(3):
                        reduced = exact_mass(p[:i]+p[i+1:])
                        derivative = (reduced[k-1] if k > 0 else 0)-(reduced[k] if k < 3 else 0)
                        expected.append(float(derivative/table[k]))
                    np.testing.assert_allclose(result.outputs['dpvec'][k], expected, rtol=3e-14, atol=2e-15)
                    np.testing.assert_allclose(result.outputs['logf'][k], math.log(float(table[k])), rtol=3e-14)
            invalid = api.poisson_binom_batch.logpmf_derivative_p([-1., .5, np.nan], [.2, .8])
            np.testing.assert_array_equal(invalid.outputs['point_status'], 1)
            self.assertEqual(invalid.outputs['logf'][0], -np.inf)

    def test_joint_densities_independent_product_and_native(self):
        x = np.array([[-1.], [.5]])
        s2 = np.array([[.5, 1., 2.]])
        mu = np.array([[0., .1, .2]])
        for api, _ in self.builds:
            for method in ('pdf', 'logpdf'):
                result = getattr(api.normal_inverse_gamma_batch, method)(x, s2, mu, 2., 3., 4.)
                logarithm = stats.norm.logpdf(x, mu, np.sqrt(s2/2.))+stats.invgamma.logpdf(s2, 3., scale=4.)
                expected = logarithm if method == 'logpdf' else np.exp(logarithm)
                np.testing.assert_allclose(result.outputs['value'], expected, rtol=3e-14, atol=1e-15)
                for i, j in np.ndindex((2, 3)):
                    native = getattr(api.normal_inverse_gamma, method)(x[i, 0], s2[0, j], mu[0, j], 2., 3., 4.)
                    self.assertEqual(result.outputs['value'][i, j], native)
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                invalid = getattr(api.normal_inverse_gamma_batch, method)([0., 0., 0.], 1., a=[2., -1., 3.])
                np.testing.assert_array_equal(invalid.outputs['point_status'], [0, 1, 0])
                endpoints = getattr(api.normal_inverse_gamma_batch, method)([np.nan, np.inf, 0.], [0., 1., np.inf])
                np.testing.assert_array_equal(endpoints.outputs['value'], -np.inf if method == 'logpdf' else 0.)
                np.testing.assert_array_equal(endpoints.outputs['point_status'], 0)

    def test_paired_sampling_exact_native_order_and_invalid_stream_consumption(self):
        for api, _ in self.builds:
            for a in (np.array([[2., 3., 4.]]), np.array([[2., -1., 4.]])):
                state, reference = self.streams(api)
                result = api.normal_inverse_gamma_batch.rvs(state, mu=[[0.], [1.]], lmbda=2., a=a, b=3.)
                for linear in range(6):
                    i, j = np.unravel_index(linear, (2, 3), order='F')
                    native = api.normal_inverse_gamma.rvs(reference, float(i), 2., a[0, j], 3.)
                    for name in ('x', 's2'):
                        np.testing.assert_equal(result.outputs[name][i, j], native.outputs[name])
                    self.assertEqual(result.outputs['point_status'][i, j], 1 if a[0, j] < 0 else 0)
                np.testing.assert_array_equal(state.state, reference.state)
            state, reference = self.streams(api)
            result = api.normal_inverse_gamma_batch.rvs(state, mu=2., lmbda=3., a=4., b=5., size=(2, 3))
            uniforms = reference.uniform(12).reshape(6, 2)
            variance = stats.invgamma.ppf(uniforms[:, 0], 4., scale=5.)
            points = stats.norm.ppf(uniforms[:, 1], 2., np.sqrt(variance/3.))
            np.testing.assert_allclose(result.outputs['s2'].ravel(order='F'), variance, rtol=3e-12)
            np.testing.assert_allclose(result.outputs['x'].ravel(order='F'), points, rtol=3e-12, atol=2e-14)
            np.testing.assert_array_equal(state.state, reference.state)

    def test_layouts_empty_batches_and_caller_outputs(self):
        for api, _ in self.builds:
            parameters = np.ones((4, 3), dtype='>f8')[::2]/2
            expected = api.poisson_binom_batch.logpmf_derivative_p([0., 1.], parameters)
            for order in ('C', 'F'):
                out = dict(logf=np.empty(2), dpvec=np.empty((2, 3), order=order), point_status=np.empty(2, dtype=np.intc))
                result = api.poisson_binom_batch.logpmf_derivative_p([0., 1.], parameters, out=out)
                for name, value in out.items():
                    self.assertIs(result.outputs[name], value)
                    np.testing.assert_array_equal(value, expected.outputs[name])
            for method in PROBABILITY:
                result = getattr(api.poisson_binom_batch, method)(np.empty((0, 2)), np.ones(3)/2)
                self.assertEqual(result.outputs['value'].shape, (0, 2))
            for method in ('pdf', 'logpdf'):
                result = getattr(api.normal_inverse_gamma_batch, method)(np.empty(0), 1.)
                self.assertEqual(result.outputs['value'].shape, (0,))
            state, _ = self.streams(api)
            snapshot = state.state
            empty = api.normal_inverse_gamma_batch.rvs(state, a=-1., size=(0, 3))
            self.assertEqual(empty.outputs['x'].shape, (0, 3))
            np.testing.assert_array_equal(state.state, snapshot)
            for size in (None, (), 4, (2, 3)):
                state, reference = self.streams(api)
                batch = () if size is None else (size,) if isinstance(size, int) else size
                out = dict(x=np.empty(batch), s2=np.empty(batch, order='F'), point_status=np.empty(batch, dtype=np.intc))
                result = api.normal_inverse_gamma_batch.rvs(state, size=size, out=out)
                for name, value in out.items():
                    self.assertIs(result.outputs[name], value)

    def test_shape_storage_type_and_rng_guards_preserve_callers(self):
        for api, _ in self.builds:
            for p in ([], 1., np.ones((0, np.iinfo(np.intc).max)), [1j], [True]):
                with self.assertRaises((ValueError, TypeError)):
                    api.poisson_binom_batch.pmf(0., p)
            p = np.array([[.2, .8], [.4, .6]])
            for out in (dict(value=p[:, 0]), dict(value=np.empty(2, dtype=np.float32)),
                        dict(value=np.empty(2, dtype='>f8')), dict(point_status=np.empty(2)), dict(unknown=np.empty(2))):
                with self.assertRaises((ValueError, TypeError)):
                    api.poisson_binom_batch.pmf([0., 1.], p, out=out)
            state, _ = self.streams(api)
            snapshot = state.state
            for size in (True, -1, 1.5, [2, 3], (2, True), (2**40,), (2**20, 2**20), (1,)*16):
                with self.assertRaises((ValueError, TypeError)):
                    api.normal_inverse_gamma_batch.rvs(state, size=size)
            with self.assertRaises(ValueError):
                api.normal_inverse_gamma_batch.rvs(state, mu=state._state.view(np.float64))
            with self.assertRaises(ValueError):
                api.normal_inverse_gamma_batch.rvs(state, size=6, out=dict(x=state._state.view(np.float64)))
            shared = np.empty(6)
            with self.assertRaises(ValueError):
                api.normal_inverse_gamma_batch.rvs(state, size=6, out=dict(x=shared, s2=shared))
            malformed = StateBuffer(state._library, [0]*6)
            with self.assertRaisesRegex(ValueError, 'status 4'):
                api.normal_inverse_gamma_batch.rvs(malformed, size=0)
            with self.assertRaises(TypeError):
                api.normal_inverse_gamma_batch.rvs(object())
            foreign = StateBuffer(object(), state.state)
            with self.assertRaises(TypeError):
                api.normal_inverse_gamma_batch.rvs(foreign)
            np.testing.assert_array_equal(state.state, snapshot)

    def test_native_and_c_abi_agreement_all_twelve_operations(self):
        for _, meta in self.builds:
            folder = Path(meta['folder']);exe = folder/'native_distribution_batch.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_distribution_batch.f90', meta['path'], meta['baseline_library'], '-o', exe])
            run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_c_and_cpp_clients_empty_and_guarded_calls(self):
        for api, meta in self.builds:
            folder = Path(meta['folder'])
            lines = ['#include "scifort_generated_distribution_batch.h"', '#include <stdint.h>', '#include <string.h>',
                     'int main(void) {', 'double real_buffer[512]={0}; int point=777, status=-1;',
                     'int64_t state[6]={12345,12345,12345,12345,12345,12345}, saved[6];',
                     'memcpy(saved,state,sizeof(state));']
            for name, spec in api.distribution_batch._specs.items():
                args = [('state' if arg == 'state' else '&point' if arg == 'point_status' else '&status' if arg == 'status'
                         else 'real_buffer+'+str(16*i)) for i, arg in enumerate(spec['arguments'])]
                dims = ['3' if d == 'n' else '0' for d in spec['dimensions']]
                call = lambda ds: spec['symbol']+'('+','.join([*ds, *args])+');'
                lines += [call(dims), 'if(status || point!=777 || memcmp(state,saved,sizeof(state))) return 1;']
                if 'n' in spec['dimensions']:
                    lines += [call(['2147483647', '0']), 'if(status!=1 || point!=777) return 2;']
                invalid = list(dims); invalid[-1] = '-1'
                lines += [call(invalid), 'if(status!=1 || point!=777) return 3;']
                if spec.get('state_codecs'):
                    lines += ['memset(state,0,sizeof(state));', call(dims),
                              'if(status!=4 || point!=777) return 4;', 'memcpy(state,saved,sizeof(state));']
            lines += ['return 0;', '}']
            source = folder/'distribution_client.c';source.write_text('\n'.join(lines)+'\n', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_documentation_examples(self):
        path = ROOT/'docs/distribution_batch_c_api.md'
        for api, _ in self.builds:
            namespace = dict(api=types.SimpleNamespace(poisson_binom_batch=api.poisson_binom_batch,
                normal_inverse_gamma_batch=api.normal_inverse_gamma_batch, rng=lambda seed: self.streams(api)[0]))
            for source in re.findall(r'```python\n(.*?)```', path.read_text(encoding='utf-8'), re.S):
                exec(compile(source, '<distribution-example>', 'exec'), namespace)

    def test_generated_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.poisson_binom_batch._bridge, api.distribution_batch)
        self.assertIs(api.normal_inverse_gamma_batch._bridge, api.distribution_batch)
        self.assertEqual(len(api.distribution_batch._specs), 12)


if __name__ == '__main__':
    unittest.main()
