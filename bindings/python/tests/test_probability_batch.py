# SPDX-License-Identifier: MIT
"""Probability transports preserve native values, diagnostics and RNG advancement."""
import ctypes as C
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import special, stats
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import StateBuffer
from scifort._runtime import Library
from scifort.probability import Probabilities
from scifort.random import RandomState

ROOT = helpers.ROOT
METHODS = ('normal_cdf', 'normal_logcdf', 't_cdf', 'normal_box', 't_box')


class ProbabilityBatchTests(unittest.TestCase):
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
            folder = ROOT/'build'/('probability-batch-checked' if checked else 'probability-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'probability_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                 ROOT/'src/c_api/multivariate_probability_batch_bridge.f90',
                 ROOT/'src/c_api/generated/multivariate_probability_batch_generated.f90',
                 baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            library = C.CDLL(str(path))
            owner = types.SimpleNamespace(_library=C.CDLL(str(baseline/'scifort.dll')))
            if hasattr(_generated, 'Multivariate_probability_batch'):
                group = _generated.Multivariate_probability_batch
            else:
                spec = importlib.util.spec_from_file_location('scifort._focused_probability',
                                                              ROOT/'build/probability-python/_generated.py')
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                group = module.Multivariate_probability_batch
            owner.multivariate_probability_batch = group(library)
            owner.probability = Probabilities(owner)
            owner.multivariate_normal = _generated.Multivariate_normal(owner._library)
            owner.multivariate_t = _generated.Multivariate_t(owner._library)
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
        return StateBuffer(api.multivariate_probability_batch._library, reference.state), reference

    def test_cdf_broadcast_exact_scalar_calls_and_state(self):
        x = np.array([[[.2, .4]], [[1., 1.5]]])
        mean = np.array([[[0., 0.], [.1, .2], [.3, -.2]]])
        cov = np.array([[1., .3], [.3, 2.]])
        for api, _ in self.builds:
            for name in METHODS[:3]:
                state, reference = self.streams(api)
                parameters = dict(loc=mean, shape=cov, df=5.) if name == 't_cdf' else dict(mean=mean, cov=cov)
                result = getattr(api.probability, name)(state, x, **parameters, maxpts=2000)
                self.assertEqual(result.outputs['value'].shape, (2, 3))
                for linear in range(6):
                    i, j = np.unravel_index(linear, (2, 3), order='F')
                    if name == 't_cdf':
                        value = api.multivariate_t.cdf(reference, x[i, 0], mean[0, j].copy(), cov, 5., maxpts=2000)
                    else:
                        value = getattr(api.multivariate_normal, name[7:])(
                            reference, x[i, 0], mean[0, j].copy(), cov, maxpts=2000)
                    self.assertEqual(result.outputs['value'][i, j], value)
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                np.testing.assert_array_equal(state.state, reference.state)

    def test_independent_references_endpoints_and_normal_limit(self):
        for api, _ in self.builds:
            for name in METHODS[:3]:
                state, _ = self.streams(api)
                x = np.array([[-np.inf], [-40.], [-2.], [0.], [2.], [40.], [np.inf]])
                result = getattr(api.probability, name)(state, x, **(dict(df=5.) if name == 't_cdf' else {}))
                reference = stats.t.cdf(x[:, 0], 5.) if name == 't_cdf' else special.ndtr(x[:, 0])
                if name == 'normal_logcdf':
                    reference = special.log_ndtr(x[:, 0])
                np.testing.assert_allclose(result.outputs['value'], reference, rtol=2e-13, atol=2e-15)
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
            state, _ = self.streams(api)
            result = api.probability.normal_cdf(state, [0., 0.], cov=[[1., .5], [.5, 1.]],
                                                 maxpts=100000, abseps=1e-6)
            # Exact bivariate orthant identity: 1/4 + asin(rho)/(2*pi).
            self.assertAlmostEqual(float(result.outputs['value']), 1/3, delta=2e-4)
            state, _ = self.streams(api)
            normal = api.probability.normal_cdf(state, [[.2], [.5]])
            state, _ = self.streams(api)
            limit = api.probability.t_cdf(state, [[.2], [.5]], df=np.inf)
            np.testing.assert_array_equal(normal.outputs['value'], limit.outputs['value'])
            state, _ = self.streams(api)
            reversed_box = api.probability.normal_cdf(state, [-1.], lower_limit=[1.])
            np.testing.assert_allclose(reversed_box.outputs['value'], special.ndtr(-1.)-special.ndtr(1.))

    def test_box_diagnostics_and_invalid_middle_slices(self):
        for api, _ in self.builds:
            for name in METHODS[3:]:
                state, _ = self.streams(api)
                result = getattr(api.probability, name)(state, np.ones((3, 1, 1)),
                    np.array([[-1.], [-2.], [-3.]]), [[1.], [2.], [3.]],
                    **(dict(df=5.) if name == 't_box' else {}))
                distribution = stats.t(5.) if name == 't_box' else stats.norm()
                reference = distribution.cdf([1., 2., 3.])-distribution.cdf([-1., -2., -3.])
                np.testing.assert_allclose(result.outputs['value'], reference, rtol=2e-13)
                np.testing.assert_array_equal(result.outputs['point_status'], 0)
                np.testing.assert_array_equal(result.outputs['n_samples'], 0)
                self.assertTrue(np.all(result.outputs['estimated_error'] > 0))
            for name in METHODS:
                state, _ = self.streams(api)
                if name.endswith('box'):
                    cov = np.ones((3, 1, 1)); cov[1] = -1.
                    args = (cov, [-1.], [1.])
                else:
                    args = (np.array([[0.], [np.nan], [1.]]),)
                result = getattr(api.probability, name)(state, *args)
                codes = result.outputs['point_status']
                self.assertEqual(result.status, 0)
                self.assertEqual(codes[0], 0)
                self.assertNotEqual(codes[1], 0)
                self.assertEqual(codes[2], 0)
                self.assertTrue(np.isnan(result.outputs['value'][1]))
            for allow in (False, True):
                state, _ = self.streams(api)
                result = api.probability.normal_cdf(state, [0., 0.], cov=np.diag([1., 0.]), allow_singular=allow)
                self.assertEqual(int(result.outputs['point_status']), 0 if allow else 1)
            # Completion status is deliberately separate from meeting the error target.
            for name in METHODS[3:]:
                state, _ = self.streams(api)
                result = getattr(api.probability, name)(state, [[1., .3], [.3, 1.]],
                    [-1., -1.], [1., 1.], maxpts=1, abseps=1e-30)
                self.assertEqual(int(result.outputs['point_status']), 0)
                self.assertGreater(float(result.outputs['estimated_error']), 1e-30)

    def test_layout_empty_batches_and_output_buffers(self):
        for api, _ in self.builds:
            for name in METHODS:
                state, _ = self.streams(api)
                before = state.state
                if name.endswith('box'):
                    args = (np.empty((0, 2, 2)), [-1., -1.], [1., 1.])
                else:
                    args = (np.empty((0, 2)),)
                result = getattr(api.probability, name)(state, *args)
                self.assertEqual(result.outputs['value'].shape, (0,))
                np.testing.assert_array_equal(state.state, before)
            x = np.arange(24.).reshape(4, 3, 2)[::2].astype('>f8')
            state, _ = self.streams(api)
            expected = api.probability.normal_cdf(state, x)
            for order in ('C', 'F'):
                state, _ = self.streams(api)
                value = np.empty((2, 3), order=order)
                codes = np.empty((2, 3), dtype=np.intc, order=order)
                result = api.probability.normal_cdf(state, x, out=dict(value=value, point_status=codes))
                self.assertIs(result.outputs['value'], value)
                self.assertIs(result.outputs['point_status'], codes)
                np.testing.assert_array_equal(value, expected.outputs['value'])

    def test_python_guards_preserve_state_and_storage(self):
        for api, _ in self.builds:
            state, _ = self.streams(api)
            before = state.state
            output = np.full(2, 777.)
            for x, kwargs in (([], {}), (1., {}), ([1., 2.], dict(cov=np.eye(3))),
                              ([1.], dict(maxpts=True)), ([1.], dict(allow_singular=1)),
                              ([1.], dict(maxpts=2**40)), ([1j], {}),
                              (np.empty((0, 46341)), dict(cov=np.empty((0, 46341, 46341))))):
                with self.assertRaises((TypeError, ValueError)):
                    api.probability.normal_cdf(state, x, **kwargs)
            x = np.ones((2, 1))
            for out in (dict(value=x[:, 0]), dict(value=output.astype('>f8')),
                        dict(value=np.zeros(2, dtype=np.float32)), dict(value=np.zeros(3)),
                        dict(point_status=output), dict(unknown=output)):
                with self.assertRaises((TypeError, ValueError)):
                    api.probability.normal_cdf(state, x, out=out)
            with self.assertRaises(ValueError):
                api.probability.normal_cdf(state, np.ones((6, 1)), out=dict(value=state._state.view(np.float64)))
            readonly = np.empty(2); readonly.flags.writeable = False
            with self.assertRaises(ValueError):
                api.probability.normal_cdf(state, x, out=dict(value=readonly))
            malformed = StateBuffer(state._library, [0]*6)
            with self.assertRaisesRegex(ValueError, 'status 4'):
                api.probability.normal_cdf(malformed, np.empty((0, 1)))
            np.testing.assert_array_equal(state.state, before)
            np.testing.assert_array_equal(output, 777.)

    def test_native_agreement_shape_guard_and_rng(self):
        for _, meta in self.builds:
            folder = Path(meta['folder'])
            exe = folder/'native_probability_batch.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_multivariate_probability_batch.f90', meta['path'],
                 meta['baseline_library'], '-o', exe])
            run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_c_and_cpp_headers_guards_and_calls(self):
        for api, meta in self.builds:
            folder = Path(meta['folder'])
            lines = ['#include "scifort_generated_multivariate_probability_batch.h"',
                     '#include "scifort_rng.h"', '#include <string.h>', '#include <math.h>',
                     'int main(void) {', 'int64_t state[6], saved[6]; int status=-1;',
                     'double cov[3]={1,1,1}, low[3]={-1,-1,-1}, high[3]={1,1,1};',
                     'double mean[3]={0,0,0}, df[3]={5,5,5}, value[3], error[3];',
                     'int points[3], codes[3];', 'scifort_rng_seed_i64(12345,state,&status);',
                     'memcpy(saved,state,sizeof(state));', 'if(status) return 1;']
            for name, spec in api.multivariate_probability_batch._specs.items():
                values = dict(state='state', cov='cov', low='low', high='high', x='high', mean='mean',
                              df='df', value='value', estimated_error='error', n_samples='points',
                              point_status='codes', status='&status', maxpts='2000', abseps='1e-5',
                              releps='1e-5', allow_singular='0')
                args = [values[a] for a in spec['arguments']]
                call = lambda n, b: spec['symbol']+'('+','.join([str(n), str(b), *args])+');'
                lines += [call(1, 3), 'if(status || codes[0] || codes[1] || codes[2]) return 2;',
                          'if(!isfinite(value[0])) return 3;', 'value[0]=777; codes[0]=777;',
                          call(1, 0), 'if(status || value[0]!=777 || codes[0]!=777) return 4;',
                          call(46341, 0), 'if(status!=1 || value[0]!=777 || codes[0]!=777) return 5;',
                          call(0, 0), 'if(status!=1 || value[0]!=777) return 6;',
                          'memset(state,0,sizeof(state));', call(1, 0),
                          'if(status!=4 || value[0]!=777) return 7;',
                          'memcpy(state,saved,sizeof(state));']
            lines += ['return 0;', '}']
            source = folder/'probability_client.c'
            source.write_text('\n'.join(lines)+'\n', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_documentation_examples(self):
        text = (ROOT/'docs/multivariate_probability_batch_c_api.md').read_text(encoding='utf-8')
        for owner, _ in self.builds:
            api = types.SimpleNamespace(probability=owner.probability, rng=lambda seed: self.streams(owner)[0])
            namespace = dict(api=api)
            for source in re.findall(r'```python\n(.*?)```', text, re.S):
                exec(compile(source, '<probability-example>', 'exec'), namespace)

    def test_generated_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.probability._bridge, api.multivariate_probability_batch)
        self.assertEqual(set(api.probability._bridge._specs), set(METHODS))


if __name__ == '__main__':
    unittest.main()
