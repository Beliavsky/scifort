# SPDX-License-Identifier: MIT
"""Independent bounded fits: all families, packing, diagnostics and C clients."""
import ctypes as C
import json
import os
from pathlib import Path
import re
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np

import test_fitting as continuous
import test_fitting_discrete as discrete
from test_multivariate_t import run
from scifort import BatchFitResult, Scifort, _generated
from scifort.fitting import BoundedFits
from scifort._runtime import Library

ROOT = continuous.ROOT


class FitBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.interfaces = []
        cls.handles = []
        base = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            baseline = Path(base).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('fit-batch-checked' if checked else 'fit-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'fit_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                ROOT/'src/c_api/fit_batch_bridge.f90', ROOT/'src/c_api/generated/fit_batch_generated.f90',
                baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            builds = [(path, dict(meta, flags=flags, folder=str(folder),
                                 baseline_library=str(baseline/'scifort.dll')))]
        else:
            builds = []
            for checked in (True, False):
                path, meta = continuous.build(checked=checked)
                flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
                builds.append((path, dict(meta, flags=flags, folder=str(path.parent),
                                         baseline_library=str(path))))
        for path, meta in builds:
            raw = _generated.Fit_batch(C.CDLL(str(path)))
            old = _generated.Fit_bridge(C.CDLL(meta['baseline_library']))
            api = types.SimpleNamespace(fit_bridge=old, fit_batch=raw)
            cls.interfaces.append((path, meta, raw, BoundedFits(api)))

    def compare(self, actual, expected, column):
        np.testing.assert_equal(actual.params[column], expected.params)
        for name in ('nllf', 'iterations', 'evaluations', 'status', 'success'):
            np.testing.assert_equal(getattr(actual, name)[column], getattr(expected, name))
        self.assertEqual(actual.adapter_status[column], 0)

    def test_all_families_vector_agreement(self):
        self.assertEqual(len(BoundedFits._fit_batch_specs), 239)
        self.assertEqual(len(continuous.FIXTURES), 109)
        for _, _, _, fit in self.interfaces:
            for i, (family, fixture) in enumerate(continuous.FIXTURES.items()):
                if i % 20 == 0:
                    print(f' {i+1}/109 bounded families: {family}', flush=True)
                p = np.array(fixture['params'])
                data = np.array([[.2, .4, .7], [.3, .5, .8]])
                for censored in (False, True):
                    suffix = '_censored' if censored else ''
                    kw = dict(left=np.array([[.1], [.15]]), right=np.array([[.9], [.95]]),
                              interval=np.array([[[.3, .5]], [[.4, .6]]])) if censored else {}
                    result = getattr(fit, family+suffix+'_batch')(data, lower=p, upper=p, axis=1, **kw)
                    self.assertIsInstance(result, BatchFitResult)
                    for j in range(2):
                        ref = getattr(fit, family+suffix)(data[j], lower=p, upper=p,
                            **{k: v[j] for k, v in kw.items()})
                        self.compare(result, ref, j)
            for family, (p, observations, _) in discrete.FIXTURES.items():
                for dtype in (np.int64, np.float64):
                    data = np.array([observations, observations[::-1]], dtype=dtype)
                    result = getattr(fit, family+'_batch')(data, lower=p, upper=p, axis=1)
                    expected = discrete.reference(family, p, observations)
                    np.testing.assert_allclose(result.nllf, expected, rtol=3e-10, atol=3e-10)
                    for j in range(2):
                        self.compare(result, getattr(fit, family)(data[j], lower=p, upper=p), j)

    def test_optimizer_outcomes_and_failed_slice_continuation(self):
        for _, _, _, fit in self.interfaces:
            data = np.array([[0., 1., 2., 3.], [3., 4., 5., 6.]])
            guesses = np.array([[0., 2.], [4., 2.]])
            result = fit.normal_batch(data, lower=[-5., .1], upper=[10., 8.], guess=guesses, axis=1)
            for j in range(2):
                self.compare(result, fit.normal(data[j], lower=[-5., .1], upper=[10., 8.],
                    guess=guesses[j]), j)
            np.testing.assert_allclose(result.params[:, 0], [1.5, 4.5], atol=2e-5)
            np.testing.assert_allclose(result.params[:, 1], np.sqrt(1.25), atol=2e-5)
            bad = np.array([[0., 1.], [np.nan, 2.], [3., 4.]])
            result = fit.normal_batch(bad, lower=[0., 1.], upper=[0., 1.], axis=1)
            np.testing.assert_equal(result.adapter_status, [0, 2, 0])
            np.testing.assert_equal(result.success, [True, False, True])
            self.assertTrue(np.isnan(result.params[1]).all())
            for j in (0, 2):
                self.compare(result, fit.normal(bad[j], lower=[0., 1.], upper=[0., 1.]), j)
            invalid = fit.normal_batch(data, lower=[0., 2.], upper=[0., 1.], axis=1)
            self.assertTrue(np.all(invalid.status == 2))
            self.assertFalse(np.any(invalid.success))
            limited = fit.poisson_batch([[0, 1, 2], [3, 4, 5]], lower=[.01, 0.],
                upper=[20., 0.], guess=[19., 0.], max_iter=1, axis=1)
            np.testing.assert_equal(limited.status, 1)
            np.testing.assert_equal(limited.iterations, 1)

    def test_ranks_axes_layouts_and_empty_batches(self):
        for _, _, _, fit in self.interfaces:
            for rank in range(1, 16):
                for axis in range(rank):
                    shape = [1]*rank
                    shape[axis] = 3
                    data = np.arange(3.).reshape(shape)
                    result = fit.normal_batch(data, lower=[0., 1.], upper=[0., 1.], axis=axis-rank)
                    self.assertEqual(result.params.shape, tuple(shape[:axis]+shape[axis+1:])+(2,))
                    np.testing.assert_equal(result.nllf, fit.normal([0., 1., 2.],
                        lower=[0., 1.], upper=[0., 1.]).nllf)
            tensor = np.arange(24.).reshape(2, 3, 4)/10
            for axis in range(3):
                shape = tensor.shape[:axis]+tensor.shape[axis+1:]
                guesses = np.broadcast_to([0., 1.], shape+(2,)).copy()
                result = fit.normal_batch(tensor, lower=[0., 1.], upper=[0., 1.],
                    guess=guesses, axis=axis)
                for index in np.ndindex(shape):
                    selection = list(index)
                    selection.insert(axis, slice(None))
                    self.compare(result, fit.normal(tensor[tuple(selection)], lower=[0., 1.],
                        upper=[0., 1.], guess=guesses[index]), index)
            for data in (np.arange(12.).reshape(3, 4), np.asfortranarray(np.arange(12.).reshape(3, 4)),
                         np.arange(24.).reshape(3, 8)[:, ::2], np.arange(12.).reshape(3, 4).astype('>f8')):
                result = fit.normal_batch(data, lower=[0., 1.], upper=[0., 1.], axis=1)
                for j in range(3):
                    self.compare(result, fit.normal(data[j], lower=[0., 1.], upper=[0., 1.]), j)
                scalar = fit.normal_batch(data, lower=[0., 1.], upper=[0., 1.], axis=None)
                self.assertEqual(scalar.nllf.shape, ())
                self.compare(types.SimpleNamespace(**{k: np.expand_dims(getattr(scalar, k), 0)
                    for k in scalar.__dataclass_fields__}), fit.normal(data.ravel(order='F'),
                    lower=[0., 1.], upper=[0., 1.]), 0)
            empty = fit.normal_batch(np.empty((3, 0)), lower=[0., 1.], upper=[0., 1.])
            self.assertEqual(empty.params.shape, (0, 2))
            invalid = fit.normal_batch(np.empty((0, 3)), lower=[0., 1.], upper=[0., 1.])
            np.testing.assert_equal(invalid.adapter_status, 2)
            censored = fit.normal_censored_batch(left=[[.1, .2], [.3, .4]],
                interval=[[[.1, .3]], [[.2, .4]]], lower=[0., 1.], upper=[0., 1.], axis=1)
            for j in range(2):
                self.compare(censored, fit.normal_censored(left=[[.1, .2], [.3, .4]][j],
                    interval=[[[.1, .3]], [[.2, .4]]][j], lower=[0., 1.], upper=[0., 1.]), j)

    def test_python_guards(self):
        for _, _, _, fit in self.interfaces:
            for data in ([[2**63, 0.]], np.array([[2**32]], dtype=np.uint64)):
                with self.assertRaises(ValueError):
                    fit.poisson_batch(data, lower=[1., 0.], upper=[1., 0.])
            for kwargs in (dict(axis=True), dict(axis=2), dict(guess=[1.]), dict(lower=[0.]),
                           dict(upper=[[0., 1.]])):
                options = dict(lower=[0., 1.], upper=[0., 1.])
                options.update(kwargs)
                with self.assertRaises((TypeError, ValueError)):
                    fit.normal_batch([[.1, .2]], **options)
            with self.assertRaises(ValueError):
                fit.normal_censored_batch([[.1, .2]], left=[[.1], [.2]], lower=[0., 1.],
                    upper=[0., 1.], axis=1)

    def test_public_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIsInstance(api.fit_batch, _generated.Fit_batch)
        self.assertIs(api.fit._batch_bridge, api.fit_batch)
        self.assertEqual(len(api.fit._fit_batch_specs), 239)
        self.assertTrue(callable(api.fit.normal_batch))
        self.assertTrue(callable(api.fit.poisson_binom_batch))
        self.assertTrue(callable(api.fit.normal_censored_batch))

    def test_raw_guards_and_censored_failures(self):
        for _, _, raw, fit in self.interfaces:
            for rule in fit._fit_batch_specs.values():
                q = rule['parameter_count'] or 1
                names = [rule['method']]+([rule['integer_method']] if 'integer_method' in rule else [])
                for name in names:
                    sample = dict(uncensored=np.ones((1, 2)), left=np.empty((0, 2)),
                        right=np.empty((0, 2)), interval_lower=np.empty((0, 2)),
                        interval_upper=np.empty((0, 2))) if rule['censored'] else dict(
                            data=np.ones((1, 2), dtype=np.intc if name.endswith('_int') else float))
                    options = dict(lower=np.zeros(q), upper=np.ones(q), guess=np.zeros((q, 2)))
                    self.assertEqual(getattr(raw, name)(**sample, **options, has_guess=2).status, 2)
                    if rule['parameter_count'] is not None:
                        options = dict(lower=np.zeros(q+1), upper=np.ones(q+1), guess=np.zeros((q+1, 2)))
                        self.assertEqual(getattr(raw, name)(**sample, **options).status, 1)
            values = np.array([[.1, .3], [.2, .5], [.4, .7]])
            intervals = np.array([[[.1, .3]], [[.4, .2]], [[.5, .7]]])
            result = fit.normal_censored_batch(values, interval=intervals,
                lower=[0., 1.], upper=[0., 1.], axis=1)
            np.testing.assert_equal(result.adapter_status, [0, 2, 0])
            self.assertFalse(result.success[1])
            for j in (0, 2):
                self.compare(result, fit.normal_censored(values[j], interval=intervals[j],
                    lower=[0., 1.], upper=[0., 1.]), j)
            scalar = fit.normal_censored_batch(values, interval=intervals[[0, 2]],
                lower=[0., 1.], upper=[0., 1.], axis=None)
            expected = fit.normal_censored(values.ravel(order='F'), interval=intervals[[0, 2]].reshape(-1, 2),
                lower=[0., 1.], upper=[0., 1.])
            np.testing.assert_equal(scalar.nllf, expected.nllf)
            shared = np.array([0., 1.])
            shared.flags.writeable = False
            alias = fit.normal_batch(shared, lower=shared, upper=shared, guess=shared)
            self.assertTrue(alias.success)

    def test_native_and_c_cpp_clients(self):
        manifest = json.loads((ROOT/'bindings/cabi_config/fit_batch.json').read_text())
        policy = BoundedFits._fit_batch_specs
        counts = {rule[key]: rule['parameter_count'] or 1 for rule in policy.values()
                  for key in ('method', 'integer_method') if key in rule}
        calls = []
        for name, rule in manifest['subroutines'].items():
            censored = 'censored' in name
            method = name.removeprefix('fit_batch_')
            prefix = [0]*4 if censored else [0]
            dims = prefix+[counts[method], 0]
            samples = ['d']*5 if censored else ['i' if method.endswith('_int') else 'd']
            args = [*(str(v) for v in dims), *samples, 'd', 'd', 'd', '0', '100', '1e-8',
                    'd', 'd', 'i', 'i', 'i', 'i', 'i', '&status']
            calls += [f"  {rule['symbol']}({', '.join(args)});", '  if(status) return 1;']
            args[0] = '-1'
            calls += [f"  {rule['symbol']}({', '.join(args)});", '  if(status != 1) return 2;']
        # Empty buffers still require distinct valid addresses; give every argument
        # its own slot, including diagnostics, without allocating enormous matrices.
        source = ('#include "scifort_generated_fit_batch.h"\n'
                  '#include <math.h>\n#include <limits.h>\nint main(void) {\n')
        source += '  double storage[256] = {0}; int integers[256] = {0}; int status;\n'
        for call in calls:
            slot = iter(range(32))
            call = re.sub(r'\bd\b', lambda _: f'&storage[{next(slot)*8}]', call)
            call = re.sub(r'\bi\b', lambda _: f'&integers[{next(slot)*8}]', call)
            source += call+'\n'
        source += '''  {
    double data[6] = {0., 1., NAN, 2., 3., 4.};
    double lower[2] = {0., 1.}, upper[2] = {0., 1.}, guess[6] = {0.};
    double params[6], nllf[3];
    int iterations[3], evaluations[3], fit_status[3], success[3], adapter[3];
    scifort_normal_fit_batch_f64(2, 2, 3, data, lower, upper, guess, 0, 100, 1e-8,
        params, nllf, iterations, evaluations, fit_status, success, adapter, &status);
    if(status || adapter[0] || adapter[1] != 2 || adapter[2]) return 3;
    if(!isnan(params[2]) || !success[0] || success[1] || !success[2]) return 4;
    if(fabs(nllf[0] - (log(2.*acos(-1.))+.5)) > 1e-12) return 5;
    scifort_normal_fit_batch_f64(2, 2, INT_MAX, data, lower, upper, guess, 0, 100, 1e-8,
        params, nllf, iterations, evaluations, fit_status, success, adapter, &status);
    if(status != 1) return 6;
    scifort_normal_fit_censored_batch_f64(INT_MAX, 1, 0, 0, 2, 1,
        data, &storage[0], &storage[8], &storage[16], &storage[24],
        lower, upper, guess, 0, 100, 1e-8,
        params, nllf, iterations, evaluations, fit_status, success, adapter, &status);
    if(status != 1) return 7;
  }
  return 0;
}
'''
        for path, meta, _, _ in self.interfaces:
            folder = Path(meta['folder'])
            env = dict(os.environ)
            directories = [str(folder), str(Path(meta['baseline_library']).parent), *meta['dll_directories']]
            env['PATH'] = os.pathsep.join(directories+[env.get('PATH', '')])
            for variable in ('LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH'):
                env[variable] = os.pathsep.join(directories+[env.get(variable, '')])
            for compiler, suffix, standard in [('gcc', '.c', '-std=c11'), ('g++', '.cpp', '-std=c++17')]:
                client = folder/('fit_batch_client'+suffix)
                executable = folder/('fit_batch_'+compiler+'.exe')
                client.write_text(source)
                run([compiler, standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     client, path, '-lm', '-o', executable])
                run([executable], env=env)
            executable = folder/'test_fit_batch_native.exe'
            run([meta['compiler_path'], *meta['flags'], '-I', folder,
                 '-I', Path(meta['baseline_library']).parent, ROOT/'test/test_fit_batch_c_api.f90',
                 path, meta['baseline_library'], '-o', executable])
            run([executable], env=env)


if __name__ == '__main__':
    unittest.main()
