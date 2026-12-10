# SPDX-License-Identifier: MIT
"""Binned statistics: generated callbacks, numerical references and caller buffers."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import unittest

import numpy as np
from scipy import stats

from build_library import PLAN, run_compiler
from scifort import _generated
from scifort.binned import BinnedStatistics


ROOT = Path(__file__).resolve().parents[3]


def run(command, cwd):
    result = subprocess.run([str(a) for a in command], cwd=cwd, capture_output=True, text=True)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class BinnedStatisticsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC', 'gfortran'))
        if not cls.compiler:
            raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_BINNED_CHECKED', '1') != '0'
        cls.folder = ROOT/'build'/('binned-checked' if checked else 'binned-optimized')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = (['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv'] if checked else ['-O3'])
        cls.flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
        needed = set()
        def visit(source):
            if source in needed:
                return
            needed.add(source)
            for dependency in PLAN['dependencies'][source]:
                visit(dependency)
        visit('src/c_api/generated/binned_statistic_generated.f90')
        sources = [ROOT/s for s in PLAN['sources'] if s in needed]
        if len(sources) != 5:
            raise AssertionError('review the changed five-source binning dependency closure')
        cls.objects = []
        for source in sources:
            obj = cls.folder/(source.stem+'.o')
            run([cls.compiler, *cls.flags, '-fPIC', '-c', source, '-o', obj], cls.folder)
            cls.objects.append(obj)
        cls.path = cls.folder/('binned.dll' if os.name == 'nt' else 'libbinned.so')
        run_compiler(cls.compiler, ['-shared', *cls.objects, '-o', cls.path], cwd=cls.folder, staging=cls.folder)
        (cls.folder/'build.json').write_text(json.dumps(dict(
            compiler=cls.compiler, version=run([cls.compiler, '--version'], cls.folder), flags=cls.flags,
            sources=[str(p.relative_to(ROOT)) for p in sources]), indent=2)+'\n')
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in (cls.folder, Path(cls.compiler).parent)]
            cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.library = C.CDLL(str(cls.path))
        cls.raw = _generated.Binned_statistics_slices(cls.library)
        cls.api = BinnedStatistics(cls.raw)

    def test_builtins_all_families_references_and_metadata(self):
        rng = np.random.default_rng(501)
        sample = rng.uniform(-.4, 2.4, (71, 3))
        values = rng.normal(size=71)
        for dimensions, family in ((1, '1d'), (2, '2d'), (3, 'dd')):
            coordinates = sample[:, :dimensions]
            for name in ('mean', 'std', 'median', 'count', 'sum', 'min', 'max'):
                if family == '1d':
                    actual = self.api.binned_statistic(coordinates[:, 0], values, name, bins=4, range=(0, 2))
                    reference = stats.binned_statistic(coordinates[:, 0], values, name, bins=4, range=(0, 2))
                    np.testing.assert_array_equal(actual.bin_edges, reference.bin_edges)
                elif family == '2d':
                    actual = self.api.binned_statistic_2d(*coordinates.T, values, name, bins=[3, 4],
                                                        range=[(0, 2)]*2, expand_binnumbers=True)
                    reference = stats.binned_statistic_2d(*coordinates.T, values, name, bins=[3, 4],
                                                         range=[(0, 2)]*2, expand_binnumbers=True)
                    np.testing.assert_array_equal(actual.x_edge, reference.x_edge)
                    np.testing.assert_array_equal(actual.y_edge, reference.y_edge)
                else:
                    actual = self.api.binned_statistic_dd(coordinates, values, name, bins=[2, 3, 4],
                                                        range=[(0, 2)]*3, expand_binnumbers=True)
                    reference = stats.binned_statistic_dd(coordinates, values, name, bins=[2, 3, 4],
                                                         range=[(0, 2)]*3, expand_binnumbers=True)
                    for a, b in zip(actual.bin_edges, reference.bin_edges):
                        np.testing.assert_array_equal(a, b)
                self.assertEqual(actual.status, 0)
                np.testing.assert_allclose(actual.statistic, reference.statistic, rtol=3e-14, atol=4e-15,
                                           equal_nan=True)
                np.testing.assert_array_equal(actual.binnumber, reference.binnumber)
                np.testing.assert_array_equal(actual.outputs['statistic_shape'], actual.statistic.shape)
                np.testing.assert_array_equal(actual.outputs['native_status'], 0)

    def test_explicit_edges_mixed_axes_and_automatic_limits(self):
        x = np.array([-.1, 0., .25, .5, 1., 2.1])
        y = x[::-1].copy()
        v = np.arange(6.)
        for bins in (3, [0., .3, .8, 2.]):
            result = self.api.binned_statistic(x, v, 'sum', bins=bins)
            reference = stats.binned_statistic(x, v, 'sum', bins=bins)
            np.testing.assert_array_equal(result.statistic, reference.statistic)
            np.testing.assert_allclose(result.bin_edges, reference.bin_edges, atol=3e-16)
        result = self.api.binned_statistic_2d(x, y, v, 'sum', bins=([0., .5, 1.], 2),
                                             range=[(np.nan, np.nan), (0, 1)])
        reference = stats.binned_statistic_2d(x, y, v, 'sum', bins=([0., .5, 1.], [0., .5, 1.]))
        np.testing.assert_array_equal(result.statistic, reference.statistic)
        np.testing.assert_array_equal(result.binnumber, reference.binnumber)
        sample = np.column_stack((x, y, x/2))
        bins = ([0., .5, 1.], [0., .25, .75, 1.], [0., 1.])
        result = self.api.binned_statistic_dd(sample, v, 'sum', bins=bins)
        reference = stats.binned_statistic_dd(sample, v, 'sum', bins=bins)
        np.testing.assert_array_equal(result.statistic, reference.statistic)
        np.testing.assert_array_equal(result.binnumber, reference.binnumber)
        self.assertTrue(np.isnan(result.outputs['bin_edges'][2:, 2]).all())
        single = self.api.binned_statistic_dd(x[:, None], v, 'sum', bins=3)
        self.assertIsInstance(single.bin_edges, tuple)
        self.assertEqual(len(single.bin_edges), 1)
        np.testing.assert_array_equal(single.statistic, stats.binned_statistic_dd(x[:, None], v, 'sum', bins=3).statistic)
        # Explicit edges take precedence over an unused range, including an arbitrary object.
        np.testing.assert_array_equal(self.api.binned_statistic(x, v, 'sum', bins=[0., 1.],
                                                               range=object()).statistic, [10.])

    def test_value_batches_axes_ranks_and_shared_input_storage(self):
        x = np.linspace(0, 1, 7)
        for rank in range(1, 16):
            shape = (7,) if rank == 1 else (2,)+(1,)*(rank-2)+(7,)
            values = np.arange(np.prod(shape), dtype=float).reshape(shape)
            result = self.api.binned_statistic(x, values, bins=3)
            self.assertEqual(result.statistic.shape, shape[:-1]+(3,))
            for index in np.ndindex(shape[:-1]):
                reference = stats.binned_statistic(x, values[index], bins=3)
                np.testing.assert_allclose(result.statistic[index], reference.statistic, rtol=1e-15)
            moved = np.moveaxis(values, -1, 0)
            other = self.api.binned_statistic(x, moved, bins=3, axis=0)
            np.testing.assert_array_equal(other.statistic, result.statistic)
        result = self.api.binned_statistic(x, x, bins=3)
        np.testing.assert_allclose(result.statistic, stats.binned_statistic(x, x, bins=3).statistic)
        sample = np.column_stack((x, x[::-1]))
        values = np.arange(28.).reshape(2, 2, 7)
        result = self.api.binned_statistic_dd(sample, values, 'sum', bins=2)
        for index in np.ndindex(2, 2):
            np.testing.assert_array_equal(result.statistic[index],
                                          stats.binned_statistic_dd(sample, values[index], 'sum', bins=2).statistic)

    def test_callbacks_all_families_empty_bins_and_retained_vectors(self):
        def summary(x):
            self.assertFalse(x.flags.writeable)
            return 7. if not x.size else np.sum(x*x)+3
        x, values = np.array([0., .1, .9, 1.]), np.array([1., 2., 3., 4.])
        for dimensions in (1, 2, 3):
            sample = np.column_stack([x]*dimensions)
            if dimensions == 1:
                actual = self.api.binned_statistic(x, values, summary, bins=4)
            elif dimensions == 2:
                actual = self.api.binned_statistic_2d(x, x, values, summary, bins=4)
            else:
                actual = self.api.binned_statistic_dd(sample, values, summary, bins=4)
            reference = stats.binned_statistic_dd(
                sample, values, lambda a: 7. if len(a) == 0 else np.sum(np.asarray(a)**2)+3, bins=4)
            np.testing.assert_array_equal(actual.statistic, reference.statistic.reshape(actual.statistic.shape))
        retained = []
        def keep(x):
            retained.append(x)
            return x.sum()
        self.api.binned_statistic(x, values, keep, bins=4)
        self.assertEqual(len(retained), 4)
        np.testing.assert_array_equal(retained[0], [1, 2])
        self.assertEqual(retained[1].size, 0)
        class FalseCallable:
            def __bool__(self): return False
            def __call__(self, x): return x.sum()
        np.testing.assert_array_equal(self.api.binned_statistic(x, values, FalseCallable(), bins=4).statistic,
                                      [3, 0, 0, 7])

    def test_callback_exceptions_reentry_concurrency_and_outputs(self):
        x, values = np.array([0., .1, .9, 1.]), np.array([1., 2., 3., 4.])
        reference = self.api.binned_statistic(x, values, 'sum', bins=4)
        out = {k: np.full_like(v, -99, order='F') for k, v in reference.outputs.items()}
        error = RuntimeError('custom statistic failed')
        def broken(x): raise error
        with self.assertRaises(RuntimeError) as caught:
            self.api.binned_statistic(x, values, broken, bins=4, out=out)
        self.assertIs(caught.exception, error)
        for array in out.values():
            np.testing.assert_array_equal(array, -99)
        def nested(x):
            return self.api.binned_statistic([0., 1.], [1., 2.], 'sum', bins=1).statistic[0]+x.sum()
        np.testing.assert_array_equal(self.api.binned_statistic(x, values, nested, bins=4).statistic,
                                      [6, 3, 3, 10])
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda i: self.api.binned_statistic(x, values+i, np.sum, bins=4), range(12)))
        for i, result in enumerate(results):
            np.testing.assert_array_equal(result.statistic, [3+2*i, 0, 0, 7+2*i])
        written = self.api.binned_statistic(x, values, np.sum, bins=4, out=out)
        for key in out:
            self.assertIs(written.outputs[key], out[key])
            np.testing.assert_array_equal(out[key], reference.outputs[key])

    def test_empty_inputs_batches_nonfinite_and_native_differences(self):
        for statistic in ('count', 'sum', 'mean', lambda x: 5.):
            result = self.api.binned_statistic([], [], statistic, bins=[0., 1., 2.])
            expected = [0., 0.] if statistic in ('count', 'sum') else [np.nan]*2 if statistic == 'mean' else [5.]*2
            np.testing.assert_array_equal(result.statistic, expected)
        def never_called(x):
            raise AssertionError('empty value batch invoked a callback')
        empty = self.api.binned_statistic([0., 1.], np.empty((0, 2)), never_called, bins=3)
        self.assertEqual(empty.statistic.shape, (0, 3))
        np.testing.assert_array_equal(empty.outputs['edge_counts'], [4])
        self.assertEqual(empty.outputs['native_status'].shape, (0,))
        count = self.api.binned_statistic([0., 1.], object(), 'count', bins=2, axis=object())
        np.testing.assert_array_equal(count.statistic, [1, 1])
        x = [-np.inf, np.nan, np.inf, 0., 1., np.nextafter(1., np.inf), 1.+1e-12]
        result = self.api.binned_statistic(x, statistic='count', bins=[0., .5, 1.])
        np.testing.assert_array_equal(result.binnumber, [0, 3, 3, 1, 2, 2, 3])
        minimum = self.api.binned_statistic([0., 0.], [np.nan, 2.], 'min', bins=[0., 1.])
        maximum = self.api.binned_statistic([0., 0.], [np.nan, 2.], 'max', bins=[0., 1.])
        self.assertEqual(minimum.statistic[0], 2.)
        self.assertTrue(np.isnan(maximum.statistic[0]))
        for statistic in ('mean', 'std', 'median', 'sum', 'max'):
            actual = self.api.binned_statistic([0., 0.], [np.nan, 2.], statistic, bins=[0., 1.])
            self.assertTrue(np.isnan(actual.statistic[0]))

    def test_invalid_options_and_canary_buffers(self):
        x, values = np.array([0., 1.]), np.array([1., 2.])
        reference = self.api.binned_statistic(x, values, 'sum', bins=2)
        out = {k: np.full_like(v, -91, order='F') for k, v in reference.outputs.items()}
        for bins in (0, True, 1.5, [], [0.], [0., 0.], [1., 0.], [0., np.nan], [0., np.inf], 2**31-1):
            with self.assertRaises((ValueError, TypeError)):
                self.api.binned_statistic(x, values, 'sum', bins=bins, out=out)
            for value in out.values():
                np.testing.assert_array_equal(value, -91)
        for options in (dict(statistic='unknown'), dict(values=None), dict(axis=True), dict(axis=3),
                        dict(range=[1., 0.]), dict(range=[0., np.inf])):
            with self.assertRaises((ValueError, TypeError)):
                self.api.binned_statistic(x, **{**dict(values=values), **options}, out=out)
        for limits in ((1., 0.), (0., np.inf), (np.nan, 1.)):
            with self.assertRaises(ValueError):
                self.api.binned_statistic(x, values, bins=2, range=limits)
        for coordinates in ([], [np.nan], [np.inf]):
            with self.assertRaises(ValueError):
                self.api.binned_statistic(coordinates, statistic='count', bins=2)
        np.testing.assert_array_equal(
            self.api.binned_statistic([], statistic='count', bins=2, range=(0., 1.)).statistic, [0, 0])
        for method, args, bins in ((self.api.binned_statistic_2d, (x, x), [46341, 46341]),
                                   (self.api.binned_statistic_dd, (np.zeros((0, 20)),), 2),
                                   (self.api.binned_statistic_dd, (np.column_stack((x, x)),), [2, [0., 1.]])):
            with self.assertRaises(ValueError):
                method(*args, statistic='count', bins=bins)
        for key in out:
            bad = dict(out)
            bad[key] = np.empty_like(out[key], dtype=np.float32)
            with self.assertRaises(TypeError):
                self.api.binned_statistic(x, values, 'sum', bins=2, out=bad)
        bad = dict(out)
        bad['statistic'] = values
        with self.assertRaises(ValueError):
            self.api.binned_statistic(x, values, 'sum', bins=2, out=bad)

    def test_raw_calls_invalid_flags_capacities_and_overflow(self):
        inputs = dict(sample=np.array([[0.], [1.]], order='F'), values=np.ones((2, 1), order='F'),
                      bins=np.array([2], dtype=np.intc), ranges=np.array([[0.], [1.]], order='F'),
                      has_range=1, input_edges=np.empty((0, 1), order='F'),
                      input_counts=np.array([3], dtype=np.intc), edge_flags=np.array([0], dtype=np.intc),
                      requested_core=2, requested_edges=3, statistic_code=5)
        result = self.raw.binned_1d(**inputs)
        self.assertEqual(result.status, 0)
        for mutation in (dict(has_range=2), dict(edge_flags=np.array([2], dtype=np.intc)),
                         dict(requested_core=3), dict(requested_edges=4), dict(statistic_code=8),
                         dict(bins=np.array([2**31-1], dtype=np.intc)),
                         dict(edge_flags=np.ones(1, dtype=np.intc), input_counts=np.array([2], dtype=np.intc))):
            options = {**inputs, **mutation}
            # Dimension-derived output sizes vary with requested capacities.
            baseline = self.raw.binned_1d(**options)
            out = {k: np.full_like(v, -77, order='F') for k, v in baseline.outputs.items() if v.ndim}
            invalid = self.raw.binned_1d(**options, out=out)
            self.assertEqual(invalid.status, 1)
            for value in out.values():
                np.testing.assert_array_equal(value, -77)
        overflow = dict(inputs, sample=np.empty((0, 2)), values=np.empty((0, 0)),
                        bins=np.full(2, 46341, dtype=np.intc), ranges=np.zeros((2, 2)),
                        input_edges=np.empty((0, 2)), input_counts=np.zeros(2, dtype=np.intc),
                        edge_flags=np.zeros(2, dtype=np.intc), requested_core=1, requested_edges=2)
        self.assertEqual(self.raw.binned_dd(**overflow).status, 1)
        def forbidden(x):
            raise AssertionError('invalid geometry invoked a callback')
        callback_inputs = {k: v for k, v in inputs.items() if k != 'statistic_code'}
        callback_inputs.update(requested_core=3, stat_func=forbidden)
        self.assertEqual(self.raw.binned_1d_callback(**callback_inputs).status, 1)

    def test_native_regressions_and_all_six_symbol_agreement(self):
        source = self.folder/'test_binned_statistic.f90'
        source.write_text((ROOT/'test/test_binned_statistic.f90').read_text().replace(
            'use scifort_stats', 'use scifort_binned_statistic'))
        program = self.folder/'original.exe'
        run([self.compiler, *self.flags, *self.objects, ROOT/'test/test_checks.f90',
             ROOT/'test/test_binned_statistic_reference.f90', source, '-o', program], self.folder)
        self.assertIn('PASS', run([program], self.folder))
        program = self.folder/'native_c.exe'
        run([self.compiler, *self.flags, *self.objects, ROOT/'test/test_binned_statistic_c_api.f90',
             '-o', program], self.folder)
        self.assertIn('PASS', run([program], self.folder))

    def test_c_cpp_headers_and_context_callbacks(self):
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                continue
            obj = self.folder/(compiler+'.o')
            run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                 '-c', ROOT/'bindings/cabi_config/tests/fixtures/binned_client.c', '-o', obj], self.folder)
            exe = self.folder/(compiler+'.exe')
            run([self.compiler, obj, *self.objects, '-o', exe], self.folder)
            run([exe], self.folder)


if __name__ == '__main__':
    unittest.main()
