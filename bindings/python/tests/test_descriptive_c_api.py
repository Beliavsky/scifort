# SPDX-License-Identifier: MIT
"""Focused native/C/Python descriptive-slice integration; no full-library build."""
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest
import warnings

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'bindings/python'))
from build_library import PLAN, run_compiler
from scifort import _generated
from scifort.descriptive import Descriptive

METHODS = ('sem', 'variation', 'iqr', 'median_abs_deviation', 'moment', 'skew', 'kurtosis')


def run(command, **kwargs):
    result = subprocess.run(list(map(str, command)), capture_output=True, text=True, **kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class DescriptiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC', 'gfortran'))
        if not cls.compiler:
            raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_DESCRIPTIVE_CHECKED', '1') != '0'
        cls.folder = ROOT/'build'/('descriptive-checked' if checked else 'descriptive-optimized')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv'] if checked else ['-O3']
        cls.flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
        needed = set()

        def visit(source):
            if source in needed:
                return
            needed.add(source)
            for dependency in PLAN['dependencies'][source]:
                visit(dependency)

        visit('src/c_api/generated/descriptive_slices_generated.f90')
        sources = [ROOT/p for p in PLAN['sources'] if p in needed]
        cls.path = cls.folder/('descriptive.dll' if os.name == 'nt' else 'libdescriptive.so')
        metadata = dict(compiler=cls.compiler, version=run([cls.compiler, '--version']), flags=cls.flags,
                        sources={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in sources})
        cache = cls.folder/'build.json'
        cached = json.loads(cache.read_text()) if cache.exists() else None
        if not cls.path.exists() or cached != metadata:
            run_compiler(cls.compiler, [*cls.flags, '-shared', '-fPIC', '-J', cls.folder,
                                       *sources, '-o', cls.path], cwd=cls.folder, staging=cls.folder)
            cache.write_text(json.dumps(metadata, indent=2)+'\n')
        cls.environment = dict(os.environ, PATH=str(cls.folder)+os.pathsep+
                              str(Path(cls.compiler).parent)+os.pathsep+os.environ.get('PATH', ''))
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in (cls.folder, Path(cls.compiler).parent)]
            cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.library = C.CDLL(str(cls.path))
        cls.raw = _generated.Descriptive_slices(cls.library)
        cls.api = Descriptive(cls.raw)

    def compare(self, x, axis, options=None, nan_policy='propagate', keepdims=False):
        options = options or {}
        for method in METHODS:
            opts = options.get(method, {})
            with warnings.catch_warnings(), np.errstate(all='ignore'):
                warnings.simplefilter('ignore')
                if method == 'median_abs_deviation' or axis == ():
                    # SciPy 1.15 lacks MAD keepdims, and its NaN path does not
                    # accept tuple axes. Build scalar SciPy references per slice.
                    from scifort.reductions import _axes
                    axes = _axes(axis, np.ndim(x))
                    retained = tuple(i for i in range(np.ndim(x)) if i not in axes)
                    shape = tuple(np.shape(x)[i] for i in retained)
                    import math
                    rows = math.prod(np.shape(x)[i] for i in axes)
                    columns = math.prod(shape)
                    packed = np.transpose(x, tuple(sorted(axes))+retained).reshape((rows, columns), order='F')
                    expected = np.array([getattr(stats, method)(packed[:, i], nan_policy=nan_policy,
                                                              **opts) for i in range(columns)])
                    target = tuple(1 if i in axes else n for i, n in enumerate(np.shape(x))) if keepdims else shape
                    expected = expected.reshape(target, order='F')
                else:
                    expected = getattr(stats, method)(x, axis=axis, nan_policy=nan_policy,
                                                       keepdims=keepdims, **opts)
                actual = getattr(self.api, method)(x, axis=axis, nan_policy=nan_policy,
                                                   keepdims=keepdims, **opts)
            self.assertEqual(actual.status, 0, (method, np.shape(x), axis))
            np.testing.assert_allclose(actual.outputs['value'], expected, rtol=4e-13, atol=2e-14,
                                       err_msg=str((method, np.shape(x), axis, opts)))

    def test_all_ranks_and_axes(self):
        for rank in range(1, 16):
            shape = (6,) if rank == 1 else (2,)+(1,)*(rank-2)+(3,)
            x = (np.arange(6.)**2+.3).reshape(shape)
            for axis in (None, 0, -1, tuple(range(0, rank, 2)), ()):
                self.compare(x, axis, keepdims=False)
                self.compare(x, axis, keepdims=True)

    def test_default_axes(self):
        x = np.arange(12.).reshape(4, 3)+.5
        for method in METHODS:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                expected = getattr(stats, method)(x)
                result = getattr(self.api, method)(x)
            self.assertEqual(result.status, 0)
            np.testing.assert_allclose(result.outputs['value'], expected, rtol=4e-13, atol=2e-14)

    def test_estimator_options_and_centers(self):
        x = np.array([[1., 2., 4., 8.], [-2.75, .5, 2., 11.], [2., 7., 8., 12.]])
        for axis in (0, 1, None, (0, 1)):
            for ddof in (0, 1, 2):
                self.compare(x, axis, dict(sem=dict(ddof=ddof), variation=dict(ddof=ddof),
                    skew=dict(bias=False), kurtosis=dict(bias=False, fisher=False),
                    moment=dict(order=4, center=2.5), iqr=dict(rng=(90., 10.), scale=2.),
                    median_abs_deviation=dict(scale='normal')))
        for order in (0, 1, 2, 3, 6):
            self.compare(x, 0, dict(moment=dict(order=order), iqr=dict(scale='normal')))

    def test_nan_omission_and_rejection(self):
        x = np.array([[1., 2., np.nan], [3., np.nan, 8.], [4., 5., 10.], [7., 8., 11.]])
        for axis in (0, 1, None, (0, 1)):
            for policy in ('propagate', 'omit'):
                self.compare(x, axis, nan_policy=policy)
        for method in METHODS:
            out = np.full((3,), 91.)
            with self.assertRaises(ValueError):
                getattr(self.api, method)(x, nan_policy='raise', out={'value': out})
            np.testing.assert_array_equal(out, 91.)
            self.assertEqual(getattr(self.api, method)([1., 2., 4.], nan_policy='raise').status, 0)

    def test_empty_axes_and_degenerate_samples(self):
        for x in (np.empty((0, 3)), np.empty((2, 0, 3)), np.full((3, 4), np.nan), np.ones((4, 3))):
            for axis in (None, 0, -1, ()):
                for policy in ('propagate', 'omit'):
                    self.compare(x, axis, nan_policy=policy)
        # Native SEM allows a singleton when ddof=0; SciPy imposes n>=2.
        self.assertEqual(self.api.sem([3.], ddof=0).outputs['value'], 0.)
        self.assertTrue(np.isnan(self.api.sem([3.]).outputs['value']))
        self.assertTrue(np.isinf(self.api.variation([-1., 1.]).outputs['value']))
        self.assertEqual(self.api.moment([np.nan], order=0).outputs['value'], 1.)

    def test_layouts_buffers_and_aliasing(self):
        x = np.arange(24.).reshape(2, 3, 4)+.25
        for view in (x, np.asfortranarray(x), x[::-1, :, ::-1], x.astype('>f8'), x.astype(np.int64)):
            self.compare(view, (0, 2))
            for method in METHODS:
                out = np.empty((1, 3, 1), order='F')
                result = getattr(self.api, method)(view, axis=(0, 2), keepdims=True,
                                                   out={'value': out})
                self.assertIs(result.outputs['value'], out)
                with self.assertRaises((ValueError, TypeError)):
                    getattr(self.api, method)(view, axis=(), out={'value': view})
        for out in (np.empty(3, dtype=np.float32), np.empty(2), np.empty(6)[::2]):
            with self.assertRaises((ValueError, TypeError)):
                self.api.sem(x, axis=(0, 2), out={'value': out})

    def test_invalid_options(self):
        for x in (1., np.ones((1,)*16), [1j], ['x']):
            with self.assertRaises((TypeError, ValueError)):
                self.api.sem(x)
        for axis in (True, 3, (0, -2)):
            with self.assertRaises((TypeError, ValueError)):
                self.api.sem(np.ones((2, 3)), axis=axis)
        for kwargs in (dict(ddof=-1), dict(ddof=True), dict(ddof=2.5), dict(ddof=2**40),
                       dict(nan_policy='bad'), dict(keepdims=1)):
            with self.assertRaises((TypeError, ValueError)):
                self.api.sem([1., 2.], **kwargs)
        for kwargs in (dict(order=-1), dict(order=[1, 2]), dict(center=[1.])):
            with self.assertRaises((TypeError, ValueError)):
                self.api.moment([1., 2.], **kwargs)
        for kwargs in (dict(rng=(0, np.nan)), dict(rng=(0, 101)), dict(scale='bad'), dict(scale=[1.])):
            with self.assertRaises((TypeError, ValueError)):
                self.api.iqr([1., 2.], **kwargs)
        with self.assertRaises(TypeError):
            self.api.skew([1., 2.], bias=1)

    def test_raw_status_and_preserved_outputs(self):
        x = np.array([[1., np.nan], [2., 3.]])
        arguments = dict(sem=dict(ddof=1), variation=dict(ddof=0),
            iqr=dict(lower=25., upper=75., scale=1., normal_scale=0),
            median_abs_deviation=dict(scale=1., normal_scale=0),
            moment=dict(order=2, has_center=0, center=0.), skew=dict(bias=1),
            kurtosis=dict(fisher=1, bias=1))
        for method, options in arguments.items():
            for policy, status in ((2, 2), (3, 1)):
                out = np.full(2, 91.)
                result = getattr(self.raw, method)(x, nan_policy=policy, out={'value': out}, **options)
                self.assertEqual(result.status, status)
                np.testing.assert_array_equal(out, 91.)
        for method, args in [('moment', dict(order=-1, has_center=0, center=0.)),
                             ('skew', dict(bias=2)), ('kurtosis', dict(fisher=2, bias=1)),
                             ('iqr', dict(lower=-1., upper=75., scale=1., normal_scale=0)),
                             ('median_abs_deviation', dict(scale=1., normal_scale=2))]:
            out = np.full(2, 91.)
            self.assertEqual(getattr(self.raw, method)(x, nan_policy=0, out={'value': out}, **args).status, 1)
            np.testing.assert_array_equal(out, 91.)

    def test_nonfinite_and_native_limits(self):
        for method in ('sem', 'variation', 'skew', 'kurtosis'):
            self.assertTrue(np.isnan(getattr(self.api, method)([1., np.inf, 3.]).outputs['value']))
        for scale in (0., -2., np.inf, np.nan):
            self.compare(np.arange(12.).reshape(4, 3), 0,
                dict(iqr=dict(scale=scale), median_abs_deviation=dict(scale=scale)))
        # Extreme moment magnitudes use native scaled products, including overflow.
        with np.errstate(all='ignore'):
            result = self.api.moment([-1.e200, 1.e200], order=2)
        self.assertTrue(np.isposinf(result.outputs['value']))

    def test_native_c_and_cpp_clients(self):
        for source in ('test/test_descriptive_c_api.f90',):
            exe = self.folder/'native-descriptive.exe'
            run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                 ROOT/source, self.path, '-o', exe], cwd=self.folder)
            self.assertIn('PASS', run([exe], env=self.environment))
        for name, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            compiler = Path(self.compiler).with_name(name+('.exe' if os.name == 'nt' else ''))
            if not compiler.exists():
                self.fail(f'required C/C++ compiler unavailable: {compiler}')
            exe = self.folder/(name.replace('+', 'p')+'-descriptive.exe')
            run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/descriptive_c_client.c', self.path, '-o', exe], cwd=self.folder)
            self.assertIn('PASS', run([exe], env=self.environment))

    def test_existing_native_vector_regressions(self):
        for name in ('scipy_compat', 'nan_policy'):
            source = (ROOT/f'test/test_descriptive_{name}.f90').read_text()
            if name == 'nan_policy':
                # This batch calls vector kernels. Preserve every existing
                # vector assertion; matrix/weighted mean tests are a separate
                # native integration path, outside these seven slice adapters.
                source = (source[:source.index('    values = gmean(matrix')] +
                          "    print *, 'descriptive vector nan_policy tests passed'\n" +
                          source[source.index('\ncontains'):])
            source = source.replace('use scifort_stats,', 'use scifort_descriptive_lowrank,')
            source = source.replace('only : dp,', 'only :')
            source = source.replace('    implicit none', '    use scifort_kinds, only : dp\n    implicit none', 1)
            path = self.folder/('native-'+name+'.f90')
            path.write_text(source)
            exe = path.with_suffix('.exe')
            run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
                 path, self.path, '-o', exe], cwd=self.folder)
            run([exe], env=self.environment)
