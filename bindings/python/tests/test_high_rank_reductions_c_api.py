# SPDX-License-Identifier: MIT
"""Rank-seven through rank-fifteen reductions and dependent rank-one/six regressions."""
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import re
import shutil

import numpy as np
from scipy import special

import test_lambert_reductions_c_api as base

ROOT = base.ROOT
_generated = base._generated
Reductions = base.Reductions
from build_library import PLAN, run_compiler


class HighRankReductionTests(base.LambertReductionTests):
    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC', 'gfortran'))
        if not cls.compiler:
            import unittest
            raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_HIGH_RANK_CHECKED', '1') != '0'
        baseline = os.environ.get('SCIFORT_HIGH_RANK_BASELINE')
        baseline = Path(baseline).resolve() if baseline else None
        cls.folder = ROOT / 'build' / ('high-rank-reductions-checked' if checked
                                      else 'high-rank-reductions-optimized')
        if baseline:
            if os.name != 'nt':
                raise ValueError('dependency DLL mode requires Windows')
            cls.folder = cls.folder.with_name(cls.folder.name + '-incremental')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = (['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv'] if checked
                     else ['-O3'])
        cls.flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
        compiler_version = base.run([cls.compiler, '--version'])
        needed = set()

        def visit(source):
            if source in needed:
                return
            needed.add(source)
            for dependency in PLAN['dependencies'][source]:
                visit(dependency)

        for group in ('lambert_values', 'real_reductions', 'complex_reductions'):
            visit(f'src/c_api/generated/{group}_generated.f90')
        sources = [ROOT / p for p in PLAN['sources'] if p in needed]
        dependencies = []
        include_directories = [cls.folder]
        if baseline:
            prior = json.loads((baseline / 'build.json').read_text())
            if (prior['compiler'] != cls.compiler or prior['flags'] != cls.flags
                    or prior['version'] != compiler_version):
                raise ValueError('baseline compiler and flags must match this profile')
            changed = {'src/special/reductions_high_rank.f90',
                       'src/special/reductions_high_rank_weighted_6_10.f90',
                       'src/special/reductions_high_rank_weighted_11_15.f90'}
            changed.update(f'src/c_api/{g}_bridge.f90' for g in
                           ('lambert_values', 'real_reductions', 'complex_reductions'))
            changed.update(f'src/c_api/generated/{g}_generated.f90' for g in
                           ('lambert_values', 'real_reductions', 'complex_reductions'))
            for source in sources:
                if source.relative_to(ROOT).as_posix() not in changed:
                    actual = hashlib.sha256(source.read_bytes()).hexdigest()
                    if prior['sources'].get(str(source.relative_to(ROOT))) != actual:
                        raise ValueError('unchanged baseline dependency differs: ' + str(source))
            sources = [p for p in sources if p.relative_to(ROOT).as_posix() in changed]
            include_directories.append(baseline)
            dependencies = [baseline / 'high_rank_reductions.dll']
        cls.path = cls.folder / ('high_rank_reductions.dll' if os.name == 'nt'
                                  else 'libhigh_rank_reductions.so')
        if baseline:
            # The dependency DLL must retain a distinct Windows loader name.
            cls.path = cls.folder / 'high_rank_reductions_incremental.dll'
        metadata = dict(compiler=cls.compiler, version=compiler_version,
                        flags=cls.flags, sources={str(p.relative_to(ROOT)):
                        hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
        if baseline:
            metadata['dependency_sha256'] = hashlib.sha256(dependencies[0].read_bytes()).hexdigest()
        cache = cls.folder / 'build.json'
        try:
            cached = json.loads(cache.read_text())
        except (OSError, ValueError):
            cached = None
        if not cls.path.exists() or cached != metadata:
            includes = [a for p in include_directories for a in ('-I', p)]
            run_compiler(cls.compiler, [*cls.flags, '-shared', '-fPIC', *includes,
                                       '-J', cls.folder, *sources, *dependencies, '-o', cls.path],
                         cwd=cls.folder, staging=cls.folder)
            cache.write_text(json.dumps(metadata, indent=2) + '\n')
        cls.includes, cls.links = include_directories, [cls.path, *dependencies]
        if baseline:
            # Direct DLL inputs can let GNU ld select old duplicate exports.
            # Native clients may import only symbols absent from the rebuilt DLL.
            objdump = Path(cls.compiler).with_name('objdump.exe')
            dlltool = Path(cls.compiler).with_name('dlltool.exe')

            def exports(path):
                table = base.run([objdump, '-p', path]).split('[Ordinal/Name Pointer] Table')[1]
                return set(re.findall(
                    r'^\s*\[\s*\d+\]\s+\+base\[\s*\d+\]\s+[0-9a-f]+\s+(\S+)\s*$',
                    table, re.M))

            names = exports(dependencies[0]) - exports(cls.path)
            definition = cls.folder / 'baseline_native.def'
            definition.write_text('LIBRARY "' + dependencies[0].name + '"\nEXPORTS\n' +
                                  '\n'.join(sorted(names)) + '\n')
            imports = cls.folder / 'baseline_native.dll.a'
            base.run([dlltool, '-d', definition, '-l', imports])
            cls.links = [cls.path, imports]
        cls.directories = [*include_directories, Path(cls.compiler).parent]
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in cls.directories]
            cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.environment = dict(os.environ,
            PATH=os.pathsep.join(map(str, cls.directories)) + os.pathsep + os.environ.get('PATH', ''))
        cls.library = C.CDLL(str(cls.path))
        cls.lambert = _generated.Lambert_values(cls.library)
        cls.real = _generated.Real_reductions(cls.library)
        cls.complex = _generated.Complex_reductions(cls.library)
        cls.reductions = Reductions(cls.real, cls.complex)

    def test_rank_seven_fifteen_axes_weights_broadcast_and_layouts(self):
        for rank in range(7, 16):
            shape = (2, 1, 3) + (1,) * (rank - 4) + (2,)
            x = np.arange(np.prod(shape)).reshape(shape) * .1 + 1000.
            axes = [None, (), *range(rank), (rank-1, 0), tuple(range(0, rank, 2))]
            for complex_values in (False, True):
                data = x + .1j * (x-1000) if complex_values else x
                weights = np.where(np.arange(x.size).reshape(shape) % 3 == 0, -.2, 1.)
                if complex_values:
                    weights = weights + .1j
                for axis in axes:
                    for b in (None, weights):
                        for keep in (False, True):
                            result = self.reductions.logsumexp(data, axis, b, keep, True)
                            self.assertEqual(result.status, 0)
                            expected = special.logsumexp(data, axis=axis, b=b,
                                                         keepdims=keep, return_sign=True)
                            for key, value in zip(('logabs', 'sign_value'), expected):
                                np.testing.assert_allclose(result.outputs[key], value,
                                                           rtol=7e-14, atol=5e-14)
                            with np.errstate(invalid='ignore'):
                                expected_unsigned = special.logsumexp(data, axis=axis, b=b,
                                                                      keepdims=keep)
                            unsigned = self.reductions.logsumexp(data, axis, b, keep)
                            self.assertEqual(unsigned.status, 0)
                            np.testing.assert_allclose(unsigned.outputs['value'], expected_unsigned,
                                                       rtol=7e-14, atol=5e-14)
                    for name in ('softmax', 'log_softmax'):
                        result = getattr(self.reductions, name)(data, axis)
                        self.assertEqual(result.status, 0)
                        np.testing.assert_allclose(result.outputs['value'],
                            getattr(special, name)(data, axis=axis), rtol=8e-14, atol=5e-14)
                for data_view in (np.asfortranarray(data), data[::-1],
                                  data.astype(data.dtype.newbyteorder('>'))):
                    result = self.reductions.logsumexp(data_view, (0, -1), b=weights)
                    np.testing.assert_allclose(result.outputs['value'],
                        special.logsumexp(data_view, axis=(0, -1), b=weights), rtol=7e-14)
                # Expand one interior singleton axis before interpreting axes.
                weight_shape = (1, 3) + (1,) * (rank - 2)
                b = np.arange(1., 4.).reshape(weight_shape)
                result = self.reductions.logsumexp(data, (1, -1), b=b, keepdims=True)
                np.testing.assert_allclose(result.outputs['value'],
                    special.logsumexp(data, axis=(1, -1), b=b, keepdims=True), rtol=7e-14)
            # A vector can acquire this joint rank by broadcasting with weights.
            b = np.ones((2,) + (1,) * (rank - 2) + (3,))
            result = self.reductions.logsumexp([1., 2., 3.], b=b, axis=(0, -1))
            np.testing.assert_allclose(result.outputs['value'],
                special.logsumexp([1., 2., 3.], b=b, axis=(0, -1)), rtol=4e-15)

    def test_rank_seven_fifteen_empty_nonfinite_cancellation_and_buffers(self):
        for rank in range(7, 16):
            shape = (2,) + (1,) * (rank - 2) + (3,)
            data = np.arange(6.).reshape(shape)
            for empty_axis in range(rank):
                empty_shape = tuple(0 if i == empty_axis else n for i, n in enumerate(shape))
                for dtype in (float, complex):
                    x = np.empty(empty_shape, dtype=dtype)
                    for axes in ((), (empty_axis,), (0, rank-1), tuple(range(rank))):
                        result = self.reductions.logsumexp(x, axes, b=1., keepdims=True,
                                                           return_sign=True)
                        self.assertEqual(result.status, 0)
                        kept = tuple(1 if i in axes else n for i, n in enumerate(empty_shape))
                        np.testing.assert_array_equal(result.outputs['logabs'], np.full(kept, -np.inf))
                        np.testing.assert_array_equal(result.outputs['sign_value'], np.zeros(kept))
                        for method in ('softmax', 'log_softmax'):
                            self.assertEqual(getattr(self.reductions, method)(x, axes).outputs['value'].shape,
                                             empty_shape)
            x = np.full(shape, np.nan); b = np.zeros(shape)
            x.flat[-1] = 2.; b.flat[-1] = 1.
            self.assertEqual(self.reductions.logsumexp(x, b=b).outputs['value'], 2.)
            b = np.ones(shape); b.flat[::2] = -1.
            result = self.reductions.logsumexp(np.full(shape, 1000.), b=b, return_sign=True)
            self.assertTrue(np.isneginf(result.outputs['logabs']))
            self.assertEqual(result.outputs['sign_value'], 0.)
            result = self.reductions.logsumexp(np.full(shape, np.inf), axis=(), b=0.)
            self.assertTrue(np.isneginf(result.outputs['value']).all())
            for dtype in (float, complex):
                x = np.full(shape, np.inf, dtype=dtype)
                for method in ('softmax', 'log_softmax'):
                    self.assertTrue(np.isnan(getattr(self.reductions, method)(x, ()).outputs['value']).all())
            for axis in (None, (), 0, -1, (0, -1)):
                reference = special.logsumexp(data, axis=axis)
                out = np.empty(np.shape(reference), order='F')
                result = self.reductions.logsumexp(data, axis, out={'value': out})
                self.assertIs(result.outputs['value'], out)
                np.testing.assert_allclose(out, reference, rtol=4e-15)
            logs = np.empty((1,) * rank, order='F')
            phase = np.empty((1,) * rank, dtype=complex, order='F')
            result = self.reductions.logsumexp(data, b=1j, keepdims=True, return_sign=True,
                                               out={'logabs': logs, 'sign_value': phase})
            self.assertIs(result.outputs['logabs'], logs)
            self.assertIs(result.outputs['sign_value'], phase)

    def test_rank_seven_fifteen_invalid_calls_preserve_outputs(self):
        for rank in range(7, 16):
            shape = (2,) + (1,) * (rank - 2) + (3,)
            x = np.arange(6.).reshape(shape)
            for group, dtype in ((self.real, float), (self.complex, complex)):
                for dims in ([0], [rank+1], [1, 1], list(range(1, rank+2))):
                    out = np.full(shape, 91., dtype=dtype, order='F')
                    result = getattr(group, f'softmax_axes_{rank}d')(x, dims, out={'value': out})
                    self.assertEqual(result.status, 1)
                    np.testing.assert_array_equal(out, 91.)
                extents = {f'o{i}': n for i, n in enumerate(shape, 1)}
                logs = np.full(shape, 91., order='F')
                signs = np.full(shape, 92., dtype=dtype, order='F')
                result = getattr(group, f'logsumexp_signed_keepdims_{rank}d')(
                    x, np.ones(shape), 1, list(range(1, rank+1)), **extents,
                    out={'logabs': logs, 'sign_value': signs})
                self.assertEqual(result.status, 3)
                np.testing.assert_array_equal(logs, 91.)
                np.testing.assert_array_equal(signs, 92.)
                result = getattr(group, f'logsumexp_keepdims_{rank}d')(
                    x, np.ones(shape), 2, np.array([], dtype=np.int32), **extents)
                self.assertEqual(result.status, 1)
            with self.assertRaises(ValueError):
                self.reductions.logsumexp(x, (0, -rank))
            with self.assertRaises(ValueError):
                self.reductions.softmax(x, out={'value': x})

    def test_existing_native_high_rank_regression(self):
        source = (ROOT / 'test/test_special_reductions_rank15.f90').read_text()
        source = source.replace('use scifort_special_reductions,',
                                'use scifort_special_reductions_high_rank,')
        path = self.folder / 'native-high-rank-regression.f90'
        path.write_text(source)
        exe = self.folder / 'native-high-rank-regression.exe'
        includes = [a for p in self.includes for a in ('-I', p)]
        base.run([self.compiler, *self.flags, *includes, '-J', self.folder,
                  path, *self.links, '-o', exe], cwd=self.folder)
        self.assertIn('passed', base.run([exe], env=self.environment))


    def test_existing_native_high_rank_weighted_regression(self):
        source = (ROOT / 'test/test_special_reductions_rank15_weighted.f90').read_text()
        names = 'logsumexp, logsumexp_keepdims, &\n        logsumexp_signed, logsumexp_signed_keepdims'
        source = source.replace('use scifort_special_reductions, only : ' + names,
            'use scifort_special_reductions_high_rank_weighted_6_10, only : ' + names +
            '\n    use scifort_special_reductions_high_rank_weighted_11_15, only : ' + names +
            '\n    use scifort_special_reductions_low, only : logsumexp' +
            '\n    use scifort_special_reductions_high_rank, only : logsumexp')
        path = self.folder / 'native-high-rank-weighted-regression.f90'
        path.write_text(source)
        exe = self.folder / 'native-high-rank-weighted-regression.exe'
        includes = [a for p in self.includes for a in ('-I', p)]
        base.run([self.compiler, *self.flags, *includes, '-J', self.folder,
                  path, *self.links, '-o', exe], cwd=self.folder)
        self.assertIn('passed', base.run([exe], env=self.environment))
