# SPDX-License-Identifier: MIT
"""Focused native/C/C++/Python checks for elementary, KS and paired-beta transport."""
import ctypes as C
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest

import numpy as np
from scipy import special

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'bindings/python'))
from build_library import PLAN, run_compiler
from scifort import _generated

CASES = {
    'agm': (2., 3.), 'cbrt': (-8.,), 'cosdg': (35.,), 'cosm1': (.01,),
    'cotdg': (35.,), 'diric': (.4, 5.), 'exp10': (.3,), 'exp2': (.3,),
    'huber': (2., 3.), 'pseudo_huber': (2., 3.), 'radian': (35., 12., 10.),
    'round': (2.5,), 'sinc': (.3,), 'sindg': (35.,), 'tandg': (35.,),
    'kolmogi': (.3,), 'kolmogorov': (.8,), 'smirnov': (5., .3),
    'smirnovi': (5., .3), 'tklmbda': (.5, .25),
}


def run(command, **kwargs):
    result = subprocess.run(list(map(str, command)), capture_output=True, text=True, **kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


class ElementaryStatisticalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.compiler = shutil.which(os.environ.get('FC', 'gfortran'))
        if not cls.compiler:
            raise unittest.SkipTest('gfortran required')
        checked = os.environ.get('SCIFORT_ELEMENTARY_CHECKED', '1') != '0'
        cls.folder = ROOT / 'build' / ('elementary-statistical-checked' if checked
                                      else 'elementary-statistical-optimized')
        cls.folder.mkdir(exist_ok=True)
        cls.flags = (['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv'] if checked
                     else ['-O3'])
        cls.flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
        groups = ('elementary', 'statistical_legacy', 'beta_pairs')
        needed = set()

        def visit(source):
            if source in needed:
                return
            needed.add(source)
            for dependency in PLAN['dependencies'][source]:
                visit(dependency)

        for group in groups:
            visit(f'src/c_api/generated/{group}_generated.f90')
        sources = [ROOT / source for source in PLAN['sources'] if source in needed]
        suffix = '.dll' if os.name == 'nt' else ('.dylib' if sys.platform == 'darwin' else '.so')
        cls.path = cls.folder / ('elementary_statistical' + suffix)
        run_compiler(cls.compiler, [*cls.flags, '-shared', '-fPIC', '-J', cls.folder,
                                   '-I', cls.folder, *sources, '-o', cls.path],
                     cwd=cls.folder, staging=cls.folder)
        cls.directories = [cls.folder, Path(cls.compiler).parent]
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in cls.directories]
            cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.environment = dict(os.environ,
            PATH=os.pathsep.join(map(str, cls.directories)) + os.pathsep + os.environ.get('PATH', ''))
        cls.library = C.CDLL(str(cls.path))
        cls.elementary = _generated.Elementary(cls.library)
        cls.legacy = _generated.Statistical_legacy(cls.library)
        cls.pairs = _generated.Beta_pairs(cls.library)
        cls.source_count = len(sources)

    def group(self, name):
        return self.elementary if name in list(CASES)[:15] else self.legacy

    def reference(self, name, args):
        if name == 'sinc':
            return np.sinc(*args)
        return getattr(special, name)(*args)

    def test_all_scalar_bulk_elementwise_and_empty_paths(self):
        for name, args in CASES.items():
            with self.subTest(name=name):
                method = getattr(self.group(name), name)
                expected = self.reference(name, args)
                np.testing.assert_allclose(method(*args), expected, rtol=2e-12, atol=3e-15)
                first = np.full((2, 3), args[0])
                bulk = method(first, *args[1:])
                np.testing.assert_allclose(bulk, expected, rtol=2e-12, atol=3e-15)
                np.testing.assert_equal(bulk, np.full((2, 3), method(*args)))
                if len(args) > 1:
                    arrays = [np.full((2, 1), args[0])]
                    arrays += [np.full((1, 3), a) for a in args[1:]]
                    np.testing.assert_equal(method(*arrays), bulk)
                self.assertEqual(method(np.empty((0, 3)), *args[1:]).shape, (0, 3))

    def test_integer_conversion_guards_and_mixed_validity(self):
        bad = np.array([0., -1., 2.5, np.nan, np.inf, -np.inf, 2.**31, 1e100])
        for name in ('diric', 'smirnov', 'smirnovi'):
            method = getattr(self.group(name), name)
            values = method(.4, bad) if name == 'diric' else method(bad, .4)
            self.assertTrue(np.isnan(values).all())
        n = np.array([1., 2., 5., 24., 100.])
        np.testing.assert_allclose(self.elementary.diric(.4, n), special.diric(.4, n),
                                   rtol=3e-14, atol=3e-15)
        for name in ('smirnov', 'smirnovi'):
            np.testing.assert_allclose(getattr(self.legacy, name)(n, .3),
                                       getattr(special, name)(n, .3), rtol=2e-12, atol=3e-15)

    def test_endpoints_nonfinite_and_native_compatibility(self):
        np.testing.assert_equal(self.elementary.round([-.5, .5, 1.5, 2.5, -1.5]),
                                [0., 0., 2., 2., -2.])
        self.assertEqual(self.elementary.sinc(0.), 1.)
        np.testing.assert_equal(self.elementary.sindg([0., 90., 180., 270.]), [0., 1., 0., -1.])
        np.testing.assert_equal(self.elementary.cosdg([0., 90., 180., 270.]), [1., 0., -1., 0.])
        np.testing.assert_equal(self.elementary.cbrt([-np.inf, 0., np.inf]), [-np.inf, 0., np.inf])
        self.assertTrue(np.isnan(self.elementary.agm(-1., 1.)))
        self.assertTrue(np.isinf(self.elementary.huber(-1., 2.)))
        self.assertTrue(np.isinf(self.elementary.pseudo_huber(-1., 2.)))
        self.assertEqual(self.elementary.pseudo_huber(0., np.nan), 0.)
        for method in (self.elementary.cosdg, self.elementary.sindg,
                       self.elementary.tandg, self.elementary.cotdg):
            self.assertTrue(np.isnan(method([np.nan, np.inf])).all())
        self.assertEqual(self.legacy.kolmogorov(-1.), 1.)
        self.assertTrue(np.isnan(self.legacy.kolmogi(-.1)))
        self.assertTrue(np.isnan(self.legacy.smirnov(5., -.1)))
        np.testing.assert_equal(self.legacy.smirnovi(5., [0., 1.]), [1., 0.])
        self.assertTrue(np.isnan(self.legacy.tklmbda(0., np.inf)))
        p = np.array([1e-10, .01, .5, .99])
        np.testing.assert_allclose(self.legacy.kolmogorov(self.legacy.kolmogi(p)), p,
                                   rtol=2e-12, atol=1e-16)

    def test_beta_pairs_values_inverse_tails_and_pointwise_errors(self):
        a = np.array([2., 2.5, 1., 20., 2.])
        b = np.array([3., 3.5, 2., 3., 3.])
        x = np.array([.2, .4, 1., 1e-30, 0.])
        y = np.array([.8, .6, 1e-30, 1., 1.])
        result = self.pairs.incomplete_beta_xy_array(a, b, x, y)
        self.assertEqual(result.status, 0)
        outputs = result.outputs
        np.testing.assert_allclose(outputs['p'], special.betainc(a, b, x), rtol=3e-12, atol=1e-15)
        # Swapping shapes/coordinates preserves tiny q when x rounds to one.
        np.testing.assert_allclose(outputs['q'], special.betainc(b, a, y), rtol=3e-12, atol=0.)
        np.testing.assert_allclose(outputs['p'] + outputs['q'], 1., atol=2e-15)
        self.assertAlmostEqual(outputs['logq'][2], 2 * np.log(1e-30), places=12)
        # The leading beta-integral term is accurate to O(x) in this tiny tail.
        np.testing.assert_allclose(outputs['logp'][3],
            20 * np.log(1e-30) - np.log(20) - special.betaln(20, 3), rtol=0, atol=3e-13)
        self.assertTrue(np.isneginf(outputs['logp'][-1]))
        for i in range(len(a)):
            scalar = self.pairs.incomplete_beta_xy(a[i], b[i], x[i], y[i])
            for key in outputs:
                np.testing.assert_equal(scalar.outputs[key], outputs[key][i])
        p = np.array([0., .01, .5, 1., 1.])
        q = np.array([1., .99, .5, 1e-30, 0.])
        inverse = self.pairs.beta_inverse_xy_array(a, b, p, q)
        self.assertEqual(inverse.status, 0)
        reference_x = np.where(p <= q, special.betaincinv(a, b, p),
                               1 - special.betaincinv(b, a, q))
        reference_y = np.where(q <= p, special.betaincinv(b, a, q),
                               1 - special.betaincinv(a, b, p))
        np.testing.assert_allclose(inverse.outputs['x'], reference_x,
                                   rtol=2e-12, atol=2e-14)
        np.testing.assert_allclose(inverse.outputs['y'], reference_y,
                                   rtol=2e-12, atol=2e-14)
        np.testing.assert_allclose(inverse.outputs['y'][3], reference_y[3], rtol=3e-12, atol=0.)
        self.assertGreater(inverse.outputs['y'][3], 0.)
        for i in range(len(a)):
            scalar = self.pairs.beta_inverse_xy(a[i], b[i], p[i], q[i])
            for key in inverse.outputs:
                np.testing.assert_equal(scalar.outputs[key], inverse.outputs[key][i])
        for name in ('incomplete_beta_xy', 'beta_inverse_xy'):
            for args in ((-1., 2., .2, .8), (1., np.inf, .2, .8),
                         (1., 2., -.1, 1.1), (1., 2., .2, .7), (1., 2., np.nan, .8)):
                r = getattr(self.pairs, name)(*args)
                self.assertEqual(r.status, 0)
                self.assertTrue(all(np.isnan(v) for v in r.outputs.values()))
            self.assertEqual(getattr(self.pairs, name + '_array')(*([[]] * 4)).status, 0)
            mixed = getattr(self.pairs, name + '_array')(
                [-1., 2.], [3., 3.], [.2, .2], [.8, .8])
            self.assertEqual(mixed.status, 0)
            for values in mixed.outputs.values():
                self.assertTrue(np.isnan(values[0]))
                self.assertTrue(np.isfinite(values[1]))

    def test_caller_buffers_shapes_aliases_and_raw_c(self):
        x = np.array([.2, .4, .6])
        out = np.empty(3)
        self.assertIs(self.elementary.sinc(x, out=out), out)
        with self.assertRaises(ValueError):
            self.elementary.sinc(x, out=x)
        with self.assertRaises(TypeError):
            self.elementary.sinc(x, out=np.empty(3, dtype=np.float32))
        with self.assertRaises(ValueError):
            self.elementary.agm(np.ones(2), np.ones(3))
        args = [np.full(3, 2.), np.full(3, 3.), x, 1-x]
        outputs = {k: np.empty(3) for k in ('p', 'q', 'logp', 'logq')}
        result = self.pairs.incomplete_beta_xy_array(*args, out=outputs)
        for k, v in outputs.items():
            self.assertIs(result.outputs[k], v)
        with self.assertRaises(ValueError):
            self.pairs.incomplete_beta_xy_array(*args[:-1], [.5])
        with self.assertRaises(ValueError):
            self.pairs.incomplete_beta_xy_array(*args, out=dict(outputs, p=x))
        fn = self.library.scifort_sinc_vec_f64
        fn.argtypes = [C.c_size_t, C.c_void_p, C.c_void_p, C.POINTER(C.c_int)]
        status = C.c_int(-1)
        fn(1, None, out.ctypes.data, C.byref(status))
        self.assertEqual(status.value, 1)

    def test_native_c_cpp_and_existing_native_regressions(self):
        exe = self.folder / 'native-elementary-statistical.exe'
        run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
             ROOT / 'test/test_elementary_statistical_c_api.f90', self.path, '-o', exe],
            cwd=self.folder)
        self.assertIn('PASS', run([exe], env=self.environment))
        for driver, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            compiler = Path(self.compiler).with_name(driver + ('.exe' if os.name == 'nt' else ''))
            exe = self.folder / (driver.replace('+', 'p') + '-elementary-statistical.exe')
            run([compiler, '-std=' + standard, '-Wall', '-Wextra', '-Werror',
                 '-I', ROOT / 'include', ROOT / 'bindings/python/tests/fixtures/elementary_statistical_c_client.c',
                 self.path, '-lm', '-o', exe], cwd=self.folder)
            self.assertIn('PASS', run([exe], env=self.environment))
        # This regression imports the umbrella solely for these scalar names.
        source = (ROOT / 'test/test_special_statistical_legacy.f90').read_text()
        source = source.replace('use scifort_special, only : dp,',
                                'use scifort_kinds, only : dp\n    use scifort_special_statistical_legacy, only :')
        shim = self.folder / 'statistical_legacy_regression.f90'
        shim.write_text(source)
        exe = self.folder / 'statistical-legacy-regression.exe'
        run([self.compiler, *self.flags, '-I', self.folder, '-J', self.folder,
             shim, self.path, '-o', exe], cwd=self.folder)
        self.assertIn('passed', run([exe], env=self.environment))


if __name__ == '__main__':
    unittest.main(verbosity=2)
