# SPDX-License-Identifier: MIT
"""Distribution special helpers: numerical contracts and foreign calling forms."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np
from scipy import optimize, special, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import Scifort
from test_multivariate_t import run
from distribution_special_cases import CASES

ROOT = Path(__file__).resolve().parents[3]
INTEGER_ARGUMENTS = {n: (1,) for n in ('bdtr', 'bdtrc', 'bdtri')}
INTEGER_ARGUMENTS.update({n: (0, 1) for n in ('nbdtr', 'nbdtrc', 'nbdtri')})


def tolerance(name):
    # Native noncentral CDF/inverse budgets are looser than beta/gamma kernels.
    if name == 'nctdtr':
        return 3e-9, 5e-10
    if name == 'nctdtridf':
        return 3e-8, 2e-8
    if name == 'nctdtrinc':
        return 1e-8, 2e-8
    if name == 'nctdtrit':
        return 2e-8, 2e-8
    if name.startswith(('ncf', 'chndtr')):
        return (1e-9, 3e-9) if name not in ('ncfdtr', 'chndtr') else (2e-12, 5e-12)
    if name in ('bdtr', 'bdtrc', 'nbdtr', 'nbdtrc', 'pdtr', 'pdtrc',
                'chdtr', 'chdtrc', 'fdtr', 'fdtrc', 'gdtr', 'gdtrc', 'stdtr'):
        return 3e-13, 3e-15
    if name in ('bdtrik', 'bdtrin', 'btdtria', 'btdtrib', 'chdtriv', 'fdtridfd',
                'gdtrib', 'nbdtrik', 'nbdtrin', 'pdtrik', 'stdtridf'):
        return 3e-11, 3e-12
    return 5e-12, 5e-14


def reference(name, args):
    """Independent references for the fixed, reviewed ordinary fixtures."""
    # Some SciPy 1.15.3 legacy noncentral parameter inverses have errors
    # larger than the native budget. Solve the stats CDF near these known
    # fixture roots; branch selection is checked separately below.
    if name == 'ncfdtridfd':
        dfn, p, nc, f = args
        return optimize.brentq(lambda dfd: stats.ncf.cdf(f, dfn, dfd, nc)-p, 9., 11.)
    if name == 'ncfdtridfn':
        p, dfd, nc, f = args
        return optimize.brentq(lambda dfn: stats.ncf.cdf(f, dfn, dfd, nc)-p, 4., 6.)
    if name == 'ncfdtrinc':
        dfn, dfd, p, f = args
        return optimize.brentq(lambda nc: stats.ncf.cdf(f, dfn, dfd, nc)-p, 1., 3.)
    if name == 'nctdtridf':
        p, nc, t = args
        return optimize.brentq(lambda df: stats.nct.cdf(t, df, nc)-p, 7., 9.)
    if name == 'nctdtrinc':
        df, p, t = args
        return optimize.brentq(lambda nc: stats.nct.cdf(t, df, nc)-p, 1., 1.5)
    if name == 'nctdtrit':
        df, nc, p = args
        return stats.nct.ppf(p, df, nc)
    values = [int(v) if j in INTEGER_ARGUMENTS.get(name, ()) else v
              for j,v in enumerate(args)]
    if name in ('bdtr', 'bdtrc', 'bdtri', 'pdtr', 'pdtrc', 'pdtri'):
        # These forward/count-to-probability methods explicitly floor k.
        values[0] = int(np.floor(values[0]))
    return getattr(special, name)(*values)


class DistributionSpecialTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_ordinary_references(self):
        self.assertEqual(len(CASES), 47)
        for _, _, api in self.builds:
            self.assertTrue(set(CASES).issubset(api.special._specs))
            for name, args in CASES.items():
                with self.subTest(name=name):
                    actual = getattr(api.special, name)(*args)
                    self.assertIsInstance(actual, float)
                    expected = reference(name, args)
                    np.testing.assert_allclose(actual, expected,
                                               rtol=tolerance(name)[0], atol=tolerance(name)[1])

    def test_bulk_broadcasting_and_outputs(self):
        for _, _, api in self.builds:
            for name, args in CASES.items():
                with self.subTest(name=name):
                    fn = getattr(api.special, name)
                    first = np.array([args[0], args[0]+1 if 0 in INTEGER_ARGUMENTS.get(name, ())
                                      else args[0]*1.05])
                    np.testing.assert_array_equal(fn(first, *args[1:]),
                                                  [fn(v, *args[1:]) for v in first])
                    # Every parameter varies independently across a separate row.
                    rows = np.tile(args, (len(args)+1, 1))
                    for j, value in enumerate(args):
                        rows[j+1, j] = value+1 if j in INTEGER_ARGUMENTS.get(name, ()) else value+.01
                    inputs = [rows[:, j, None] for j in range(len(args))]
                    inputs[0] = np.broadcast_to(inputs[0], (len(rows), 2))
                    actual = fn(*inputs)
                    expected = np.repeat([[fn(*row)] for row in rows], 2, axis=1)
                    np.testing.assert_array_equal(actual, expected)
                    out = np.empty((len(rows), 1))
                    self.assertIs(fn(*[a[:, :1] for a in inputs], out=out), out)
                    np.testing.assert_array_equal(out, expected[:, :1])

    def test_nan_and_integer_count_guards(self):
        for _, _, api in self.builds:
            for name, args in CASES.items():
                fn = getattr(api.special, name)
                for j in range(len(args)):
                    with self.subTest(name=name, argument=j):
                        values = list(args); values[j] = np.nan
                        self.assertTrue(np.isnan(fn(*values)))
                        values[j] = [args[j], np.nan]
                        actual = fn(*values)
                        self.assertTrue(np.isnan(actual[1]))
                        self.assertEqual(actual[0], fn(*args))
                for j in INTEGER_ARGUMENTS.get(name, ()):
                    for bad in (-1., .5, np.nan, np.inf, -np.inf, 2147483648., 1e100):
                        values = list(args); values[j] = bad
                        self.assertTrue(np.isnan(fn(*values)), (name, j, bad))

    def test_endpoints_and_large_count_flooring(self):
        checks = [
            ('pdtr', (np.inf, 3.), 1.), ('pdtrc', (np.inf, 3.), 0.),
            ('pdtr', (np.inf, np.inf), np.nan), ('pdtri', (2., 1.), 0.),
            ('pdtri', (2., 0.), np.inf), ('stdtrit', (3., 0.), -np.inf),
            ('stdtrit', (3., 1.), np.inf), ('nctdtrit', (8., 1.25, 0.), -np.inf),
            ('nctdtrit', (8., 1.25, 1.), np.inf), ('chdtri', (3., 0.), np.inf),
            ('chdtri', (3., 1.), 0.), ('btdtria', (0., 2.5, .4), np.inf),
            ('btdtrib', (2.5, 0., .4), 0.), ('btdtrib', (2.5, 1., .4), np.inf),
            ('chndtridf', (5., 0., 2.), np.inf), ('nctdtrinc', (8., 0., .5), np.inf),
            ('nctdtrinc', (8., 1., .5), -np.inf), ('nrdtrisd', (0., .5, 1.), np.nan),
            ('bdtr', (1e10, 5., .3), np.nan), ('bdtrc', (1e10, 5., .3), np.nan),
            ('bdtri', (1e10, 5., .3), np.nan), ('pdtr', (1e10, 0.), 1.),
            ('pdtrc', (1e10, 0.), 0.), ('pdtri', (1e10, 1.), 0.),
            ('bdtr', (2147483647.75, 2147483647., .3), 1.),
            ('bdtrc', (2147483647.75, 2147483647., .3), 0.),
        ]
        for _, _, api in self.builds:
            for name, args, expected in checks:
                with self.subTest(name=name, args=args):
                    np.testing.assert_equal(getattr(api.special, name)(*args), expected)
            x = [-2., 0., 2.]
            np.testing.assert_allclose(api.special.stdtr(np.inf, x), special.ndtr(x),
                                       rtol=2e-15, atol=2e-16)
            np.testing.assert_allclose(api.special.stdtrit(np.inf, [.1, .5, .9]),
                                       special.ndtri([.1, .5, .9]), rtol=2e-15, atol=2e-15)

    def test_probability_identities_and_tails(self):
        for _, _, api in self.builds:
            h = api.special
            for cdf, sf, args in [('bdtr', 'bdtrc', (2.2, 5., .3)),
                                 ('nbdtr', 'nbdtrc', (2., 3., .4)),
                                 ('pdtr', 'pdtrc', (2.2, 3.)),
                                 ('chdtr', 'chdtrc', (3., 2.)),
                                 ('fdtr', 'fdtrc', (3., 4., 2.)),
                                 ('gdtr', 'gdtrc', (2., 3., 4.))]:
                self.assertAlmostEqual(getattr(h, cdf)(*args)+getattr(h, sf)(*args), 1., delta=3e-15)
            for q in (1e-10, .1, .9, 1-1e-10):
                np.testing.assert_allclose(h.stdtr(2.5, h.stdtrit(2.5, q)), q, rtol=4e-11, atol=3e-16)
                np.testing.assert_allclose(h.chdtrc(3., h.chdtri(3., q)), q, rtol=4e-11, atol=3e-16)
            np.testing.assert_allclose(h.pdtrc(2., 1e-5), stats.poisson.sf(2, 1e-5), rtol=3e-14)
            np.testing.assert_allclose(h.fdtrc(3., 4., 1e8), stats.f.sf(1e8, 3., 4.), rtol=3e-13)

    def test_parameter_inverses_and_smallest_roots(self):
        for _, _, api in self.builds:
            h = api.special
            equations = {
                'bdtri': (lambda r: h.bdtr(2.2, 5., r), .7),
                'bdtrik': (lambda r: special.betaincc(r+1, 10-r, .4), .2),
                'bdtrin': (lambda r: special.betaincc(4., r-3, .4), .2),
                'btdtria': (lambda r: special.betainc(r, 2.5, .4), .3),
                'btdtrib': (lambda r: special.betainc(2.5, r, .4), .3),
                'chdtri': (lambda r: h.chdtrc(3., r), .7),
                'chdtriv': (lambda r: h.chdtr(r, 5.), .2),
                'fdtri': (lambda r: h.fdtr(3., 4., r), .7),
                'fdtridfd': (lambda r: h.fdtr(3., r, 1.5), .7),
                'gdtria': (lambda r: h.gdtr(r, 3., 4.), .7),
                'gdtrib': (lambda r: h.gdtr(2., r, 1.5), .7),
                'gdtrix': (lambda r: h.gdtr(2., 3., r), .7),
                'nbdtri': (lambda r: h.nbdtr(2., 3., r), .7),
                'nbdtrik': (lambda r: special.betainc(5., r+1, .4), .2),
                'nbdtrin': (lambda r: special.betainc(r, 4., .4), .2),
                'pdtri': (lambda r: h.pdtr(2.2, r), .7),
                'pdtrik': (lambda r: special.gammaincc(r+1, 5.), .2),
                'stdtrit': (lambda r: h.stdtr(3., r), .7),
                'stdtridf': (lambda r: h.stdtr(r, 2.), .9),
                'nrdtrimn': (lambda r: special.ndtr((3-r)/2), .1),
                'nrdtrisd': (lambda r: special.ndtr(1/r), .9),
            }
            for name, (equation, target) in equations.items():
                with self.subTest(name=name):
                    self.assertAlmostEqual(equation(getattr(h, name)(*CASES[name])), target, delta=3e-11)
            for name, forward, values, index in [
                ('chndtridf', h.chndtr, [5., 4., 2.], 1),
                ('chndtrinc', h.chndtr, [5., 4., 2.], 2),
                ('ncfdtridfd', h.ncfdtr, [5., 10., 2., 1.5], 1),
                ('ncfdtridfn', h.ncfdtr, [5., 10., 2., 1.5], 0),
                ('ncfdtrinc', h.ncfdtr, [5., 10., 2., 1.5], 2),
                ('nctdtridf', h.nctdtr, [8., 1.25, .5], 0),
                ('nctdtrinc', h.nctdtr, [8., 1.25, .5], 1),
            ]:
                with self.subTest(name=name):
                    root = getattr(h, name)(*CASES[name])
                    values[index] = root
                    target_index = {'chndtridf': 1, 'chndtrinc': 2, 'ncfdtridfd': 1,
                                    'ncfdtridfn': 0, 'ncfdtrinc': 2, 'nctdtridf': 0,
                                    'nctdtrinc': 1}[name]
                    self.assertAlmostEqual(forward(*values), CASES[name][target_index], delta=5e-10)
                    # Check the equation, independently of inverse conditioning.
                    independent = (stats.ncf.cdf(values[3], values[0], values[1], values[2])
                                   if forward.__name__ == 'ncfdtr' else
                                   getattr(special, forward.__name__)(*values))
                    np.testing.assert_allclose(forward(*values), independent,
                                               rtol=3e-9, atol=5e-10)
            p = h.ncfdtr(20., 5., 3., .8)
            smaller = h.ncfdtridfd(20., p, 3., .8)
            self.assertLess(smaller, 5.)
            self.assertGreater(smaller, 0.)
            self.assertAlmostEqual(h.ncfdtr(20., smaller, 3., .8), p, delta=3e-12)
            self.assertAlmostEqual(stats.ncf.cdf(.8, 20., smaller, 3.), p, delta=3e-10)
            p = h.fdtr(3., 4., 2.)
            self.assertAlmostEqual(h.fdtr(3., h.fdtridfd(3., p, 2.), 2.), p, delta=3e-12)

    def test_layout_empty_inputs_and_type_guards(self):
        for _, _, api in self.builds:
            # All methods use the same runtime; cover observation and inverse paths.
            for name in ('bdtr', 'gdtrib', 'nctdtrit'):
                fn = getattr(api.special, name); args = CASES[name]
                x = np.array([args[0], args[0]*1.05])
                strided = np.repeat(x, 2)[::2]; strided.flags.writeable = False
                np.testing.assert_array_equal(fn(strided, *args[1:]), fn(x, *args[1:]))
                np.testing.assert_array_equal(fn(x.astype('>f8'), *args[1:]), fn(x, *args[1:]))
                self.assertEqual(fn(np.empty((2, 0)), *args[1:]).shape, (2, 0))
                for bad in ([1+2j], ['x']):
                    with self.assertRaises(TypeError): fn(bad, *args[1:])
                for out in (x, np.empty(3), np.empty(2, dtype=np.float32), np.empty(4)[::2]):
                    with self.assertRaises((TypeError, ValueError)): fn(x, *args[1:], out=out)
                values = list(args); values[0] = [args[0]]*2; values[1] = [args[1]]*3
                with self.assertRaises(ValueError): fn(*values)

    def test_raw_c_buffer_length_and_status_contracts(self):
        for _, _, api in self.builds:
            for name, args in CASES.items():
                _, bulk, elementwise = api.special._functions[name]
                values = np.array([args[0], args[0]]); out = np.full(2, 77.)
                data = values.ctypes.data_as(C.c_void_p); output = out.ctypes.data_as(C.c_void_p)
                status = C.c_int(-9)
                for count in (2**31, C.c_size_t(-1).value):
                    bulk(count, data, *args[1:], output, C.byref(status))
                    self.assertEqual(status.value, 1)
                    elementwise(count, *([data]*len(args)), output, C.byref(status))
                    self.assertEqual(status.value, 1)
                    np.testing.assert_array_equal(out, [77., 77.])
                for first, last in ((None, output), (data, None)):
                    bulk(2, first, *args[1:], last, C.byref(status))
                    self.assertEqual(status.value, 1)
                bulk(0, None, *args[1:], None, C.byref(status))
                self.assertEqual(status.value, 0)
                parameters = list(args[1:]); parameters[-1] = np.nan
                bulk(2, data, *parameters, output, C.byref(status))
                self.assertEqual(status.value, 0)
                self.assertTrue(np.all(np.isnan(out)))

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='distribution-special-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy(); env['PATH'] = str(path.parent)+os.pathsep+env.get('PATH', '')
                flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                run([metadata['compiler_path'], *flags, '-I', path.parent,
                     ROOT/'test/test_distribution_special_c_api.f90', path, '-o', exe])
                run([exe], env=env)
                calls = []
                for name, args in CASES.items():
                    declarations = ','.join('a'+str(j)+'[1]={'+str(v)+'}' for j,v in enumerate(args))
                    scalars = ','.join('a'+str(j)+'[0]' for j in range(len(args)))
                    arrays = ','.join('a'+str(j) for j in range(len(args)))
                    calls += ['{ double '+declarations+',out[1],v; int st;',
                              'v=scifort_'+name+'_f64('+scalars+');',
                              'scifort_'+name+'_vec_f64(1,a0,'+','.join('a'+str(j)+'[0]' for j in range(1,len(args)))+',out,&st);',
                              'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 1;',
                              'scifort_'+name+'_elementwise_f64(1,'+arrays+',out,&st);',
                              'if(st || !(v==out[0] || (isnan(v)&&isnan(out[0])))) return 2; }']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'+
                                  '\n'.join(calls)+'\nreturn 0; }\n', encoding='ascii')
                for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I',
                         ROOT/'include', source, path, '-o', exe])
                    run([exe], env=env)


if __name__ == '__main__':
    unittest.main()
