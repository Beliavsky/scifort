# SPDX-License-Identifier: MIT
"""AAA value ownership, partial results, diagnostic channels and native agreement."""
import os
import re
import shutil
import unittest
import warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.interpolate import AAA as ReferenceAAA
from scifort import _generated
from scifort.interpolate import Interpolation, AAA_GROUPS
import test_quadrature_c_api as fixture

GROUPS = ('interpolate_polynomial_ownership',)+AAA_GROUPS


class AAATests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = os.environ.get('AAA_BUILD_LABEL', 'aaa-c-api')

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.groups = {g: getattr(_generated, g.capitalize())(cls.library) for g in GROUPS}
        cls.api = Interpolation(cls.groups)

    def near(self, actual, expected, tolerance=3e-10):
        np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=tolerance)

    def test_all_constructor_and_query_overloads(self):
        x = np.linspace(-1., 1., 31)
        for complex_x in (False, True):
            for complex_y in (False, True):
                sites = x+.1j*np.sin(3*x) if complex_x else x
                samples = sites/(1+sites*sites)
                if complex_y:
                    samples = samples.astype(np.complex128)+.2j
                else:
                    samples = samples.real
                # Complex-coordinate real samples need more terms; retain a
                # fully interpolating native representation without cleanup.
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', RuntimeWarning)
                    with self.api.aaa(sites, samples, clean_up=False) as p:
                        self.assertTrue(p.valid)
                        self.near(p(sites), samples, 3e-9)
                        self.assertEqual(np.iscomplexobj(p.support_points), complex_x or complex_y)
                        for query in (np.array([-.8, -.3, .6]), np.array([-.8, -.3, .6])+.04j):
                            scalar_name = 'value_complex' if np.iscomplexobj(query) else 'value_real'
                            raw = self.groups['interpolate_'+p._label]
                            for q in query:
                                r = getattr(raw, scalar_name)(p._handle, q)
                                self.assertEqual((r.status, r.outputs['native_code']), (0, 0))
                                self.near(r.outputs['values'], p(q), 3e-9)
                        self.near(p(p.support_points), p.support_values, 3e-12)
                        self.assertEqual(len(p.weights), len(p.support_points))
                        self.assertGreaterEqual(len(p.errors), len(p.support_points))
        for values in (x.astype('>f8'), np.repeat(x, 2)[::2]):
            with self.api.aaa(values, values) as p:
                self.near(p(x), x)

    def test_analytic_spectra_and_scipy_reference(self):
        x = np.linspace(-2, 2, 61)
        y = x/(1+x*x)
        with self.api.aaa(x, y) as p:
            self.assertTrue(p.converged)
            self.assertEqual((p.fit_status, p.cleanup_status, p.construction_status), (0, 0, 0))
            q = np.array([[-1.4, -.2], [.3, 1.7]])
            self.near(p(q), q/(1+q*q))
            self.near(p(q), ReferenceAAA(x, y)(q))
            poles = p.poles()
            self.near(poles[np.argsort(poles.imag)], np.array([-1j, 1j]), 3e-9)
            self.near(p.roots(), [0.], 3e-9)
            self.near(p.residues(), [.5, .5], 3e-9)
            self.assertLess(p.max_error, 3e-11)
        x = np.linspace(-1, 1, 37)+.05j
        pole, root = 1.5-.5j, .2+.1j
        with self.api.aaa(x, (x-root)/(x-pole)) as p:
            self.near(p.poles(), [pole], 3e-9)
            self.near(p.roots(), [root], 3e-9)
            self.near(p.residues(), [pole-root], 3e-9)

    def test_partial_query_arrays_nan_infinity_and_empty(self):
        x = np.linspace(-1, 1, 23)
        for y in (x/(1+x*x), x/(1+x*x)+.2j):
            with self.api.aaa(x, y, clean_up=False) as p:
                q = np.array([.2, np.nan, .4])
                values, code = p(q, return_status=True)
                self.assertEqual(code, 1)
                self.assertTrue(np.isnan(values[1]))
                self.near(values[[0, 2]], p(q[[0, 2]]))
                with self.assertWarns(RuntimeWarning):
                    warned = p(q)
                self.near(warned[[0, 2]], values[[0, 2]])
                self.assertEqual(p(np.empty((2, 0))).shape, (2, 0))
                self.assertEqual(p(np.empty((0, 2), complex)).shape, (0, 2))
                value, code = p(np.inf, return_status=True)
                self.assertIn(code, (0, 3))
                if code == 3:
                    self.assertTrue(np.isnan(value))
                raw = self.groups['interpolate_'+p._label]
                probe = raw.values_real(p._handle, q)
                self.assertEqual(probe.status, 9)
                self.assertEqual(probe.outputs['used_values1'], 3)
                probe = raw.values_real(p._handle, q, n_values1=3)
                self.assertEqual((probe.status, probe.outputs['native_code']), (0, 1))

    def test_unconverged_models_and_failure_preservation(self):
        x = np.linspace(-1, 1, 37)
        with self.assertWarns(RuntimeWarning):
            p = self.api.aaa(x, np.sin(7*x), max_terms=2, rtol=0, clean_up=False)
        with p:
            self.assertTrue(p.valid)
            self.assertFalse(p.converged)
            self.assertEqual((p.construction_status, p.fit_status), (2, 2))
            before = p([.1, .4])
            raw = self.groups['interpolate_aaa']
            for sites, values, options in (([], [], {}), ([np.nan], [1.], {}),
                                          ([0.], [np.inf], {}), ([0., 1.], [1.], {}),
                                          ([0., 1.], [1., 2.], dict(rtol=-1)),
                                          ([0., 1.], [1., 2.], dict(max_terms=0))):
                result = raw.rr(sites, values, destination=p._handle, **options)
                self.assertEqual((result.status, result.outputs['native_code']), (1, 1))
                self.near(p([.1, .4]), before)
            count, code = p.clean_up(-1, return_status=True)
            self.assertEqual((count, code, p.cleanup_status), (0, 1, 1))
            self.near(p([.1, .4]), before)
            with self.assertRaises(ValueError):
                p.clean_up(np.nan)
            self.assertEqual(p.cleanup_status, 1)
            self.assertEqual(p.clean_up(0), 0)
            self.assertEqual(p.cleanup_status, 0)

    def test_filtered_samples_copied_fields_and_undefined_roots(self):
        x = np.array([1., 0., 1., -.5, .5])
        y = np.array([2., 1., 99., np.nan, 1.5])
        with self.api.aaa(x, y) as p:
            x[:] = 99
            y[:] = 88
            self.near(p([0, .5, 1]), [1, 1.5, 2])
            support = p.support_points
            samples = p.support_values
            weights = p.weights
            support[:] = -22
            samples[:] = -33
            weights[:] = 0
            self.near(p([0, .5, 1]), [1, 1.5, 2])
        for y in (np.zeros(9), np.zeros(9, complex)):
            with self.api.aaa(np.linspace(0, 1, 9), y) as p:
                roots, code = p.roots(return_status=True)
                self.assertEqual((len(roots), code), (0, 6))
                with self.assertRaises(ValueError):
                    p.roots()
                self.assertEqual(len(p.poles()), 0)
                self.assertEqual(len(p.residues()), 0)

    def test_cleanup_mutation_and_lifetimes(self):
        x = np.linspace(-2, 2, 101)
        y = 1/(x+3)+1e-10/(x-.3)
        with self.assertWarns(RuntimeWarning):
            automatic = self.api.aaa(x, y, rtol=1e-14, clean_up_tol=1e-6)
        with automatic:
            self.assertTrue(automatic.valid)
            self.assertFalse(automatic.converged)
            self.assertEqual((automatic.construction_status, automatic.fit_status), (2, 2))
            self.assertEqual(automatic.cleanup_status, 0)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            with self.api.aaa(x, y, rtol=1e-14, clean_up=False) as p:
                n = len(p.support_points)
                count = p.clean_up(1e-6)
                self.assertGreaterEqual(count, 1)
                self.assertLess(len(p.support_points), n)
                self.assertEqual(p.cleanup_status, 0)
                self.assertGreater(p.max_error, 0)
                with ThreadPoolExecutor(max_workers=4) as pool:
                    values = list(pool.map(lambda q:p(q), np.linspace(-.8, .8, 12)))
                self.near(values, p(np.linspace(-.8, .8, 12)))
        self.assertFalse(p.valid)
        with self.assertRaises(ValueError):
            p(.2)

    def test_native_provider_programs(self):
        for stem in ('test_interpolate_aaa', 'test_interpolate_aaa_large'):
            source = fixture.ROOT/('test/'+stem+'.f90')
            exe = self.folder/(stem+'.exe')
            fixture.run([self.compiler, *self.flags, '-I', self.folder, source,
                         *self.objects, '-o', exe], cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)

    def test_strict_c_cpp_status_and_buffer_contracts(self):
        headers = '\n'.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text()
                            for g in GROUPS)

        def call(name, **override):
            symbol = 'scifort_'+name
            parameters = re.findall(r'\barg_(\w+)\b', re.search(
                r'void '+symbol+r'\(([^;]+)\);', headers)[1])
            values = dict(handle='&p', status='&status', native_code='&code', destination='p',
                n_x1='9', n_y1='9', x='x', y='y', has_rtol='0', rtol='0.',
                has_max_terms='0', max_terms='100', has_clean_up='1', clean_up='0',
                has_clean_up_tol='0', clean_up_tol='0.', self='p', q='.2', n_q1='3',
                values='v', n_values1='8', used_values1='&used',
                has_cleanup_tol='1', cleanup_tol='-1.')
            values.update(override)
            return symbol+'('+','.join(values[p] for p in parameters)+');'

        client = '\n'.join([*['#include "scifort_generated_'+g+'.h"' for g in GROUPS],
            '#include <math.h>', 'int main(void){void *p=0;int status=-1,code=-1,used=-1,flag=-1,count=-1;',
            'double x[9],y[9],v[32],q[3]={.2,NAN,.4},cq[2]={.2,.3};',
            'for(int i=0;i<9;i++){x[i]=-.8+.2*i;y[i]=x[i]/(1+x[i]*x[i]);}',
            call('interpolate_aaa_real_create'), 'if(status||!p)return 1;',
            call('interpolate_aaa_rr'), 'if(status||code)return 2;',
            call('interpolate_aaa_real_valid', values='&flag'), 'if(status||!flag)return 3;',
            call('interpolate_aaa_real_value_real'),
            'if(status||code||fabs(v[0]-.2/1.04)>1e-10)return 4;',
            call('interpolate_aaa_real_value_complex', q='cq'), 'if(status||code)return 5;',
            call('interpolate_aaa_real_values_real', q='q', n_values1='3'),
            'if(status||code!=1||used!=3||!isnan(v[1])||fabs(v[2]-.4/1.16)>1e-10)return 6;',
            call('interpolate_aaa_real_clean_up', values='&count'),
            'if(status||code!=1||count)return 7;',
            call('interpolate_aaa_real_cleanup_status', values='&flag'),
            'if(status||flag!=1)return 8;',
            call('interpolate_aaa_rr', n_x1='0', n_y1='0'),
            'if(status!=1||code!=1)return 9;',
            call('interpolate_aaa_real_value_real'),
            'if(status||code||fabs(v[0]-.2/1.04)>1e-10)return 10;',
            call('interpolate_aaa_real_poles', n_values1='0'),
            'if(status!=9||used!=2)return 11;',
            call('interpolate_aaa_real_poles'), 'if(status||code||used!=2)return 12;',
            call('interpolate_aaa_real_destroy'), 'return status||p;}'])+'\n'
        source = self.folder/'aaa_client.c'
        source.write_text(client, encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            if not shutil.which(compiler):
                self.skipTest(compiler+' required')
            exe = self.folder/(compiler+'_aaa_client.exe')
            fixture.run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', fixture.ROOT/'include', source, self.path, '-o', exe],
                        cwd=self.folder)
            fixture.run([exe], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
