# SPDX-License-Identifier: MIT
"""Core probability kernels: native/C transport and independent numerical checks."""
import ctypes as C
import os
import json
import types
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np
from scipy import special

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import PLAN, build
from scifort import Scifort, _generated
from test_multivariate_t import run

ROOT = Path(__file__).resolve().parents[3]
CASES = {
    'betainc': (2.5, 3.5, .4), 'betaincc': (2.5, 3.5, .4),
    'betaincinv': (2.5, 3.5, .3), 'betainccinv': (2.5, 3.5, .3),
    'gammainc': (2.5, 3.), 'gammaincc': (2.5, 3.),
    'gammaincinv': (2.5, .3), 'gammainccinv': (2.5, .3),
    'log_gammainc': (2.5, 3.), 'log_gammaincc': (2.5, 3.),
    'betaln': (2.5, 3.5), 'gammaln': (2.5,), 'digamma': (2.5,), 'psi': (2.5,),
    'ndtr': (.3,), 'ndtri': (.3,), 'log_ndtr': (-3.,), 'ndtri_exp': (-3.,),
    'expit': (.3,), 'logit': (.3,), 'log_expit': (-3.,), 'entr': (.3,),
    'rel_entr': (.3, .7), 'kl_div': (.3, .7),
}


def reference(name, args):
    if name.startswith('log_gamma'):
        return np.log(getattr(special, name[4:])(*args))
    return getattr(special, name)(*args)


class CoreProbabilitySpecialTests(unittest.TestCase):
    cases = CASES
    case_count = 24
    native_test = 'test/test_core_probability_special_c_api.f90'
    reference = staticmethod(reference)

    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran required')
        cls.builds = []
        # Optional focused mode reuses completed native libraries. Only these
        # forwarding/generated modules changed; native algorithms are unchanged.
        baseline_path = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        baselines = [baseline_path] if baseline_path else None
        if baselines is not None:
            if os.name != 'nt':
                raise ValueError('The focused DLL baseline mode is Windows-only')
            for baseline in baselines:
                baseline = Path(baseline).resolve()
                metadata = json.loads((baseline/'build.json').read_text())
                checked = '-fcheck=all' in metadata['flags']
                folder = ROOT/'build'/('core-probability-checked' if checked else 'core-probability-optimized')
                folder.mkdir(exist_ok=True)
                for module in baseline.glob('*.mod'):
                    shutil.copy2(module, folder/module.name)
                path = folder/'core_probability.dll'
                flags = ['-O0','-g','-fcheck=all','-fbacktrace'] if checked else ['-O3']
                flags += ['-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC']
                # Add newly required native modules absent from the baseline,
                # in the official dependency order, together with current adapters.
                needed = {source for module, source in PLAN['modules'].items()
                          if not (baseline/(module+'.mod')).exists()}
                needed.update({'src/c_api/distribution_special_bridge.f90',
                               'src/c_api/generated/distribution_special_generated.f90'})
                sources = [ROOT/source for source in PLAN['sources'] if source in needed]
                run([metadata['compiler_path'],*flags,'-I',folder,'-J',folder,
                     *sources,baseline/'scifort.dll','-o',path])
                cls._dll_handles = getattr(cls,'_dll_handles',[])
                for directory in [str(baseline), *metadata['dll_directories']]:
                    cls._dll_handles.append(os.add_dll_directory(directory))
                library = C.CDLL(str(path))
                api = types.SimpleNamespace(special=_generated.Special(library))
                metadata = dict(metadata, flags=flags, dll_directories=[str(baseline),*metadata['dll_directories']])
                cls.builds.append((path,metadata,api))
            return
        for checked in (True, False):
            path, metadata = build(checked=checked)
            cls.builds.append((path, metadata, Scifort(path, dll_directories=metadata['dll_directories'])))

    def test_reference_values_and_broadcasting(self):
        self.assertEqual(len(self.cases), self.case_count)
        for _, _, api in self.builds:
            self.assertTrue(set(self.cases).issubset(api.special._specs))
            for name, args in self.cases.items():
                with self.subTest(name=name):
                    fn = getattr(api.special, name)
                    rows = np.tile(args, (len(args)+1, 1))
                    for j in range(len(args)):
                        rows[j+1, j] += .01
                    expected = [self.reference(name, row) for row in rows]
                    actual = fn(*[rows[:, j] for j in range(len(args))])
                    np.testing.assert_allclose(actual, expected, rtol=3e-12, atol=3e-14)
                    np.testing.assert_array_equal(actual, [fn(*row) for row in rows])
                    first = np.array([args[0], args[0]+.01])
                    np.testing.assert_array_equal(fn(first, *args[1:]), [fn(v, *args[1:]) for v in first])
                    inputs = [rows[:, j, None] for j in range(len(args))]
                    inputs[0] = np.broadcast_to(inputs[0], (len(rows), 2))
                    out = np.empty((len(rows), 2))
                    self.assertIs(fn(*inputs, out=out), out)
                    np.testing.assert_array_equal(out, np.repeat(actual[:, None], 2, axis=1))
                    self.assertIsInstance(fn(*args), float)

    def test_endpoints_invalid_parameters_and_nan(self):
        checks = [
            ('betainc', (2.,3.,0.), 0.), ('betainc', (2.,3.,1.), 1.),
            ('betaincc', (2.,3.,0.), 1.), ('betaincc', (2.,3.,1.), 0.),
            ('betaincinv', (2.,3.,0.), 0.), ('betaincinv', (2.,3.,1.), 1.),
            ('betainccinv', (2.,3.,0.), 1.), ('betainccinv', (2.,3.,1.), 0.),
            ('gammainc', (0.,2.), 1.), ('gammaincc', (0.,2.), 0.),
            ('gammainc', (np.inf,2.), 0.), ('gammaincc', (np.inf,2.), 1.),
            ('gammainc', (2.,np.inf), 1.), ('gammaincc', (2.,np.inf), 0.),
            ('gammainc', (0.,0.), np.nan), ('gammainc', (np.inf,np.inf), np.nan),
            ('gammaincinv', (2.,0.), 0.), ('gammaincinv', (2.,1.), np.inf),
            ('gammainccinv', (2.,0.), np.inf), ('gammainccinv', (2.,1.), 0.),
            ('log_gammainc', (2.,0.), -np.inf), ('log_gammaincc', (2.,0.), 0.),
            ('log_gammainc', (2.,np.inf), 0.), ('log_gammaincc', (2.,np.inf), -np.inf),
            ('ndtri', (0.,), -np.inf), ('ndtri', (1.,), np.inf),
            ('ndtri_exp', (-np.inf,), -np.inf), ('ndtri_exp', (0.,), np.inf),
            ('logit', (0.,), -np.inf), ('logit', (1.,), np.inf),
            ('expit', (-np.inf,), 0.), ('expit', (np.inf,), 1.),
            ('log_expit', (-np.inf,), -np.inf), ('log_expit', (np.inf,), -0.),
            ('ndtr', (-np.inf,), 0.), ('ndtr', (np.inf,), 1.),
            ('log_ndtr', (-np.inf,), -np.inf), ('log_ndtr', (np.inf,), -0.),
            ('gammaln', (0.,), np.inf), ('gammaln', (-2.,), np.inf),
            ('gammaln', (-np.inf,), -np.inf), # Preserved native convention; differs from SciPy.
            ('digamma', (0.,), -np.inf), ('digamma', (-0.,), np.inf),
            ('digamma', (-2.,), np.nan), ('digamma', (np.inf,), np.inf),
            ('entr', (0.,), 0.), ('entr', (-1.,), -np.inf),
            ('rel_entr', (0.,0.), 0.), ('rel_entr', (1.,0.), np.inf),
            ('kl_div', (0.,2.), 2.), ('kl_div', (1.,0.), np.inf),
        ]
        invalid = {'betainc': (0.,2.,.3), 'betaincc': (2.,2.,1.1),
                   'betaincinv': (2.,2.,-.1), 'betainccinv': (np.inf,2.,.3),
                   'gammainc': (-1.,2.), 'gammaincc': (2.,-1.),
                   'gammaincinv': (0.,.3), 'gammainccinv': (2.,1.1),
                   'log_gammainc': (-1.,2.), 'log_gammaincc': (2.,-1.),
                   'ndtri': (-.1,), 'ndtri_exp': (.1,), 'logit': (1.1,)}
        for _, _, api in self.builds:
            for name, args, expected in checks:
                with self.subTest(name=name, args=args):
                    np.testing.assert_equal(getattr(api.special, name)(*args), expected)
            for name, args in invalid.items():
                self.assertTrue(np.isnan(getattr(api.special, name)(*args)), name)
            for name, args in self.cases.items():
                fn = getattr(api.special, name)
                for j in range(len(args)):
                    values = list(args); values[j] = np.nan
                    self.assertTrue(np.isnan(fn(*values)), (name,j))
                    values[j] = [args[j], np.nan]
                    np.testing.assert_equal(fn(*values), [fn(*args), np.nan])

    def test_tails_round_trips_and_identities(self):
        for _, _, api in self.builds:
            h = api.special
            for p in (1e-100, 1e-20, .01, .5, .99):
                for inverse, forward, args in (
                    (h.betaincinv, h.betainc, (2.5,3.5)),
                    (h.betainccinv, h.betaincc, (2.5,3.5)),
                    (h.gammaincinv, h.gammainc, (2.5,)),
                    (h.gammainccinv, h.gammaincc, (2.5,)),
                    (h.ndtri, h.ndtr, ())):
                    # Complementary beta quantiles extremely near one may round to one.
                    if inverse == h.betainccinv and p < 1e-10:
                        continue
                    x = inverse(*args, p)
                    np.testing.assert_allclose(forward(*args, x), p, rtol=2e-10, atol=1e-15 if p>.5 else 0.)
            x = np.array([-100., -40., -8., 0., 8., 40., 100.])
            for name in ('ndtr','log_ndtr','expit','log_expit'):
                np.testing.assert_allclose(getattr(h,name)(x), getattr(special,name)(x), rtol=5e-13, atol=0.)
            logs = np.array([-1e6,-1000.,-100.,-1.,-1e-20])
            np.testing.assert_allclose(h.ndtri_exp(logs), special.ndtri_exp(logs), rtol=1e-12, atol=3e-13)
            np.testing.assert_allclose(h.log_ndtr(h.ndtri_exp(logs)), logs, rtol=2e-12, atol=0.)
            # Shape one gives exact exponential-tail identities even when probabilities underflow.
            np.testing.assert_allclose(h.log_gammaincc(1., [1000.,10000.]), [-1000.,-10000.], rtol=2e-15)
            np.testing.assert_allclose(h.log_gammainc(1., 1e-300), np.log(1e-300), rtol=2e-15)
            grid = np.linspace(.01,.99,41)
            self.assertTrue(np.all(np.diff(h.betainc(2.,3.,grid)) >= 0.))
            np.testing.assert_allclose(h.betainc(2.,3.,grid)+h.betaincc(2.,3.,grid), 1., atol=3e-15)
            np.testing.assert_allclose(h.gammainc(2.,grid)+h.gammaincc(2.,grid), 1., atol=3e-15)
            np.testing.assert_array_equal(h.psi(grid), h.digamma(grid))
            np.testing.assert_allclose(h.digamma(grid+1), h.digamma(grid)+1/grid, rtol=4e-14, atol=4e-14)
            np.testing.assert_allclose(h.kl_div(grid,.7), h.rel_entr(grid,.7)-grid+.7, rtol=2e-14, atol=2e-15)
            for name in ('betaln','gammaln','digamma','psi'):
                args = (-.4,2.3) if name=='betaln' else (-.4,)
                np.testing.assert_allclose(getattr(h,name)(*args), reference(name,args), rtol=3e-13)

    def test_buffers_layouts_and_call_errors(self):
        for _, _, api in self.builds:
            for name, args in self.cases.items():
                fn = getattr(api.special, name)
                x = np.array([args[0],args[0]+.01])
                strided = np.repeat(x,2)[::2]; strided.flags.writeable = False
                np.testing.assert_array_equal(fn(strided,*args[1:]), fn(x,*args[1:]))
                np.testing.assert_array_equal(fn(x.astype('>f8'),*args[1:]), fn(x,*args[1:]))
                self.assertEqual(fn(np.empty((2,0)),*args[1:]).shape, (2,0))
                for bad in ([1+2j], ['bad']):
                    with self.assertRaises(TypeError): fn(bad,*args[1:])
                for out in (x, np.empty(3), np.empty(2,dtype=np.float32), np.empty(4)[::2]):
                    with self.assertRaises((TypeError,ValueError)): fn(x,*args[1:],out=out)
                _, bulk, elementwise = api.special._functions[name]
                data = x.ctypes.data_as(C.c_void_p); out = np.full(2,77.)
                output = out.ctypes.data_as(C.c_void_p); status = C.c_int(-9)
                for count in (2**31,C.c_size_t(-1).value):
                    bulk(count,data,*args[1:],output,C.byref(status))
                    self.assertEqual(status.value,1)
                    elementwise(count,*([data]*len(args)),output,C.byref(status))
                    self.assertEqual(status.value,1)
                    np.testing.assert_array_equal(out,[77.,77.])
                bulk(0,None,*args[1:],None,C.byref(status)); self.assertEqual(status.value,0)
                elementwise(0,*([None]*len(args)),None,C.byref(status)); self.assertEqual(status.value,0)
                bulk(2,None,*args[1:],output,C.byref(status)); self.assertEqual(status.value,1)
                bulk(2,data,*args[1:],None,C.byref(status)); self.assertEqual(status.value,1)
                # Explicit-shape elementwise buffers must be valid for n>0;
                # unlike pointer-bulk calls, these do not accept NULL buffers.

    def test_existing_distribution_helper_compatibility(self):
        # The shared generated module gained new imports/entries. Exercise its
        # previous helpers without rerunning unrelated distribution modules.
        from test_distribution_special import DistributionSpecialTests
        previous = DistributionSpecialTests()
        previous.builds = self.builds
        previous.test_ordinary_references()
        previous.test_raw_c_buffer_length_and_status_contracts()

    def test_native_c_and_c_cpp_clients(self):
        for path, metadata, _ in self.builds:
            with tempfile.TemporaryDirectory(prefix='core-probability-', dir=ROOT/'build') as temporary:
                folder = Path(temporary)
                env = os.environ.copy(); env['PATH'] = os.pathsep.join([str(path.parent),*metadata['dll_directories'],env.get('PATH','')])
                flags = ['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in metadata['flags'] else ['-O3']
                exe = folder/'native.exe'
                native_libraries = [path]
                if os.environ.get('SCIFORT_SPECIAL_BASELINE'):
                    native_libraries.append(Path(os.environ['SCIFORT_SPECIAL_BASELINE']).resolve()/'scifort.dll')
                run([metadata['compiler_path'],*flags,'-I',path.parent,ROOT/self.native_test,*native_libraries,'-o',exe])
                run([exe],env=env)
                calls = []
                for name,args in self.cases.items():
                    declarations = ','.join('a'+str(j)+'[1]={'+str(v)+'}' for j,v in enumerate(args))
                    scalars = ','.join('a'+str(j)+'[0]' for j in range(len(args)))
                    arrays = ','.join('a'+str(j) for j in range(len(args)))
                    bulkargs = ','.join(['1','a0']+['a'+str(j)+'[0]' for j in range(1,len(args))]+['out','&st'])
                    calls += ['{ double '+declarations+',out[1],v; int st;',
                              'v=scifort_'+name+'_f64('+scalars+');',
                              'scifort_'+name+'_vec_f64('+bulkargs+');',
                              'if(st || v!=out[0]) return 1;',
                              'scifort_'+name+'_elementwise_f64(1,'+arrays+',out,&st);',
                              'if(st || v!=out[0]) return 2; }']
                source = folder/'client.c'
                source.write_text('#include "scifort.h"\nint main(void) {\n'+'\n'.join(calls)+'\nreturn 0; }\n',encoding='ascii')
                for compiler,standard in (('gcc','c11'),('g++','c++17')):
                    exe = folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,path,'-o',exe])
                    run([exe],env=env)


if __name__ == '__main__':
    unittest.main()
