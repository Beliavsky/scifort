# SPDX-License-Identifier: MIT
"""Broadcasted samples preserve native values, draw order and explicit state."""
import ctypes as C
import json
import os
from pathlib import Path
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np

from sampling_cases import CASES
import test_sampling as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library, StateBuffer
from scifort.random import RandomState
from scifort.sampling import Sampling

ROOT = helpers.ROOT


class Exports:
    """One library identity for a focused new DLL and its unchanged dependency."""
    def __init__(self, new, baseline):
        self.new = C.CDLL(str(new))
        self.baseline = C.CDLL(str(baseline))

    def __getattr__(self, name):
        try:
            return getattr(self.new, name)
        except AttributeError:
            return getattr(self.baseline, name)


def interface(path, baseline):
    library = Exports(path, baseline)
    api = types.SimpleNamespace(_library=library)
    api.sampling_bridge = _generated.Sampling_bridge(library)
    api.sampling_nd = _generated.Sampling_nd(library)
    api.sampling = Sampling(api)
    api.rng = lambda seed=12345: RandomState(api, seed)
    return api


class SamplingNDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which("gfortran"):
            raise unittest.SkipTest("gfortran required")
        cls.builds = []
        cls.handles = []
        base = os.environ.get('SCIFORT_SPECIAL_BASELINE')
        if base:
            if os.name != "nt":
                raise ValueError("focused baseline mode is Windows-only")
            baseline = Path(base).resolve()
            meta = json.loads((baseline/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            folder = ROOT/'build'/('sampling-nd-checked' if checked else 'sampling-nd-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'sampling_nd.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                ROOT/'src/c_api/sampling_nd_bridge.f90', ROOT/'src/c_api/generated/sampling_nd_generated.f90',
                baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            cls.builds = [(path, dict(meta, flags=flags, folder=str(folder),
                baseline_library=str(baseline/'scifort.dll')), interface(path, baseline/'scifort.dll'))]
        else:
            for checked in (True, False):
                path, meta = helpers.build(checked=checked)
                flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
                cls.builds.append((path, dict(meta, flags=flags, folder=str(path.parent),
                    baseline_library=str(path)), Scifort(path, dll_directories=meta['dll_directories'])))

    def test_all_families_broadcast_replay_and_raw_agreement(self):
        self.assertEqual(len(CASES), 130)
        self.assertEqual(len(Sampling._sampling_nd_specs), 130)
        for _, _, api in self.builds:
            for i, (family, case) in enumerate(CASES.items()):
                if i % 25 == 0:
                    print(f' {i+1}/130 shaped samplers: {family}', flush=True)
                params = dict(case['parameters'])
                params['loc'] = np.array([[params['loc']], [params['loc']+2.]])
                if 'scale' in params:
                    params['scale'] = np.array([.9, 1.1])*params['scale']
                if family == 'poisson_binom':
                    params['p'] = np.array([case['parameters']['p'], [.1, .5, .9]])
                state, reference, rawstate = [api.rng(123) for _ in range(3)]
                method = getattr(api.sampling, family+'_nd')
                result = method(state, (2, 2), **params)
                rule = api.sampling._sampling_nd_specs[family+'_nd']
                expanded = {k: np.broadcast_to(v, (2, 2, len(v[-1])) if k == 'p' and family == 'poisson_binom'
                    else (2, 2)) for k, v in params.items()}
                # Poisson-binomial probabilities broadcast on leading axes only.
                if family == 'poisson_binom':
                    expanded['p'] = np.broadcast_to(params['p'], (2, 2, params['p'].shape[-1]))
                expected = np.empty((2, 2), order='F')
                for flat in range(4):
                    index = np.unravel_index(flat, (2, 2), order='F')
                    scalar = {k: v[index] for k, v in expanded.items()}
                    expected[index] = getattr(api.sampling, family)(reference, 1, **scalar)[0]
                np.testing.assert_equal(result, expected, err_msg=family)
                np.testing.assert_equal(state.state, reference.state, err_msg=family)
                rawparams = {native: np.moveaxis(expanded[public], -1, 0).reshape((-1, 4), order='F')
                    if native == rule['probabilities'] else expanded[public].ravel(order='F')
                    for public, native in rule['parameters'].items()}
                raw = getattr(api.sampling_nd, family+'_nd')(rawstate, **rawparams)
                self.assertEqual(raw.status, 0)
                np.testing.assert_equal(raw.outputs['samples'], result.ravel(order='F'))
                np.testing.assert_equal(state.state, rawstate.state)
                snapshot = state.state
                empty = method(state, (0, 2, 2), **params)
                self.assertEqual(empty.shape, (0, 2, 2))
                np.testing.assert_equal(state.state, snapshot)
                # Scalar parameter vector batches retain the original bulk stream.
                a, b = api.rng(7), api.rng(7)
                shaped = method(a, (1, 2), **case['parameters'])
                vector = getattr(api.sampling, family)(b, 2, **case['parameters'])
                np.testing.assert_equal(shaped.ravel(order='F'), vector)
                np.testing.assert_equal(a.state, b.state)

    def test_shapes_layouts_outputs_and_scalar_results(self):
        for _, _, api in self.builds:
            for rank in range(16):
                shape = (1,)*rank
                a, b = api.rng(4), api.rng(4)
                out = np.empty(shape)
                self.assertIs(api.sampling.normal_nd(a, shape, out=out), out)
                np.testing.assert_equal(out, api.sampling.normal(b, 1).reshape(shape))
                np.testing.assert_equal(a.state, b.state)
            for loc in (np.arange(12.).reshape(3, 4), np.asfortranarray(np.arange(12.).reshape(3, 4)),
                        np.arange(24.).reshape(3, 8)[:, ::2], np.arange(12.).reshape(3, 4).astype('>f8')):
                for order in ('C', 'F'):
                    a, b = api.rng(5), api.rng(5)
                    out = np.empty(loc.shape, order=order)
                    self.assertIs(api.sampling.normal_nd(a, loc=loc, out=out), out)
                    expected = api.sampling.normal(b, loc.size).reshape(loc.shape, order='F')+loc
                    np.testing.assert_equal(out, expected)
                    np.testing.assert_equal(a.state, b.state)
            self.assertEqual(api.sampling.normal_nd(api.rng()).shape, ())
            self.assertEqual(api.sampling.normal_nd(api.rng(), 3).shape, (3,))

    def test_mixed_invalid_parameters_and_special_consumption(self):
        for _, _, api in self.builds:
            a, b = api.rng(6), api.rng(6)
            actual = api.sampling.normal_nd(a, loc=[0., 1., 2., 3.], scale=[1., -1., np.nan, 2.])
            expected = np.array([api.sampling.normal(b, 1, loc=loc, scale=scale)[0]
                for loc, scale in zip([0., 1., 2., 3.], [1., -1., np.nan, 2.])])
            np.testing.assert_equal(actual, expected)
            np.testing.assert_equal(a.state, b.state)
            for p in (np.empty((3, 0)), np.array([[0., 1., .5], [-1., .2, .3], [.1, .5, 1.]])):
                a, b = api.rng(8), api.rng(8)
                actual = api.sampling.poisson_binom_nd(a, p=p, loc=[1., 2., 3.])
                expected = [api.sampling.poisson_binom(b, 1, p=row, loc=i+1.)[0]
                            for i, row in enumerate(p)]
                np.testing.assert_equal(actual, expected)
                np.testing.assert_equal(a.state, b.state)
            a, b = api.rng(9), api.rng(9)
            split = np.concatenate([api.sampling.gamma_nd(a, 2, a=[1., 2.]),
                                    api.sampling.gamma_nd(a, 2, a=[3., 4.])])
            whole = api.sampling.gamma_nd(b, a=[1., 2., 3., 4.])
            np.testing.assert_equal(split, whole)
            np.testing.assert_equal(a.state, b.state)

    def test_guards_preserve_state_and_outputs(self):
        for _, _, api in self.builds:
            state = api.rng(3)
            snapshot = state.state
            readonly = np.empty(2); readonly.flags.writeable = False
            for size in (-1, True, 1.5, [2], (1,)*16, (0, 2**31), (2**30, 2)):
                with self.assertRaises((TypeError, ValueError)):
                    api.sampling.normal_nd(state, size)
            for out in (np.empty(3), np.empty(2, dtype=np.float32), np.empty(4)[::2],
                        readonly, state._state.view(np.float64)[:2]):
                with self.assertRaises((TypeError, ValueError)):
                    api.sampling.normal_nd(state, 2, out=out)
            loc = np.ones(2)
            with self.assertRaises(ValueError):
                api.sampling.normal_nd(state, loc=loc, out=loc)
            with self.assertRaises(ValueError):
                api.sampling.normal_nd(state, 3, loc=[1., 2.])
            for p in (1., ['x'], [1+2j]):
                with self.assertRaises((TypeError, ValueError)):
                    api.sampling.poisson_binom_nd(state, p=p)
            with self.assertRaises(TypeError):
                api.sampling.normal_nd(snapshot, 2)
            with self.assertRaises(TypeError):
                api.sampling.normal_nd(StateBuffer(Mock(), np.ones(6, dtype=np.int64)), 2)
            np.testing.assert_equal(state.state, snapshot)
            state._state[:] = 0
            out = np.full(2, 77.)
            with self.assertRaises(ValueError):
                api.sampling.normal_nd(state, 2, out=out)
            np.testing.assert_equal(out, 77.)
            np.testing.assert_equal(state.state, 0)

    def test_public_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.sampling._nd_bridge, api.sampling_nd)
        self.assertEqual(len(api.sampling._sampling_nd_specs), 130)

    def test_c_cpp_and_native_clients(self):
        config = json.loads((ROOT/'bindings/cabi_config/sampling_nd.json').read_text())
        source = '''#include "scifort_generated_sampling_nd.h"
#include "scifort_generated_sampling.h"
#include "scifort_rng.h"
#include <math.h>
#include <limits.h>
int main(void) {
  double storage[128] = {0}; int64_t state[6], saved[6]; int status;
  scifort_rng_seed_i64(123, state, &status);
  if(status) return 1;
  for(int j=0;j<6;++j) saved[j]=state[j];
'''
        for name, rule in config['subroutines'].items():
            dims = ['0']*len(rule['dimensions'])
            parameters = list(rule['shapes'])[1:]
            arrays = [f'&storage[{8*(i+1)}]' for i in range(len(parameters))]
            args = [*dims, 'state', 'storage', *arrays, '&status']
            source += f"  {rule['symbol']}({', '.join(args)});\n  if(status) return 2;\n"
            args[0] = '-1'
            source += f"  {rule['symbol']}({', '.join(args)});\n  if(status != 1) return 3;\n"
        source += '''  for(int j=0;j<6;++j) if(state[j]!=saved[j]) return 4;
  {
    double loc[3]={0.,2.,4.}, scale[3]={1.,-1.,2.}, samples[3], expected[3];
    int64_t reference[6];
    for(int j=0;j<6;++j) reference[j]=saved[j];
    scifort_normal_rvs_nd_f64(3, state, samples, loc, scale, &status);
    if(status || !isnan(samples[1])) return 5;
    for(int j=0;j<3;++j) {
      scifort_normal_rvs_array_f64(1, reference, &expected[j], loc[j], scale[j], &status);
      if(status || (j!=1 && samples[j]!=expected[j])) return 6;
    }
    for(int j=0;j<6;++j) if(state[j]!=reference[j]) return 7;
    scifort_poisson_binom_rvs_nd_f64(INT_MAX, 2, state, samples, storage, loc, &status);
    if(status!=1) return 8;
    for(int j=0;j<6;++j) if(state[j]!=reference[j]) return 9;
    for(int j=0;j<6;++j) state[j]=0;
    samples[0]=77.;
    scifort_normal_rvs_nd_f64(1, state, samples, loc, scale, &status);
    if(status!=4 || samples[0]!=77.) return 10;
    for(int j=0;j<6;++j) if(state[j]!=0) return 11;
  }
  return 0;
}
'''
        for path, meta, _ in self.builds:
            folder = Path(meta['folder'])
            env = dict(os.environ)
            directories = [str(folder), str(Path(meta['baseline_library']).parent), *meta['dll_directories']]
            for variable in ('PATH', 'LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH'):
                env[variable] = os.pathsep.join(directories+[env.get(variable, '')])
            libraries = list(dict.fromkeys([str(path), meta['baseline_library']]))
            for compiler, suffix, standard in [('gcc', '.c', '-std=c11'), ('g++', '.cpp', '-std=c++17')]:
                client = folder/('sampling_nd_client'+suffix)
                executable = folder/('sampling_nd_'+compiler+'.exe')
                client.write_text(source)
                run([compiler, standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     client, *libraries, '-lm', '-o', executable])
                run([executable], env=env)
            executable = folder/'test_sampling_nd_native.exe'
            run([meta['compiler_path'], *meta['flags'], '-I', folder,
                 '-I', Path(meta['baseline_library']).parent, ROOT/'test/test_sampling_nd_c_api.f90',
                 *libraries, '-o', executable])
            run([executable], env=env)


if __name__ == '__main__':
    unittest.main()
