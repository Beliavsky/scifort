# SPDX-License-Identifier: MIT
"""Batched fitting/marginals retain native results and enforce Python storage rules."""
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
import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.multivariate_parameters import MultivariateParameters

ROOT = helpers.ROOT
METHODS = ('normal_fit', 'normal_marginal', 't_marginal')


class ParameterBatchTests(unittest.TestCase):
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
            folder = ROOT/'build'/('parameters-batch-checked' if checked else 'parameters-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'parameters_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                 ROOT/'src/c_api/multivariate_parameters_batch_bridge.f90',
                 ROOT/'src/c_api/generated/multivariate_parameters_batch_generated.f90',
                 baseline/'scifort.dll', '-o', path])
            cls.handles = [os.add_dll_directory(str(baseline))]
            cls.handles += [os.add_dll_directory(d) for d in meta['dll_directories']]
            library = C.CDLL(str(path))
            owner = types.SimpleNamespace(_library=C.CDLL(str(baseline/'scifort.dll')))
            if hasattr(_generated, 'Multivariate_parameters_batch'):
                group = _generated.Multivariate_parameters_batch
            else:
                spec = importlib.util.spec_from_file_location('scifort._focused_parameters',
                                                              ROOT/'build/parameters-python/_generated.py')
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                group = module.Multivariate_parameters_batch
            owner.multivariate_parameters_batch = group(library)
            owner.multivariate_parameters = MultivariateParameters(owner)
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

    def test_all_four_fit_modes_broadcast_against_native(self):
        data = np.arange(24., dtype=float).reshape(2, 1, 4, 3)/10
        fixed_mean = np.arange(9.).reshape(1, 3, 3)/5
        fixed_cov = np.stack([np.eye(3)*v for v in (1., 2., 3.)])
        for api, _ in self.builds:
            for fm in (None, fixed_mean):
                for fc in (None, fixed_cov):
                    result = api.multivariate_parameters.normal_fit(data, fixed_mean=fm, fixed_cov=fc)
                    batch = np.broadcast_shapes(data.shape[:-2], () if fm is None else fm.shape[:-1],
                                                 () if fc is None else fc.shape[:-2])
                    self.assertEqual(result.outputs['mean'].shape, batch+(3,))
                    for index in np.ndindex(batch):
                        point = np.broadcast_to(data, batch+(4, 3))[index].T.copy()
                        mean = None if fm is None else np.broadcast_to(fm, batch+(3,))[index].copy()
                        cov = None if fc is None else np.broadcast_to(fc, batch+(3, 3))[index].copy()
                        reference = api.multivariate_normal.fit(point, mean, cov)
                        self.assertEqual(result.outputs['point_status'][index], reference.status)
                        np.testing.assert_array_equal(result.outputs['mean'][index], reference.outputs['mean'])
                        np.testing.assert_array_equal(result.outputs['cov'][index], reference.outputs['cov'])

    def test_fit_independent_mle_and_fixed_parameter_references(self):
        data = [[0., 1.], [2., 3.], [4., 1.]]
        for api, _ in self.builds:
            fit = api.multivariate_parameters.normal_fit
            result = fit(data)
            self.assertEqual(int(result.outputs['point_status']), 0)
            np.testing.assert_allclose(result.outputs['mean'], [2., 5/3], rtol=2e-15)
            np.testing.assert_allclose(result.outputs['cov'], [[8/3, 0.], [0., 8/9]], atol=2e-15)
            result = fit(data, fixed_mean=[0., 0.])
            np.testing.assert_array_equal(result.outputs['mean'], [0., 0.])
            np.testing.assert_allclose(result.outputs['cov'], [[20/3, 10/3], [10/3, 11/3]], rtol=2e-15)
            for fm in (None, [0., 0.]):
                result = fit(data, fixed_mean=fm, fixed_cov=[[2., 99.], [.3, 1.]])
                np.testing.assert_array_equal(result.outputs['cov'], [[2., .3], [.3, 1.]])
                self.assertEqual(int(result.outputs['point_status']), 0)
            single = fit([[3., 4.]])
            np.testing.assert_array_equal(single.outputs['mean'], [3., 4.])
            np.testing.assert_array_equal(single.outputs['cov'], np.zeros((2, 2)))
            singular = fit(data, fixed_cov=np.diag([1., 0.]))
            self.assertEqual(int(singular.outputs['point_status']), 0)

    def test_marginal_broadcast_reordering_lower_triangle_and_native_agreement(self):
        location = np.arange(6.).reshape(2, 1, 3)
        matrix = np.array([[2., 99., 88.], [.3, 3., 77.], [.4, .5, 4.]])
        matrices = np.stack([matrix*v for v in (1., 2., 3.)])[None]
        indices = np.array([[[2, 0]], [[1, 2]]], dtype=np.int64)
        for api, _ in self.builds:
            for family, first, second in (('normal', 'mean', 'cov'), ('t', 'loc', 'shape')):
                result = getattr(api.multivariate_parameters, family+'_marginal')(indices, location, matrices)
                self.assertEqual(result.outputs['point_status'].shape, (2, 3))
                for index in np.ndindex((2, 3)):
                    ix = np.broadcast_to(indices, (2, 3, 2))[index].copy()
                    loc = np.broadcast_to(location, (2, 3, 3))[index].copy()
                    cov = np.broadcast_to(matrices, (2, 3, 3, 3))[index].copy()
                    owner = api.multivariate_normal if family == 'normal' else api.multivariate_t
                    reference = owner.marginal(ix, loc, cov)
                    self.assertEqual(reference.status, result.outputs['point_status'][index])
                    np.testing.assert_array_equal(result.outputs['marginal_'+first][index],
                                                  reference.outputs['marginal_'+first])
                    symmetric = np.tril(cov)+np.tril(cov, -1).T
                    np.testing.assert_array_equal(result.outputs['marginal_'+second][index],
                                                  symmetric[np.ix_(ix, ix)])
                np.testing.assert_array_equal(indices, [[[2, 0]], [[1, 2]]])

    def test_per_slice_failures_continue_and_preserve_native_partial_fit(self):
        data = np.arange(18.).reshape(3, 3, 2)
        for api, _ in self.builds:
            for which, expected in (('data', [0, 1, 0]), ('fixed_mean', [0, 2, 0]), ('fixed_cov', [0, 2, 0])):
                args = dict(data=data.copy())
                if which == 'data':
                    args['data'][1, 0, 0] = np.nan
                elif which == 'fixed_mean':
                    args['fixed_mean'] = np.zeros((3, 2)); args['fixed_mean'][1, 0] = np.inf
                else:
                    args['fixed_cov'] = np.stack([np.eye(2)]*3); args['fixed_cov'][1, 0, 0] = -1.
                result = api.multivariate_parameters.normal_fit(**args)
                self.assertEqual(result.status, 0)
                np.testing.assert_array_equal(result.outputs['point_status'], expected)
                self.assertTrue(np.isnan(result.outputs['cov'][1]).all())
                if which == 'fixed_cov':
                    np.testing.assert_array_equal(result.outputs['mean'][1], data[1].mean(axis=0))
                else:
                    self.assertTrue(np.isnan(result.outputs['mean'][1]).all())
            for method in ('normal_marginal', 't_marginal'):
                result = getattr(api.multivariate_parameters, method)([[0, 1], [0, 0], [1, 0]],
                                                                       [1., 2.], np.eye(2))
                np.testing.assert_array_equal(result.outputs['point_status'], [0, 2, 0])
                outputs = [v for k, v in result.outputs.items() if k != 'point_status']
                self.assertTrue(all(np.isnan(v[1]).all() for v in outputs))
                self.assertTrue(all(np.isfinite(v[2]).all() for v in outputs))

    def test_layouts_empty_batches_and_caller_owned_outputs(self):
        for api, _ in self.builds:
            owner = api.multivariate_parameters
            data = np.arange(48.).reshape(4, 4, 3)[::2].astype('>f8')
            reference = owner.normal_fit(data)
            for order in ('C', 'F'):
                out = dict(mean=np.empty((2, 3), order=order), cov=np.empty((2, 3, 3), order=order),
                           point_status=np.empty(2, dtype=np.intc))
                result = owner.normal_fit(data, out=out)
                for name, value in out.items():
                    self.assertIs(result.outputs[name], value)
                    np.testing.assert_array_equal(value, reference.outputs[name])
            for fc in (None, np.eye(3)):
                result = owner.normal_fit(np.empty((0, 4, 3)), fixed_cov=fc)
                self.assertEqual(result.outputs['mean'].shape, (0, 3))
                self.assertEqual(result.outputs['cov'].shape, (0, 3, 3))
            for method in ('normal_marginal', 't_marginal'):
                result = getattr(owner, method)(np.empty((0, 2), dtype=int), [1., 2., 3.], np.eye(3))
                self.assertEqual(result.outputs['point_status'].shape, (0,))
                indices = np.array([[2, 9, 0], [1, 9, 2]], dtype='>i8')[:, ::2]
                result = getattr(owner, method)(indices, [1., 2., 3.], np.eye(3))
                vector = 'marginal_mean' if method.startswith('normal') else 'marginal_loc'
                np.testing.assert_array_equal(result.outputs[vector], [[3., 1.], [2., 3.]])

    def test_python_shape_index_and_alias_guards(self):
        for api, _ in self.builds:
            owner = api.multivariate_parameters
            for data, options in (([1., 2.], {}), (np.empty((0, 0, 2)), {}),
                    (np.empty((0, 1, 46341)), {}), (np.ones((3, 2)), dict(fixed_mean=[1.])),
                    (np.ones((3, 2)), dict(fixed_cov=np.eye(3))), (np.ones((3, 2), dtype=complex), {})):
                with self.assertRaises((ValueError, TypeError)):
                    owner.normal_fit(data, **options)
            for method in ('normal_marginal', 't_marginal'):
                function = getattr(owner, method)
                for indices in ([-1], [2], [0., 1.], [True], [2**40],
                                np.array([2**64-1], dtype=np.uint64), [], [0, 1, 0], None):
                    with self.assertRaises((ValueError, TypeError)):
                        function(indices, [1., 2.], np.eye(2))
            data = np.ones((2, 1, 3))
            sentinel = np.full((2, 3), 777.)
            for out in (dict(mean=data[:, 0]), dict(mean=sentinel.astype('>f8')),
                        dict(mean=np.ones((2, 3), dtype=np.float32)), dict(mean=np.ones(3)),
                        dict(point_status=np.zeros(2, dtype=float)), dict(unknown=sentinel)):
                with self.assertRaises((ValueError, TypeError)):
                    owner.normal_fit(data, out=out)
            fixed = np.eye(3)
            with self.assertRaises(ValueError):
                owner.normal_fit(np.ones((2, 3)), fixed_cov=fixed, out=dict(cov=fixed))
            storage = np.empty(9)
            with self.assertRaises(ValueError):
                owner.normal_fit(np.ones((2, 3)), out=dict(mean=storage[:3], cov=storage.reshape(3, 3)))
            indices = np.array([[0], [1]], dtype=np.intc)
            with self.assertRaises(ValueError):
                owner.normal_marginal(indices, [1., 2.], np.eye(2), out=dict(point_status=indices[:, 0]))
            np.testing.assert_array_equal(sentinel, 777.)
            np.testing.assert_array_equal(data, 1.)

    def test_native_and_c_abi_agreement_all_modes_and_shape_guards(self):
        for _, meta in self.builds:
            folder = Path(meta['folder'])
            exe = folder/'native_parameters_batch.exe'
            flags = [f for f in meta['flags'] if f not in ('-shared', '-fPIC')]
            run([meta['compiler_path'], *flags, '-I', folder, '-I', meta['baseline'],
                 ROOT/'test/test_multivariate_parameters_batch.f90', meta['path'],
                 meta['baseline_library'], '-o', exe])
            run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_c_and_cpp_clients(self):
        for _, meta in self.builds:
            folder = Path(meta['folder'])
            source = folder/'parameters_client.c'
            source.write_text('''#include "scifort_generated_multivariate_parameters_batch.h"
#include <math.h>
int main(void) {
 double data[8]={1,2,3,4,5,6,7,8}, fm[4]={0,0,0,0}, fc[8]={1,0,0,1,2,0,0,2};
 double mean[4], cov[8], mm[2], mc[2]; int codes[2], status=-1, ix[2]={2,1};
 for(int m=0;m<=1;m++) for(int c=0;c<=1;c++) {
  scifort_multivariate_normal_fit_batch_f64(2,2,2,data,mean,cov,codes,&status,m,fm,c,fc);
  if(status || codes[0] || codes[1]) return 1;
  if(mean[0]!=(m?0:2) || cov[0]!=(c?1:(m?5:1))) return 2;
 }
 mean[0]=777;codes[0]=777;
 scifort_multivariate_normal_fit_batch_f64(2,2,2,data,mean,cov,codes,&status,2,fm,0,fc);
 if(status!=1 || mean[0]!=777 || codes[0]!=777) return 3;
 fm[0]=NAN;fc[0]=NAN;
 scifort_multivariate_normal_fit_batch_f64(2,2,2,data,mean,cov,codes,&status,0,fm,0,fc);
 if(status || mean[0]!=2 || cov[0]!=1) return 4;
 scifort_multivariate_normal_marginal_batch_f64(2,1,2,ix,mean,cov,mm,mc,codes,&status);
 if(status || codes[0] || codes[1] || mm[0]!=3 || mm[1]!=6) return 5;
 ix[0]=0;
 scifort_multivariate_t_marginal_batch_f64(2,1,2,ix,mean,cov,mm,mc,codes,&status);
 if(status || codes[0]!=2 || codes[1] || !isnan(mm[0]) || mm[1]!=6) return 6;
 mean[0]=777;codes[0]=777;mm[0]=777;
 scifort_multivariate_normal_fit_batch_f64(46341,1,0,data,mean,cov,codes,&status,0,fm,0,fc);
 if(status!=1 || mean[0]!=777 || codes[0]!=777) return 7;
 scifort_multivariate_normal_fit_batch_f64(2,0,0,data,mean,cov,codes,&status,0,fm,0,fc);
 if(status!=1 || mean[0]!=777) return 8;
 scifort_multivariate_normal_fit_batch_f64(2,1,0,data,mean,cov,codes,&status,1,fm,1,fc);
 if(status || mean[0]!=777 || codes[0]!=777) return 9;
 scifort_multivariate_normal_marginal_batch_f64(1,2,0,ix,mean,cov,mm,mc,codes,&status);
 if(status!=1 || mm[0]!=777 || codes[0]!=777) return 10;
 scifort_multivariate_t_marginal_batch_f64(2,1,0,ix,mean,cov,mm,mc,codes,&status);
 return status || mm[0]!=777 || codes[0]!=777;
}
''', encoding='ascii')
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++17')):
                exe = folder/('client_'+standard+'.exe')
                run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     source, meta['path'], meta['baseline_library'], '-o', exe])
                run([exe], env=dict(os.environ, PATH=str(folder)+os.pathsep+str(meta['baseline'])+os.pathsep+os.environ['PATH']))

    def test_documentation_examples(self):
        path = ROOT/'docs/multivariate_parameters_batch_c_api.md'
        for api, _ in self.builds:
            namespace = dict(api=api)
            for source in re.findall(r'```python\n(.*?)```', path.read_text(encoding='utf-8'), re.S):
                exec(compile(source, '<parameters-example>', 'exec'), namespace)

    def test_generated_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.multivariate_parameters._bridge, api.multivariate_parameters_batch)
        self.assertEqual(set(api.multivariate_parameters._bridge._specs), set(METHODS))


if __name__ == '__main__':
    unittest.main()
