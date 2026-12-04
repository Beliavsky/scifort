# SPDX-License-Identifier: MIT
"""Existing summary kernels across event dimensions, broadcast batches and C clients."""
import ctypes as C
import json
import os
from pathlib import Path
import shutil
import types
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy import stats

import test_fitting as helpers
from test_multivariate_t import run
from scifort import Scifort, _generated
from scifort._runtime import Library
from scifort.summary import Summaries

ROOT = helpers.ROOT
FAMILIES = ('dirichlet', 'multinomial', 'dirichlet_multinomial', 'multivariate_hypergeom',
            'random_table', 'vonmises_fisher', 'normal_inverse_gamma', 'wishart', 'invwishart',
            'matrix_normal', 'multivariate_normal', 'multivariate_t')
CASES = dict(dirichlet=dict(alpha=np.array([[1., 2., 3.], [3., 2., 4.]])),
    multinomial=dict(n=np.array([5, 8]), p=np.array([[.2, .3, .5], [.1, .6, .3]])),
    dirichlet_multinomial=dict(alpha=np.array([[1., 2., 3.], [3., 2., 4.]]), n=np.array([5, 8])),
    multivariate_hypergeom=dict(m=np.array([[3, 4, 5], [5, 6, 8]]), n=np.array([5, 8])),
    random_table=dict(row=np.array([[3, 4], [5, 6]]), col=np.array([[2, 3, 2], [3, 4, 4]])),
    vonmises_fisher=dict(mu=np.array([[1., 0., 0.], [0., 1., 0.]]), kappa=np.array([1., 3.])),
    normal_inverse_gamma=dict(mu=np.array([0., 2.]), lmbda=np.array([1., 2.]),
                              a=np.array([3., 4.]), b=np.array([2., 3.])),
    wishart=dict(scale=np.array([[[2., .3], [.3, 1.]], [[1., -.2], [-.2, 3.]]]), df=np.array([7., 9.])),
    invwishart=dict(scale=np.array([[[2., .3], [.3, 1.]], [[1., -.2], [-.2, 3.]]]), df=np.array([7., 9.])),
    matrix_normal=dict(rowcov=np.array([[[2., .3], [.3, 1.]], [[1., -.2], [-.2, 3.]]]),
        colcov=np.array([[[2., .1, .3], [.1, 1., .2], [.3, .2, 3.]]]*2)),
    multivariate_normal=dict(mean=np.array([[0., 1.], [2., -1.]]),
        cov=np.array([[[2., .3], [.3, 1.]], [[1., -.2], [-.2, 3.]]])),
    multivariate_t=dict(loc=np.array([[0., 1.], [2., -1.]]),
        shape=np.array([[[2., .3], [.3, 1.]], [[1., -.2], [-.2, 3.]]]), df=np.array([3., 12.])))


def interface(path, baseline):
    old = C.CDLL(str(baseline))
    api = types.SimpleNamespace(summary_batch=_generated.Summary_batch(C.CDLL(str(path))))
    for family in FAMILIES:
        setattr(api, family, getattr(_generated, family.capitalize())(old))
    api.summary = Summaries(api)
    return api


class SummaryBatchTests(unittest.TestCase):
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
            folder = ROOT/'build'/('summary-batch-checked' if checked else 'summary-batch-optimized')
            folder.mkdir(exist_ok=True)
            path = folder/'summary_batch.dll'
            flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace'] if checked else ['-O3']
            flags += ['-std=f2018', '-fimplicit-none', '-Werror=implicit-interface']
            run([meta['compiler_path'], *flags, '-shared', '-fPIC', '-I', baseline, '-J', folder,
                ROOT/'src/c_api/summary_batch_bridge.f90', ROOT/'src/c_api/generated/summary_batch_generated.f90',
                ROOT/'src/c_api/matrix_summary_batch_bridge.f90',
                ROOT/'src/c_api/generated/matrix_summary_batch_generated.f90',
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

    def test_all_methods_native_and_independent_references(self):
        self.assertEqual(len(Summaries._summary_specs), 28)
        for _, _, api in self.builds:
            for name, rule in api.summary._summary_specs.items():
                family = next(f for f in sorted(FAMILIES, key=len, reverse=True) if name.startswith(f+'_'))
                method = name[len(family)+1:]
                params = CASES[family]
                result = getattr(api.summary, name)(**params)
                self.assertEqual(result.status, 0)
                for index in range(2):
                    point = {key: value[index] for key, value in params.items()}
                    old = getattr(getattr(api, family), method)(**point)
                    reference = old.outputs if hasattr(old, "outputs") else {"value": old}
                    for key, value in result.outputs.items():
                        np.testing.assert_equal(value[index], reference[key], err_msg=name)
                    expected = None
                    if family == 'dirichlet':
                        expected = getattr(stats.dirichlet(point['alpha']), method)()
                    elif family == 'multinomial':
                        expected = getattr(stats.multinomial(point['n'], point['p']), method)()
                    elif family == 'dirichlet_multinomial':
                        expected = getattr(stats.dirichlet_multinomial(point['alpha'], point['n']), method)()
                    elif family == 'multivariate_hypergeom':
                        expected = getattr(stats.multivariate_hypergeom(point['m'], point['n']), method)()
                    elif family == 'random_table':
                        expected = stats.random_table.mean(point['row'], point['col'])
                    elif family == 'vonmises_fisher':
                        expected = stats.vonmises_fisher(point['mu'], point['kappa']).entropy()
                    elif family in ('wishart', 'invwishart'):
                        expected = getattr(getattr(stats, family)(**point), method)()
                    elif family == 'matrix_normal':
                        expected = stats.matrix_normal(mean=np.zeros((2, 3)), **point).entropy()
                    elif family in ('multivariate_normal', 'multivariate_t'):
                        expected = getattr(stats, family)(**point).entropy()
                    if expected is not None:
                        np.testing.assert_allclose(result.outputs['value'][index], expected,
                            rtol=5e-12, atol=5e-12, err_msg=name)

    def test_broadcast_event_order_and_output_layouts(self):
        for _, _, api in self.builds:
            for order in ('C', 'F'):
                alpha = np.array([[[1., 2., 3.]], [[3., 4., 5.]]], order=order)
                n = np.array([3, 5, 8])
                out = np.empty((2, 3, 3, 3), order=order)
                result = api.summary.dirichlet_multinomial_cov(alpha=alpha, n=n, out={'value': out})
                self.assertIs(result.outputs['value'], out)
                for i in range(2):
                    for j in range(3):
                        expected = api.dirichlet_multinomial.cov(alpha[i, 0], int(n[j]))
                        np.testing.assert_equal(out[i, j], expected)
                pair = api.summary.normal_inverse_gamma_var(mu=[[0.], [2.]], lmbda=1.,
                    a=[1.5, 2., 3.], b=[2., 3., 4.])
                self.assertEqual(pair.outputs['var_x'].shape, (2, 3))
                self.assertTrue(np.isnan(pair.outputs['var_s2'][:, :2]).all())
                np.testing.assert_equal(pair.outputs['var_s2'][:, 2], 4.)
            for array in (np.arange(1., 25.).reshape(2, 4, 3),
                          np.arange(1., 49.).reshape(2, 8, 3)[:, ::2],
                          np.arange(1., 25.).reshape(2, 4, 3).astype('>f8')):
                result = api.summary.dirichlet_mean(alpha=array).outputs['value']
                np.testing.assert_allclose(result, array/array.sum(axis=-1, keepdims=True), rtol=1e-15)
            for rank in range(14):
                alpha = np.ones((1,)*rank+(2,))
                result = api.summary.dirichlet_cov(alpha=alpha).outputs['value']
                self.assertEqual(result.shape, (1,)*rank+(2, 2))
            self.assertEqual(api.summary.normal_inverse_gamma_var().outputs['var_x'].shape, ())

    def test_empty_batches_invalid_slices_and_integer_preflight(self):
        for _, _, api in self.builds:
            for name, rule in api.summary._summary_specs.items():
                family = next(f for f in sorted(FAMILIES, key=len, reverse=True) if name.startswith(f+'_'))
                params = {key: value[:0] for key, value in CASES[family].items()}
                result = getattr(api.summary, name)(**params)
                for key, event in rule['outputs'].items():
                    self.assertEqual(result.outputs[key].shape[0], 0)
            values = np.array([[1., 2., 3.], [1., -2., 3.], [2., 3., 4.]])
            result = api.summary.dirichlet_mean(alpha=values).outputs['value']
            self.assertTrue(np.isnan(result[1]).all())
            for index in (0, 2):
                np.testing.assert_equal(result[index], api.dirichlet.mean(values[index]))
            out = np.full((2, 3), 77.)
            with self.assertRaises(ValueError):
                api.summary.multivariate_hypergeom_mean(m=[[1, 2, 3], [2**31-1, 1, 0]],
                    n=[2, 3], out={'value': out})
            np.testing.assert_equal(out, 77.)
            with self.assertRaises(ValueError):
                api.summary.multinomial_entropy(n=2**31-1, p=[.2, .8])
            native = api.summary.random_table_mean(row=[0, 0], col=[0, 0, 0])
            self.assertTrue(np.isnan(native.outputs['value']).all())
            native = api.summary.vonmises_fisher_entropy(mu=[1., 0., 0.], kappa=0.)
            self.assertTrue(np.isnan(native.outputs['value']))

    def test_shape_type_and_original_alias_guards(self):
        for _, _, api in self.builds:
            for alpha in ([], np.empty((2, 0)), [1+2j, 2.], [True, False]):
                with self.assertRaises((TypeError, ValueError)):
                    api.summary.dirichlet_mean(alpha=alpha)
            for n in (True, 2., 2**63):
                with self.assertRaises((TypeError, ValueError)):
                    api.summary.multinomial_mean(n=n, p=[.2, .8])
            with self.assertRaises(ValueError):
                api.summary.multinomial_mean(n=[2, 3, 4], p=[[.2, .8], [.3, .7]])
            with self.assertRaises(ValueError):
                api.summary.dirichlet_cov(alpha=np.ones((1,)*14+(2,)))
            alpha = np.array([[1., 2., 3.], [3., 4., 5.]])
            for out in ({'value': alpha}, {'typo': np.empty((2, 3))}, {'value': np.empty((2, 2))}):
                with self.assertRaises(ValueError):
                    api.summary.dirichlet_mean(alpha=alpha, out=out)
            shared = np.empty(2)
            with self.assertRaises(ValueError):
                api.summary.normal_inverse_gamma_var(a=[3., 4.], out={'var_x': shared, 'var_s2': shared})
            readonly = np.ones(3); readonly.flags.writeable = False
            self.assertEqual(api.summary.dirichlet_mean(alpha=readonly).outputs['value'].shape, (3,))

    def test_registration(self):
        with patch.object(Library, '__init__', lambda self, *a, **kw: setattr(self, '_library', Mock())):
            api = Scifort('not-loaded')
        self.assertIs(api.summary._bridge, api.summary_batch)
        self.assertEqual(len(api.summary._summary_specs), 28)

    def test_matrix_broadcast_layouts_and_aliases(self):
        for _, _, api in self.builds:
            scale = CASES['wishart']['scale'][:, None]
            for order in ('C', 'F'):
                value = np.empty((2, 3, 2, 2), order=order)
                result = api.summary.wishart_mean(scale=np.array(scale, order=order),
                    df=[4., 7., 11.], out={'value': value})
                self.assertIs(result.outputs['value'], value)
                np.testing.assert_equal(value, scale*np.array([4., 7., 11.])[None, :, None, None])
            for matrix in (scale, np.asfortranarray(scale), scale[..., ::-1, ::-1], scale.astype('>f8')):
                values = api.summary.wishart_var(scale=matrix, df=[4., 7., 11.]).outputs['value']
                for i in range(2):
                    for j, df in enumerate([4., 7., 11.]):
                        np.testing.assert_equal(values[i,j], api.wishart.var(df, matrix[i,0]))
            rowcov = CASES['matrix_normal']['rowcov'][:, None]
            colcov = np.stack([np.eye(3)*s for s in (1., 2., 4.)])
            values = api.summary.matrix_normal_entropy(rowcov=rowcov, colcov=colcov).outputs['value']
            self.assertEqual(values.shape, (2,3))
            for i in range(2):
                for j in range(3):
                    self.assertEqual(values[i,j], api.matrix_normal.entropy(rowcov[i,0],colcov[j]))
            values = api.summary.multivariate_t_entropy(loc=np.zeros((2,1,2)),
                shape=scale, df=[1., 4., np.inf]).outputs['value']
            self.assertEqual(values.shape, (2,3))
            for i in range(2):
                for j, df in enumerate([1., 4., np.inf]):
                    self.assertEqual(values[i,j], api.multivariate_t.entropy(np.zeros(2), scale[i,0], df))
            for bad in (np.ones((2,3)), np.ones((2,0,0)), np.ones((1,)*14+(2,2))):
                with self.assertRaises(ValueError):
                    api.summary.wishart_mean(scale=bad,df=4.)
            with self.assertRaises(ValueError):
                api.summary.multivariate_normal_entropy(mean=np.zeros(3),cov=np.eye(2))
            with self.assertRaises(ValueError):
                api.summary.wishart_mean(scale=scale, df=4., out={'value': scale})
            aliased = np.zeros((2,2,2))
            with self.assertRaises(ValueError):
                api.summary.wishart_mean(scale=aliased, df=4., out={'value': aliased})
            for rank in range(14):
                matrix = np.ones((1,)*rank+(1,1))
                self.assertEqual(api.summary.wishart_mean(scale=matrix, df=3.).outputs['value'].shape,
                                 matrix.shape)

    def test_matrix_native_domains_and_failed_slice_continuation(self):
        for _, _, api in self.builds:
            dfs = np.array([1., 2., 3., 5., 8., np.inf, -np.inf, np.nan])
            scale = np.array([[2.,.3],[.3,1.]])
            for family in ('wishart','invwishart'):
                for method in ('mean','mode','var','entropy'):
                    values = getattr(api.summary,f'{family}_{method}')(scale=scale,df=dfs).outputs['value']
                    for i, df in enumerate(dfs):
                        np.testing.assert_equal(values[i],getattr(getattr(api,family),method)(df,scale))
                    matrices=np.array([scale,[[1.,0.],[0.,-1.]],scale,
                                       [[1.,np.nan],[0.,1.]],scale])
                    result=getattr(api.summary,f'{family}_{method}')(scale=matrices,df=8.)
                    for i, matrix in enumerate(matrices):
                        np.testing.assert_equal(result.outputs['value'][i],
                            getattr(getattr(api,family),method)(8.,matrix))
                    self.assertTrue(np.isnan(result.outputs['value'][[1,3]]).all())
            for family, matrix_arg, vector_arg in [('multivariate_normal','cov','mean'),
                                                  ('multivariate_t','shape','loc')]:
                matrices = np.array([scale, [[1.,0.],[0.,0.]], [[0.,0.],[0.,0.]],
                    [[1.,9.],[.3,1.]], [[1.,np.nan],[0.,1.]], [[1.,0.],[0.,-1.]], scale])
                vectors = np.zeros((len(matrices),2));vectors[-1,0]=np.inf
                params={matrix_arg:matrices,vector_arg:vectors}
                values=getattr(api.summary,f'{family}_entropy')(**params).outputs['value']
                for i in range(len(matrices)):
                    point={k:v[i] for k,v in params.items()}
                    np.testing.assert_equal(values[i],getattr(api,family).entropy(**point))
                self.assertTrue(np.isnan(values[-3:]).all())
                self.assertTrue(np.isfinite(values[:4]).all())
            # Native Student t finite-df singular entropy uses ambient dimension,
            # while the infinity branch delegates to the rank-based normal convention.
            for df in [1., 2., 100., 10000., np.inf, 0., -1., np.nan, -np.inf]:
                expected=api.multivariate_t.entropy(np.zeros(2),np.diag([1.,0.]),df)
                value=api.summary.multivariate_t_entropy(loc=np.zeros(2),shape=np.diag([1.,0.]),df=df)
                np.testing.assert_equal(value.outputs['value'],expected)
            self.assertEqual(api.summary.multivariate_t_entropy(loc=np.zeros(2),shape=scale).outputs['value'],
                             api.multivariate_t.entropy(np.zeros(2),scale,1.))
            rowcov=np.stack([scale,np.diag([1.,0.]),scale])
            values=api.summary.matrix_normal_entropy(rowcov=rowcov,colcov=np.eye(3)).outputs['value']
            self.assertTrue(np.isfinite(values[[0,2]]).all())
            self.assertTrue(np.isnan(values[1]))
            # Reject oversized event storage even in a zero-length batch.
            enormous=np.broadcast_to(np.array(1.),(0,46341,46341))
            with self.assertRaises(ValueError):
                api.summary.wishart_entropy(scale=enormous,df=np.empty(0))

    def test_c_cpp_and_native_clients(self):
        config = json.loads((ROOT/'bindings/cabi_config/summary_batch.json').read_text())
        config['subroutines'].update(json.loads((ROOT/'bindings/cabi_config/matrix_summary_batch.json').read_text())['subroutines'])
        source = '''#include "scifort_generated_summary_batch.h"
#include "scifort_generated_dirichlet.h"
#include "scifort_generated_matrix_summary_batch.h"
#include "scifort_generated_wishart.h"
#include <math.h>
#include <limits.h>
int main(void) {
  double reals[256] = {0}; int integers[256] = {0}; int status;
'''
        for native, rule in config['subroutines'].items():
            name = native.removeprefix('summary_')
            spec = _generated.Summary_batch._specs[name]
            dims = [str(dim['minimum']) for dim in rule['dimensions']]
            arrays = [f"&{'integers' if spec['metadata'][arg]['category']=='integer' else 'reals'}[{16*i}]"
                      for i, arg in enumerate(rule['shapes'])]
            args = [*dims, *arrays, '&status']
            source += f"  {rule['symbol']}({', '.join(args)});\n  if(status) return 1;\n"
            args[0] = '-1'
            source += f"  {rule['symbol']}({', '.join(args)});\n  if(status != 1) return 2;\n"
        source += '''  {
    double alpha[9]={1.,2.,3.,-1.,2.,3.,2.,4.,6.}, values[9], reference[3];
    scifort_dirichlet_mean_batch_f64(3, 3, alpha, values, &status);
    if(status) return 3;
    for(int j=0;j<3;++j) {
      scifort_dirichlet_mean_f64(3, &alpha[3*j], reference, &status);
      if(status) return 4;
      for(int i=0;i<3;++i) {
        if(isnan(reference[i]) ? !isnan(values[3*j+i]) : reference[i]!=values[3*j+i]) return 5;
      }
    }
    scifort_dirichlet_cov_batch_f64(46341, 0, alpha, values, &status);
    if(status!=1) return 6;
    int m[3]={INT_MAX,1,0}, n[1]={1};
    values[0]=77.;
    scifort_multivariate_hypergeom_mean_batch_f64(3, 1, m, n, values, &status);
    if(status!=2 || values[0]!=77.) return 7;
    double scale[8]={2.,.3,.3,1.,1.,-.2,-.2,3.}, df[2]={7.,9.};
    scifort_wishart_mean_batch_f64(2,2,df,scale,values,&status);
    if(status) return 8;
    for(int j=0;j<2;++j) {
      double ref[4];
      scifort_wishart_mean_f64(2,df[j],&scale[4*j],ref,&status);
      if(status) return 9;
      for(int i=0;i<4;++i) if(values[4*j+i]!=ref[i]) return 10;
    }
    values[0]=77.;
    scifort_wishart_mean_batch_f64(46341,0,df,scale,values,&status);
    if(status!=1 || values[0]!=77.) return 11;
    scifort_matrix_normal_entropy_batch_f64(2,46341,0,scale,scale,values,&status);
    if(status!=1 || values[0]!=77.) return 12;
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
                client = folder/('summary_batch_client'+suffix)
                executable = folder/('summary_batch_'+compiler+'.exe')
                client.write_text(source)
                run([compiler, standard, '-Wall', '-Wextra', '-Werror', '-I', ROOT/'include',
                     client, *libraries, '-lm', '-o', executable])
                run([executable], env=env)
            for name in ('test_summary_batch_c_api','test_matrix_summary_batch_c_api'):
                executable = folder/(name+'.exe')
                run([meta['compiler_path'], *meta['flags'], '-I', folder,
                     '-I', Path(meta['baseline_library']).parent, ROOT/'test'/(name+'.f90'),
                     *libraries, '-o', executable])
                run([executable], env=env)


if __name__ == '__main__':
    unittest.main()
