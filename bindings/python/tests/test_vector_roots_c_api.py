# SPDX-License-Identifier: MIT
"""Generated vector solvers preserve every native field and callback error identity."""
import ctypes as C
import importlib
import json
import os
import re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import unittest
import numpy as np
from scifort.vector_roots import VectorRoots
import test_quadrature_c_api as fixture


class VectorRootsTests(unittest.TestCase):
    methods = ('fsolve', 'broyden1', 'broyden2', 'anderson', 'linearmixing',
               'diagbroyden', 'excitingmixing')
    roots = tuple('src/c_api/generated/'+stem+'_generated.f90' for stem in
                  ('vector_root_ownership', 'vector_root_solvers', 'vector_root_results',
                   'vector_root_dispatch'))
    build_label = os.environ.get('SCIFORT_VECTOR_ROOT_BUILD_LABEL', 'vector-roots')

    @classmethod
    def setUpClass(cls):
        package = os.environ.get('SCIFORT_VECTOR_ROOT_PACKAGE', 'scifort')
        generated = importlib.import_module(package+'._generated')
        original, plan = fixture._generated, fixture.PLAN
        fixture._generated = SimpleNamespace(Quadrature=generated.Vector_roots)
        selected = os.environ.get('SCIFORT_VECTOR_ROOT_PLAN')
        if selected:
            fixture.PLAN = json.loads((fixture.ROOT/selected).read_text())
        try:
            fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:
            fixture._generated, fixture.PLAN = original, plan
        cls.api = VectorRoots(SimpleNamespace(vector_roots=cls.raw))
        reference = cls.folder/('vector-root-reference-'+cls.__name__+
                               ('.dll' if os.name == 'nt' else '.so'))
        fixture.run([cls.compiler, *cls.flags, '-shared', '-fPIC', '-I', cls.folder,
                     '-J', cls.folder, fixture.ROOT/'test/vector_root_reference.f90',
                     *cls.objects, '-o', reference], cwd=cls.folder)
        cls.reference_library = C.CDLL(str(reference))
        cls.reference = cls.reference_library.vector_root_reference
        cls.reference.argtypes = [C.c_int, C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc, ndim=1, flags='C_CONTIGUOUS')]
        cls.reference.restype = None

    @staticmethod
    def residual(x):
        if x.flags.writeable:
            raise AssertionError('callback input must be read-only')
        return np.array([1., 2.])-x

    def test_all_fields_match_native_with_optional_callbacks_present_and_absent(self):
        for which, name in enumerate(self.methods):
            for custom in (0, 1):
                with self.subTest(method=name, custom=custom):
                    data = np.zeros(15)
                    counts = np.zeros(13, dtype=np.intc)
                    text = np.zeros(176, dtype=np.intc)
                    self.reference(which, custom, data, counts, text)
                    options = ({} if name == 'fsolve' else
                               dict(alpha=1., maxiter=100, f_tol=1e-10))
                    if custom:
                        if name == 'fsolve':
                            options['jac'] = lambda x: -np.eye(x.size)
                        else:
                            options['tol_norm'] = lambda x: np.max(np.abs(x))
                    value = getattr(self.api, name)(self.residual, [0., 0.], **options)
                    for field, expected in zip(('nfev', 'njev', 'nit', 'status', 'success'), counts):
                        self.assertEqual(getattr(value, field), expected)
                    for field, start, shape in (
                            ('x', 0, (counts[5],)), ('fun', 2, (counts[6],)),
                            ('fjac', 4, tuple(counts[7:9])), ('r', 8, (counts[9],)),
                            ('qtf', 11, (counts[10],)), ('ipvt', 13, (counts[11],))):
                        expected = data[start:start+int(np.prod(shape))].reshape(shape, order='F')
                        np.testing.assert_array_equal(getattr(value, field), expected)
                        self.assertFalse(getattr(value, field).flags.writeable)
                    self.assertEqual(value.method, ''.join(map(chr, text[:16])).rstrip())
                    self.assertEqual(value.message, ''.join(map(chr, text[16:])).rstrip())

    def test_transport_errors_preserve_previous_owner_and_exception_identity(self):
        handle = self.raw.root_result_create().outputs['handle']
        try:
            self.assertEqual(self.raw.fsolve(self.residual, [0., 0.], destination=handle).status, 0)
            baseline = self.raw.result_x(handle, capacity_1=2).outputs['value'].copy()
            for name in self.methods:
                error = KeyboardInterrupt(name)
                calls = []
                def fail(x):
                    calls.append(x.size)
                    raise error
                try:
                    getattr(self.raw, name)(fail, [0., 0.], destination=handle)
                except KeyboardInterrupt as caught:
                    self.assertIs(caught, error)
                else:
                    self.fail('callback exception was lost')
                self.assertEqual(calls, [2])
                np.testing.assert_array_equal(
                    self.raw.result_x(handle, capacity_1=2).outputs['value'], baseline)
            for name, parameter in (('fsolve', 'jac'), ('broyden1', 'tol_norm')):
                error = RuntimeError(parameter)
                def fail_optional(x):
                    raise error
                try:
                    getattr(self.api, name)(self.residual, [0., 0.], **{parameter: fail_optional})
                except RuntimeError as caught:
                    self.assertIs(caught, error)
                else:
                    self.fail('optional callback exception was lost')
        finally:
            handle.close()

    def test_numerical_failure_empty_shapes_options_and_capacity_queries(self):
        for name in self.methods:
            result = getattr(self.api, name)(self.residual, [])
            self.assertFalse(result.success)
            self.assertEqual(result.x.size, 0)
            self.assertTrue(result.message)
        result = self.api.broyden1(lambda x: x*x+1., [1., 2.], maxiter=1)
        self.assertFalse(result.success)
        self.assertGreater(result.nfev, 0)
        self.assertEqual(result.fun.shape, (2,))
        for reduction in ('restart', 'simple', 'svd'):
            value = self.api.broyden1(self.residual, [0., 0.], alpha=1.,
                                     reduction_method=reduction, max_rank=2, line_search='none')
            self.assertTrue(value.success)
        with self.assertRaises(ValueError):
            self.api.broyden1(self.residual, [0.], line_search='unknown')
        # Optional band/diag extents retain native validation and numerical diagnostics.
        result = self.api.fsolve(self.residual, [0., 0.], band=[0], diag=[1., 1.])
        self.assertFalse(result.success)

    def test_nested_and_concurrent_independent_calls(self):
        def nested(x):
            inner = self.api.fsolve(self.residual, [0., 0.])
            self.assertTrue(inner.success)
            return inner.x-x
        result = self.api.broyden1(nested, [0., 0.], alpha=1.)
        np.testing.assert_allclose(result.x, [1., 2.], atol=1e-12)
        def work(index):
            name = self.methods[index % len(self.methods)]
            options = {} if name == 'fsolve' else dict(alpha=1.)
            result = getattr(self.api, name)(self.residual, [0., 0.], **options)
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.x, [1., 2.], atol=1e-10)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(work, range(21)))

    def test_strict_c_and_cpp_clients(self):
        header = (fixture.ROOT/'include/scifort_generated_vector_root_solvers.h').read_text()
        def call(name, **overrides):
            symbol = 'scifort_vector_roots_'+name+'_f64'
            declaration = re.search(r'void '+symbol+r'\(([^;]+)\);', header)[1]
            names = re.findall(r'\barg_(\w+)\b', declaration)
            values = dict(n='2', n_band='0', n_diag='0', fun='residual',
                          fun_context='&fail', x0='initial', jac='NULL', jac_context='NULL',
                          tol_norm='NULL', tol_norm_context='NULL', band='band', diag='diag',
                          destination='handle', status='&status', alpha='1', has_alpha='1')
            values.update(overrides)
            return symbol+'('+','.join(values.get(n, '0') for n in names)+');'
        client = [
            '#include "scifort_generated_vector_root_ownership.h"',
            '#include "scifort_generated_vector_root_solvers.h"',
            '#include "scifort_generated_vector_root_results.h"',
            'static int residual(int n,const double*x,int m,double*y,void*context){',
            'if(*(int*)context){return 17;}if(n!=2||m!=2){return 18;}',
            'y[0]=1-x[0];y[1]=2-x[1];return 0;}',
            'int main(void){void*handle=NULL;int status=0,fail=0,band[1]={0},used=0;',
            'double initial[2]={0,0},diag[1]={1},values[3]={91,92,93};',
            'scifort_vector_root_result_create(&handle,&status);if(status||!handle)return 1;']
        for index, name in enumerate(self.methods):
            client += ['fail=0;', call(name), 'if(status)return '+str(10+index)+';',
                'scifort_vector_roots_result_x(3,handle,values,&used,&status);',
                'if(status||used!=2||values[0]!=1||values[1]!=2||values[2]!=0)return 30;',
                'fail=1;', call(name), 'if(status!=8)return 31;',
                'scifort_vector_roots_result_x(3,handle,values,&used,&status);',
                'if(status||values[0]!=1||values[1]!=2)return 32;']
        client += [call('fsolve', n='46341'), 'if(status!=9)return 40;',
                   'scifort_vector_root_result_destroy(&handle,&status);',
                   'if(status||handle){return 41;}return 0;}']
        source = self.folder/'vector-root-client.c'
        source.write_text('\n'.join(client)+'\n', encoding='ascii')
        for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
            command = Path(self.compiler).with_name(compiler+('.exe' if os.name == 'nt' else ''))
            if not command.exists():
                self.fail('C/C++ compiler missing: '+str(command))
            executable = self.folder/(compiler+'-vector-root.exe')
            fixture.run([command, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra',
                         '-Werror', '-I', fixture.ROOT/'include', source, self.path,
                         '-o', executable], cwd=self.folder)
            fixture.run([executable], cwd=self.folder, env=self.environment)


if __name__ == '__main__':
    unittest.main()
