# SPDX-License-Identifier: MIT
"""Per-group invalidation preserves full rendering and validation semantics."""
import copy
import json
import os
import shutil
from pathlib import Path
import unittest
from unittest.mock import patch
import test_optional_arrays as fixture
import generate_arrays
import generate
import generate_python
from generation_cache import GenerationCache
import python_array_cache
import generation_cache


class ArrayGroupCacheTests(unittest.TestCase):
    def setUp(self):
        self.fixture = fixture.OptionalArrayTests()
        self.fixture.setUp(); self.addCleanup(self.fixture.doCleanups)
        self.root, self.policy = self.fixture.root, self.fixture.policy
        self.config = self.fixture.config
        self.other = copy.deepcopy(self.config)
        self.other.update(source='other.f90', module='example_other', wrapper_module='example_other_api',
                          header_guard='EXAMPLE_OTHER_H', outputs=dict(fortran='other_adapter.f90',
                          header='other.h', coverage='other_coverage.json'))
        self.other['subroutines']['summarize']['symbol'] = 'example_other_summary'
        (self.root/'other.f90').write_text(fixture.SOURCE.replace('example_optional', 'example_other'))
        self.policy['array_groups']['other'] = dict(manifests=['other.json'], defaults={})
        self.directory = self.root/'cache'
        self.save()

    def save(self):
        for name, value in (('arrays.json', self.config), ('other.json', self.other),
                            ('python.json', self.policy)):
            (self.root/name).write_text(json.dumps(value))

    def collect(self, *, cached=True, readonly=False):
        self.save()
        with GenerationCache(self.directory, readonly=readonly) as cache:
            result = generate_arrays.prepare(self.policy, self.root, generate_python.py_name,
                                             _cache_groups=cached)
        return result, cache

    def test_cold_warm_disabled_and_metadata_types_are_identical(self):
        expected = self.collect(cached=False)[0]
        cold, _ = self.collect()
        self.assertEqual(cold, expected)
        with patch.object(generate_arrays, '_prepare', side_effect=AssertionError('unexpected render')):
            warm, cache = self.collect()
        self.assertEqual(warm, expected); self.assertEqual(cache.stats['parses'], 0)
        data = {'tuple': (1, [2, {'dict': True}]), (2, 3): {4: None}, 'list': ['tuple', 8]}
        self.assertEqual(python_array_cache._unpack(python_array_cache._pack(data)), data)

    def test_only_changed_source_renders_even_with_preserved_mtime(self):
        self.collect()
        source = self.root/'optional.f90'; stamp = source.stat()
        source.write_text(source.read_text()+'! changed numerical source provenance\n')
        os.utime(source, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        with patch.object(generate_arrays, '_prepare', wraps=generate_arrays._prepare) as render:
            actual, cache = self.collect()
        self.assertEqual([list(c.args[0]['array_groups']) for c in render.call_args_list], [['optional']])
        self.assertGreater(cache.stats['parses'], 0)
        self.assertEqual(actual, self.collect(cached=False)[0])

    def test_group_options_manifest_and_scalar_collision_invalidate(self):
        self.collect()
        self.policy['array_groups']['optional']['input_names'] = {'summarize': {'x': 'observations'}}
        with patch.object(generate_arrays, '_prepare', wraps=generate_arrays._prepare) as render:
            actual, _ = self.collect()
        self.assertEqual([list(c.args[0]['array_groups']) for c in render.call_args_list], [['optional']])
        self.assertEqual(actual, self.collect(cached=False)[0])
        self.other['subroutines']['summarize']['symbol'] = 'changed_other'
        with patch.object(generate_arrays, '_prepare', wraps=generate_arrays._prepare) as render:
            actual, _ = self.collect()
        self.assertEqual([list(c.args[0]['array_groups']) for c in render.call_args_list], [['other']])
        self.assertEqual(actual, self.collect(cached=False)[0])
        self.policy['groups']['other'] = self.policy['groups']['arithmetic']
        with self.assertRaisesRegex(ValueError, 'reserved or duplicate'): self.collect()

    def test_whole_python_policy_changes_reuse_groups(self):
        with GenerationCache(self.directory):
            first = generate_python.artifacts(self.root/'python.json', self.root)
        self.policy['output_directory'] = 'moved/example'; self.save()
        with patch.object(generate_arrays, '_prepare', side_effect=AssertionError('unexpected group render')):
            with GenerationCache(self.directory) as cache:
                moved = generate_python.artifacts(self.root/'python.json', self.root)
        # The scalar arithmetic provider is still rendered by the enclosing
        # generator. The two unchanged array groups must not be reparsed.
        self.assertEqual(cache.stats['parses'], 1)
        a = {p.name: text for p, text in first.items()}
        b = {p.name: text for p, text in moved.items()}
        self.assertEqual(a, b)

    def test_custom_formatters_remain_uncached(self):
        self.collect()
        calls = []
        def formatter(name):
            calls.append(name)
            return generate_python.py_name(name)
        with GenerationCache(self.directory):
            first = generate_arrays.prepare(self.policy, self.root, formatter)
            count = len(calls)
            second = generate_arrays.prepare(self.policy, self.root, formatter)
        self.assertGreater(count, 0); self.assertEqual(len(calls), 2*count)
        self.assertEqual(first, second)
        def reject(name): raise ValueError('custom validation still executes')
        with GenerationCache(self.directory), self.assertRaisesRegex(ValueError, 'custom validation'):
            generate_arrays.prepare(self.policy, self.root, reject)

    def test_release_policy_and_declarations_are_dependencies(self):
        # A borrowed handle can refer directly to an independent release
        # manifest without adding a Python owner group.
        owner = dict(schema_version=2, source='release.f90', module='example_release',
            kind_module='iso_c_binding', kind_name='c_double', wrapper_module='example_release_api',
            header_guard='EXAMPLE_RELEASE_H', functions={}, excluded={}, argument_docs={},
            subroutines=dict(release=dict(symbol='example_release_value', dimensions=[], shapes={},
                status_argument='status', invalid_status=9, scalar_only=True, shape_contract=True,
                description='Release one independent owner.',
                argument_docs=dict(handle='owner to release', status='call status'),
                opaque_handles=dict(handle=dict(type='value', release_symbol='example_release_value')))),
            outputs=dict(fortran='release_adapter.f90', header='release.h', coverage='release_coverage.json'))
        (self.root/'release.f90').write_text('''module example_release
 use iso_c_binding,only:c_ptr,c_null_ptr,c_double
 implicit none
 private
 public::release
contains
 subroutine release(handle,status)
  type(c_ptr),intent(inout)::handle !! released owner
  integer,intent(out)::status !! call status
  handle=c_null_ptr
  status=0
 end subroutine
end module
''')
        (self.root/'release.json').write_text(json.dumps(owner))
        source = self.root/'optional.f90'
        text = source.read_text().replace('only: c_double', 'only: c_double,c_ptr')
        text = text.replace('summarize(x,total,status,mean,cov)', 'summarize(x,total,status,mean,cov,handle)')
        text = text.replace('    real(c_double), intent(out) :: total',
            '    type(c_ptr), intent(in) :: handle !! borrowed value handle\n    real(c_double), intent(out) :: total')
        source.write_text(text)
        self.config['argument_docs']['handle'] = 'borrowed value handle'
        self.config['subroutines']['summarize']['opaque_handles'] = dict(
            handle=dict(type='value', release_symbol='example_release_value'))
        self.config['opaque_releases'] = ['release.json']; self.collect()
        for change in ('source', 'policy'):
            if change == 'source':
                p = self.root/'release.f90'; p.write_text(p.read_text()+'! revised release implementation\n')
            else:
                owner['subroutines']['release']['description'] = 'Updated release contract.'
                (self.root/'release.json').write_text(json.dumps(owner))
            with patch.object(generate_arrays, '_prepare', wraps=generate_arrays._prepare) as render:
                actual, _ = self.collect()
            self.assertEqual([list(c.args[0]['array_groups']) for c in render.call_args_list], [['optional']])
            self.assertEqual(actual, self.collect(cached=False)[0])

    def test_invalid_settings_and_readonly_do_not_hide_changes(self):
        self.collect()
        before = {p:p.read_bytes() for p in self.directory.glob('*')}
        self.config['subroutines']['summarize']['symbol'] = 'readonly_new_symbol'
        actual, cache = self.collect(readonly=True)
        self.assertGreater(cache.stats['misses'], 0)
        self.assertEqual(before, {p:p.read_bytes() for p in self.directory.glob('*')})
        self.assertEqual(actual, self.collect(cached=False)[0])
        self.policy['array_groups']['other']['defaults'] = {'missing': {}}
        with self.assertRaises(ValueError): self.collect()

    def test_corrupt_group_records_are_not_repaired_in_readonly_mode(self):
        expected, _ = self.collect()
        files = []
        for path in self.directory.glob('*.json'):
            record = json.loads(path.read_text())
            if isinstance(record['result'], dict) and 'metadata' in record['result']:
                files.append(path)
        self.assertEqual(len(files), 2)
        for path in files: path.write_text('{broken')
        before = {p:p.read_bytes() for p in self.directory.glob('*')}
        actual, _ = self.collect(readonly=True)
        self.assertEqual(actual, expected)
        self.assertEqual(before, {p:p.read_bytes() for p in self.directory.glob('*')})
        self.collect()
        path = files[0]; record = json.loads(path.read_text())
        record['result']['metadata'] = ['executable', 'not allowed']
        record['checksum'] = generation_cache.digest(record['result'])
        path.write_text(json.dumps(record))
        with self.assertRaisesRegex(ValueError, 'metadata tag'): self.collect(readonly=True)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_cached_groups_compile_and_execute_from_c_cpp_and_python(self):
        from test_generator import run
        with GenerationCache(self.directory):
            generate_python.artifacts(self.root/'python.json', self.root)
        self.policy['output_directory'] = 'compiled/example'; self.save()
        with patch.object(generate_arrays, '_prepare', side_effect=AssertionError('unexpected render')):
            with GenerationCache(self.directory):
                outputs = generate_python.artifacts(self.root/'python.json', self.root)
        outputs.update(generate.generate(self.config, self.root))
        outputs.update(generate.generate(self.other, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True); path.write_text(text, encoding='ascii')
        script = '''import sys,ctypes as C
import numpy as np
sys.path.insert(0,sys.argv[1]);from example import _generated
for cls in (_generated.Optional,_generated.Other):
 api=cls(C.CDLL(sys.argv[2]))
 for mean in (None,[4.,5.]):
  for cov in (None,np.eye(2)):
   r=api.summarize([1.,2.],mean,cov)
   assert r.status==0 and r.outputs['total']==3+109*(mean is not None)+202*(cov is not None)
'''
        (self.root/'cached-check.py').write_text(script, encoding='ascii')
        (self.root/'cached-client.c').write_text('''#include "adapter.h"
#include "other.h"
int main(void){
 double x[2]={1,2},mean[2]={4,5},cov[4]={1,0,0,1},total=0;int status=-1;
 example_summary(2,x,&total,&status,1,mean,1,cov);
 if(status||total!=314)return 1;
 example_other_summary(2,x,&total,&status,0,mean,0,cov);
 return status||total!=3;
}
''', encoding='ascii')
        for name, flags in (('checked', ['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),
                            ('optimized', ['-O3'])):
            folder = self.root/name; folder.mkdir()
            library = folder/('cached.dll' if os.name=='nt' else 'cached.so')
            run(['gfortran', *flags, '-std=f2018', '-Werror=implicit-interface', '-shared', '-fPIC',
                 self.root/'optional.f90', self.root/'other.f90', self.root/'adapter.f90',
                 self.root/'other_adapter.f90', '-o', library], folder)
            for compiler, standard in (('gcc','c11'), ('g++','c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', self.root, self.root/'cached-client.c', library, '-o', exe], folder)
                    run([exe], folder)
            run(['python', self.root/'cached-check.py', self.root/'compiled', library], folder)


if __name__ == '__main__': unittest.main()
