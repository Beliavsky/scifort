# SPDX-License-Identifier: MIT
"""Cache reproducibility, invalidation, global checks and non-writing checks."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest
from unittest.mock import patch

import test_pipeline as fixtures
from test_generator import fixture_config
import generate
import generation_cache
import pipeline


class CacheTests(unittest.TestCase):
    def test_parser_tree_lru_releases_unused_sources_and_reparses_identically(self):
        import tempfile
        with tempfile.TemporaryDirectory() as temporary:
            sources = []
            for name in ('first', 'second', 'third'):
                path = Path(temporary)/(name+'.f90')
                path.write_text('module '+name+'\nimplicit none\nend module\n')
                sources.append(path)
            with generation_cache.GenerationCache(max_trees=2) as cache:
                first = generation_cache.parse_source(sources[0])
                second = generation_cache.parse_source(sources[1])
                self.assertIs(generation_cache.parse_source(sources[0]), first)
                generation_cache.parse_source(sources[2])
                self.assertEqual(len(cache.trees), 2)
                self.assertNotIn(second, cache.trees.values())
                reparsed = generation_cache.parse_source(sources[1])
                self.assertIsNot(reparsed, second)
                self.assertEqual(str(reparsed), str(second))
                self.assertEqual(cache.stats['parses'], 4)
                self.assertEqual(cache.stats['memory_hits'], 1)
            for limit, expected in ((0, 0), (None, 3)):
                with generation_cache.GenerationCache(max_trees=limit) as cache:
                    for path in sources:
                        generation_cache.parse_source(path)
                    self.assertEqual(len(cache.trees), expected)
            for invalid in (-1, True, 1.5, '2'):
                with self.assertRaises(ValueError):
                    generation_cache.GenerationCache(max_trees=invalid)

    def test_parser_tree_limits_preserve_all_pipeline_artifacts(self):
        expected, _ = self.collect(directory=False)
        for limit in (0, 1, 2, None):
            with generation_cache.GenerationCache(max_trees=limit):
                self.assertEqual(pipeline.artifacts(self.path, self.root), expected)

    def setUp(self):
        self.fixture = fixtures.PipelineTests('test_missing_ambiguous_and_cyclic_dependencies')
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.root, self.path = self.fixture.root, self.fixture.path
        self.directory = self.root/'cache'

    def collect(self, *, readonly=False, directory=True):
        with generation_cache.GenerationCache(self.directory if directory else None, readonly=readonly) as cache:
            result = pipeline.artifacts(self.path, self.root)
        return result, cache

    def snapshot(self):
        return {str(p.relative_to(self.directory)): (p.read_bytes(), p.stat().st_mtime_ns)
                for p in self.directory.glob('*') if p.is_file()}

    def write_outputs(self, outputs):
        for path, value in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(value, encoding='utf-8')

    def test_cold_warm_and_current_run_only_are_byte_identical(self):
        cold, first = self.collect()
        self.assertGreater(first.stats['parses'], 0)
        with patch.object(generate, '_generate', side_effect=AssertionError('unexpected regeneration')):
            warm, second = self.collect()
        self.assertEqual(cold, warm)
        self.assertEqual(second.stats['parses'], 0)
        self.assertGreater(second.stats['disk_hits'], 0)
        plain, third = self.collect(directory=False)
        self.assertEqual(cold, plain)
        self.assertEqual(third.stats['disk_hits'], 0)
        self.assertGreater(third.stats['memory_hits'], 0)
        self.assertFalse((self.root/'generated/api.f90').exists())

    def test_source_change_invalidates_even_when_mtime_is_preserved(self):
        before, _ = self.collect()
        path = self.root/'source/unrelated_filename.f90'
        stat = path.stat()
        path.write_text(path.read_text()+'! numerical body changed\n')
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        after, cache = self.collect()
        self.assertNotEqual(before[self.root/'coverage.json'], after[self.root/'coverage.json'])
        self.assertGreater(cache.stats['parses'], 0)
        self.assertEqual(after, self.collect(directory=False)[0])

    def test_new_duplicate_provider_is_not_hidden_by_a_warm_cache(self):
        self.collect()
        original = self.snapshot()
        dependency = self.root/'source/dependency.f90'
        (self.root/'source/duplicate.f90').write_bytes(dependency.read_bytes())
        with self.assertRaisesRegex(ValueError, 'ambiguous provider'):
            self.collect()
        self.assertEqual(original, self.snapshot())

    def test_changed_dependency_and_missing_source_are_not_hidden(self):
        self.collect()
        before = self.snapshot()
        dep = self.root/'source/dependency.f90'
        text = dep.read_text()
        dep.write_text(text.replace('module numeric_support', 'module numeric_support\nuse missing_module', 1))
        with self.assertRaisesRegex(ValueError, 'missing provider'):
            self.collect()
        self.assertEqual(before, self.snapshot())
        dep.unlink()
        with self.assertRaisesRegex(ValueError, 'missing provider'):
            self.collect()
        self.assertEqual(before, self.snapshot())

    def test_changed_manifest_and_python_policy_invalidate(self):
        old, _ = self.collect()
        manifest = self.root/'manifest.json'
        value = json.loads(manifest.read_text())
        value['functions']['affine']['symbol'] = 'new_affine'
        manifest.write_text(json.dumps(value))
        changed, _ = self.collect()
        self.assertNotEqual(old[self.root/'generated/api.f90'], changed[self.root/'generated/api.f90'])
        policy = self.root/'python.json'
        value = json.loads(policy.read_text())
        value['groups']['arithmetic']['defaults']['shift'] = 2.
        policy.write_text(json.dumps(value))
        final, _ = self.collect()
        self.assertNotEqual(changed[self.root/'python/example/_generated.py'], final[self.root/'python/example/_generated.py'])
        self.assertEqual(final, self.collect(directory=False)[0])

    def test_cross_manifest_symbol_collision_still_fails(self):
        self.collect()
        before = self.snapshot()
        second = json.loads((self.root/'manifest.json').read_text())
        second['wrapper_module'] = 'another_wrapper'
        second['outputs'] = dict(fortran='generated/other.f90', header='include/other.h', coverage='other.json')
        (self.root/'other.json').write_text(json.dumps(second))
        (self.root/'batch.json').write_text('["manifest.json", "other.json"]')
        with self.assertRaisesRegex(ValueError, 'duplicate generated C symbol'):
            self.collect()
        self.assertEqual(before, self.snapshot())

    def test_corrupt_records_are_recomputed_without_repair_in_readonly_mode(self):
        expected, _ = self.collect()
        for path in self.directory.glob('*.json'):
            path.write_text('{broken')
        before = self.snapshot()
        actual, cache = self.collect(readonly=True)
        self.assertEqual(expected, actual)
        self.assertEqual(before, self.snapshot())
        self.assertEqual(cache.stats['disk_hits'], 0)
        self.assertGreater(cache.stats['misses'], 0)
        repaired, _ = self.collect()
        self.assertEqual(expected, repaired)
        self.assertTrue(all(json.loads(p.read_text())['schema'] == generation_cache.SCHEMA
                            for p in self.directory.glob('*.json')))

    def test_tool_and_parser_fingerprint_invalidate_cache(self):
        expected, _ = self.collect()
        with patch.object(generation_cache.fparser, '__version__', 'different-parser'):
            result, cache = self.collect()
        self.assertEqual(result, expected)
        self.assertEqual(cache.stats['disk_hits'], 0)
        with patch.object(generation_cache, 'tool_fingerprint', return_value='changed-tools'):
            result, cache = self.collect()
        self.assertEqual(result, expected)
        self.assertEqual(cache.stats['disk_hits'], 0)

    def test_lf_and_crlf_have_identical_cache_keys_and_outputs(self):
        expected, _ = self.collect()
        for path in (self.root/'source').glob('*.f90'):
            path.write_bytes(path.read_text().replace('\n', '\r\n').encode())
        actual, cache = self.collect()
        self.assertEqual(expected, actual)
        self.assertEqual(cache.stats['parses'], 0)

    def test_checks_do_not_create_cache_or_modify_warm_cache(self):
        outputs, _ = self.collect(directory=False)
        self.write_outputs(outputs)
        command = [sys.executable, str(Path(pipeline.__file__)), str(self.path), '--root', str(self.root),
                   '--cache-dir', str(self.directory), '--check', '--timing']
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        self.assertFalse(self.directory.exists())
        self.collect()
        before = self.snapshot()
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        self.assertIn('Elapsed:', result.stdout)
        self.assertEqual(before, self.snapshot())
        stale = self.root/'generated/api.f90'
        stale.write_text('sentinel')
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('stale', result.stderr)
        self.assertEqual(stale.read_text(), 'sentinel')
        self.assertEqual(before, self.snapshot())

    def test_no_cache_cli_and_new_tool_files_are_protected(self):
        command = [sys.executable, str(Path(pipeline.__file__)), str(self.path), '--root', str(self.root),
                   '--cache-dir', str(self.directory), '--no-cache']
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        self.assertFalse(self.directory.exists())
        config = json.loads(self.path.read_text())
        config['build_manifest'] = str(Path(generation_cache.__file__).resolve())
        self.path.write_text(json.dumps(config))
        with self.assertRaisesRegex(ValueError, 'overwrite'):
            self.collect()
        self.assertFalse(self.directory.exists())

    def test_cached_artifact_results_are_not_mutable_shared_objects(self):
        with generation_cache.GenerationCache() as cache:
            value = cache.memo('example', ['input'], lambda: dict(items=[1]))
            value['items'].append(2)
            self.assertEqual(cache.memo('example', ['input'], lambda: None), dict(items=[1]))

    def test_includes_bypass_untracked_artifact_caching(self):
        config = fixture_config()
        config['source'] = 'source/unrelated_filename.f90'
        source = self.root/config['source']
        source.write_text(source.read_text()+"include 'external.inc'\n")
        calls = []
        with generation_cache.GenerationCache(self.directory):
            for _ in range(2):
                generation_cache.generated(config, self.root, lambda: calls.append(1) or {})
        self.assertEqual(len(calls), 2)
        self.assertFalse(self.directory.exists())

    def test_existing_include_is_not_expanded_before_detection(self):
        included = self.root/'declarations.inc'
        included.write_text('integer :: hidden_input\n')
        text = "module included\nimplicit none\ninclude '"+included.as_posix()+"'\nend module\n"
        self.assertFalse(generation_cache.cacheable_source(text))
        self.assertTrue(generation_cache.cacheable_source('logical :: include_upper\ninclude_upper = .false.\n'))
        self.assertTrue(generation_cache.cacheable_source('! includes a description\nmodule example\nend module\n'))
        source = self.root/'source/included.f90'
        source.write_text(text)
        with generation_cache.GenerationCache(self.directory), self.assertRaisesRegex(ValueError, 'INCLUDE'):
            pipeline.build_plan([source], ['source'], self.root, {})


if __name__ == '__main__':
    unittest.main()
