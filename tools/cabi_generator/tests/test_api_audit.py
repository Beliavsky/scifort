# SPDX-License-Identifier: MIT
"""Public API candidates, conservative bridge reachability and incomplete inputs."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from test_generator import HERE
sys.path.insert(0, str(HERE.parent))
import audit
import generation_cache


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.source = self.root/'arithmetic.f90'
        self.source.write_bytes((HERE/'fixtures/arithmetic.f90').read_bytes())
        self.bridge = self.root/'bridge.f90'
        self.bridge.write_text('''module bridge
use, intrinsic :: iso_c_binding, only: c_double
use example_arithmetic, only: f => affine
implicit none
private
public :: forwarding
contains
pure function forwarding(x) result(y)
real(c_double),intent(in)::x
real(c_double)::y
y=f(x,0.0_c_double,1.0_c_double)
end function
end module
module c_wrapper
use, intrinsic :: iso_c_binding, only:c_double
use bridge, only: local => forwarding
implicit none
private
public :: exported
contains
function exported(x) result(y) bind(c,name="example_exported")
real(c_double),value,intent(in)::x
real(c_double)::y
y=local(x)
end function
end module
''')

    def collect(self, policies=None):
        return audit.report([self.source], [self.bridge], self.root, policies)

    def test_indirect_renames_are_observed_but_not_declared_reviewed_contracts(self):
        report = self.collect()
        rows = {r['procedure']: r for r in report['procedures']}
        self.assertEqual(rows['affine']['classification'], 'reachable_from_c')
        self.assertEqual(rows['affine']['observed_c_symbols'], ['example_exported'])
        self.assertEqual(rows['affine']['configured'], {})
        self.assertEqual(rows['total']['classification'], 'candidate')
        self.assertEqual(rows['total']['arguments'][0]['rank'], 1)
        self.assertFalse(report['incomplete'])
        self.assertIn('not a reviewed', report['limitations'][0])
        configured = self.collect({('example_arithmetic','affine'): dict(scalar='known')})
        self.assertEqual(configured['counts']['configured'], 1)
        self.assertEqual(configured['counts']['candidate'], 1)

    def test_generics_and_constants_are_not_misreported_as_missing_procedures(self):
        text = self.source.read_text().replace('contains', '''public :: combined
integer, parameter, public :: marker=1
interface combined
module procedure affine
end interface
contains''', 1)
        self.source.write_text(text)
        self.bridge.write_text(self.bridge.read_text().replace('f => affine', 'f => combined'))
        rows = {r['procedure']:r for r in self.collect()['procedures']}
        self.assertEqual(rows['combined']['kind'], 'generic')
        self.assertEqual(rows['combined']['classification'], 'reachable_from_c')
        self.assertEqual(rows['affine']['classification'], 'reachable_from_c')
        self.assertEqual(rows['marker']['classification'], 'unresolved_export')

    def test_unparsed_file_marks_report_incomplete_and_has_no_guessed_exports(self):
        self.source.write_text('module unsupported\nimplicit none\ncontains\nsubroutine f(x)\nreal :: x(,,)\nend subroutine\nend module\n')
        report = self.collect()
        self.assertTrue(report['incomplete'])
        self.assertEqual(len(report['errors']), 1)
        self.assertEqual(report['procedures'], [])
        self.assertIn('Inspection errors', audit.markdown(report,self.root,self.root/'docs'))

    def test_wildcard_imports_are_not_guessed(self):
        self.bridge.write_text(self.bridge.read_text().replace('use example_arithmetic, only: f => affine', 'use example_arithmetic').replace('y=f(', 'y=affine('))
        report = self.collect()
        self.assertEqual(report['counts']['candidate'], 2)
        self.assertTrue(any('Wildcard' in s for s in report['limitations']))

    def test_duplicate_provider_is_an_error(self):
        duplicate = self.root/'duplicate.f90'
        duplicate.write_bytes(self.source.read_bytes())
        with self.assertRaisesRegex(ValueError, 'duplicate module provider'):
            audit.report([self.source,duplicate],[self.bridge],self.root)

    def test_persistent_summary_is_identical_and_source_changes_invalidate(self):
        directory = self.root/'cache'
        with generation_cache.GenerationCache(directory) as cache:
            first = self.collect()
            self.assertEqual(cache.trees, {})
        with generation_cache.GenerationCache(directory), patch.object(generation_cache, 'parse_source', side_effect=AssertionError('reparsed')):
            self.assertEqual(first,self.collect())
        self.source.write_text(self.source.read_text().replace('total','summation'))
        with generation_cache.GenerationCache(directory):
            changed = self.collect()
        self.assertIn('summation', [r['procedure'] for r in changed['procedures']])
        self.assertNotEqual(first['source_sha256'],changed['source_sha256'])

    def test_cli_check_is_nonwriting_and_stale_report_is_rejected(self):
        out = self.root/'docs/report.json'
        cache = self.root/'cache'
        command=[sys.executable,str(Path(audit.__file__)),str(self.source),'--abi-source',str(self.bridge),
                 '--root',str(self.root),'--output',str(out),'--cache-dir',str(cache),'--progress','--timing']
        result=subprocess.run(command,capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertIn('Inspecting 1/',result.stderr)
        self.assertIn('Elapsed:',result.stdout)
        snapshot=lambda:{str(p.relative_to(self.root)):(p.read_bytes(),p.stat().st_mtime_ns)
                         for p in self.root.rglob('*') if p.is_file()}
        before=snapshot()
        result=subprocess.run([*command,'--check'],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertEqual(before,snapshot())
        self.assertIn('../arithmetic.f90',out.with_suffix('.md').read_text())
        out.write_text('sentinel')
        result=subprocess.run([*command,'--check'],capture_output=True,text=True)
        self.assertNotEqual(result.returncode,0)
        self.assertEqual(out.read_text(),'sentinel')


if __name__ == '__main__':
    unittest.main()
