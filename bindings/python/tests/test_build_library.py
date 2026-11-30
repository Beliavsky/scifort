# SPDX-License-Identifier: MIT
"""Exercise real GCC response-file parsing beyond Windows command-line limits."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_library import run_compiler


class CompilerResponseTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('gfortran'), 'gfortran required')
    def test_long_command_with_spaces(self):
        with tempfile.TemporaryDirectory(prefix='scifort response ') as temporary:
            folder = Path(temporary)
            source = folder / 'input with spaces.f90'
            source.write_text('''program response_test
    implicit none
    print '(a)', 'response file compiled'
end program response_test
''', encoding='ascii')
            exe = folder / ('output with spaces.exe' if sys.platform == 'win32'
                            else 'output with spaces')
            # Real include options force a command longer than CreateProcess accepts.
            arguments = ['-I' + str(folder)] * 1200
            arguments += [str(source), '-o', str(exe)]
            self.assertGreater(len(subprocess.list2cmdline(arguments)), 32767)
            run_compiler(shutil.which('gfortran'), arguments, cwd=folder, staging=folder)
            output = subprocess.check_output([exe], text=True)
            self.assertEqual(output.strip(), 'response file compiled')


if __name__ == '__main__':
    unittest.main()
