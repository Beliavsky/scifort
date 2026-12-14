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
    def test_unflagged_elemental_worker_supports_recursive_and_concurrent_calls(self):
        import hashlib
        import json
        from unittest.mock import patch
        import build_library as builder
        source = '''module native_worker
use iso_c_binding, only: c_int
implicit none
contains
pure elemental function sum_down(n) result(value)
integer, intent(in) :: n
integer :: value
value=0
if(n>0)value=n+sum_down(n-1)
end function
function invoke(n) result(value) bind(c)
integer(c_int), value :: n
integer(c_int) :: value
value=sum_down(n)
end function
end module
'''
        with tempfile.TemporaryDirectory(prefix='scifort recursive worker ') as temporary:
            root = Path(temporary)
            (root/'worker.f90').write_text(source, encoding='ascii')
            plan = dict(schema_version=1, sources=['worker.f90'], families=[],
                source_sha256={'worker.f90': hashlib.sha256(source.encode()).hexdigest()},
                dependencies={'worker.f90': []})
            plan_path = root/'plan.json'
            plan_path.write_text(json.dumps(plan), encoding='ascii')
            client = root/'client.py'
            client.write_text('''import ctypes as C
import os
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
handle=os.add_dll_directory(sys.argv[2]) if os.name=='nt' else None
library=C.CDLL(sys.argv[1])
library.invoke.argtypes=[C.c_int]
library.invoke.restype=C.c_int
counts=list(range(250))*2
with ThreadPoolExecutor(max_workers=8) as pool:
    actual=list(pool.map(library.invoke,counts))
assert actual==[n*(n+1)//2 for n in counts]
''', encoding='ascii')
            with patch.multiple(builder, ROOT=root, PLAN=plan, PLAN_PATH=plan_path,
                                SOURCES=('worker.f90',)):
                for checked in (True, False):
                    library, metadata = builder.build(checked=checked)
                    subprocess.run([sys.executable, client, library,
                                    str(Path(metadata['compiler_path']).parent)], check=True)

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


    @unittest.skipUnless(shutil.which('gfortran'), 'gfortran required')
    def test_flagged_source_dependency_closure_and_include_hashes(self):
        import hashlib
        import json
        from unittest.mock import patch
        import build_library as builder
        with tempfile.TemporaryDirectory(prefix='scifort external build ') as temporary:
            root=Path(temporary)
            texts={
                'support.f90':'module support\nimplicit none\ninteger,parameter :: base=2\nend module\n',
                'external.F90':'module external_values\nuse support\nimplicit none\ncontains\n#include "body.inc"\nend module\n',
                'body.inc':('integer function iterate(n) result(value)\ninteger,intent(in) :: n\n'
                    'if(n==0) then\nvalue=0\nelse\nvalue=iterate(n-1)+base\nend if\nend function\n'),
                'caller.f90':('module caller\nuse iso_c_binding,only:c_int\nuse external_values\nimplicit none\n'
                    'contains\nfunction invoke(n) result(value) bind(c)\n'
                    'integer(c_int),value :: n\ninteger(c_int) :: value\nvalue=iterate(n)\nend function\nend module\n'),
                'LICENSE':'Fixture license\n'}
            for name,text in texts.items():(root/name).write_text(text)
            sources=['support.f90','external.F90','caller.f90']
            plan=dict(schema_version=1,sources=sources,families=[],
                source_sha256={name:hashlib.sha256(texts[name].encode()).hexdigest() for name in sources},
                extra_input_sha256={name:hashlib.sha256(texts[name].encode()).hexdigest()
                                    for name in ('body.inc','LICENSE')},
                source_flags={'external.F90':['-frecursive']},
                dependencies={'support.f90':[],'external.F90':['support.f90'],'caller.f90':['external.F90']})
            plan_path=root/'plan.json';plan_path.write_text(json.dumps(plan))
            with patch.multiple(builder,ROOT=root,PLAN=plan,PLAN_PATH=plan_path,SOURCES=tuple(sources)):
                for checked in (True,False):
                    library,meta=builder.build(checked=checked)
                    code=("import ctypes as C,os,sys;from pathlib import Path;"
                          "handle=os.add_dll_directory(sys.argv[2]) if os.name=='nt' else None;"
                          "lib=C.CDLL(sys.argv[1]);lib.invoke.argtypes=[C.c_int];"
                          "lib.invoke.restype=C.c_int;assert lib.invoke(7)==14")
                    subprocess.run([sys.executable,'-c',code,str(library),
                                    str(Path(meta['compiler_path']).parent)],check=True)
                (root/'body.inc').write_text(texts['body.inc']+'! modified\n')
                with self.assertRaisesRegex(RuntimeError,'external dependency input hash mismatch'):
                    builder.build(checked=True)


if __name__ == '__main__':
    unittest.main()
