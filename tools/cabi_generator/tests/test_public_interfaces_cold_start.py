# SPDX-License-Identifier: MIT
"""Public interface extraction must not depend on an earlier parser invocation."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SOURCE='''module example
implicit none
contains
recursive subroutine outer(x)
 integer,intent(out)::x
 call inner()
contains
 subroutine inner()
  x=7
 end subroutine inner
end subroutine outer
end module example
'''


class ColdStartTests(unittest.TestCase):
    def test_first_parse_extracts_parent_and_rejects_missing_parent(self):
        with tempfile.TemporaryDirectory() as directory:
            source=Path(directory)/'example.f90'
            source.write_text(SOURCE,encoding='ascii')
            script='''from pathlib import Path
import sys
sys.path.insert(0,sys.argv[1])
import public_interfaces
tree=public_interfaces.parse(Path(sys.argv[2]),'example',['outer'])
text=str(tree).lower()
assert 'recursive subroutine outer(x)' in text
assert 'subroutine inner' not in text
try:public_interfaces.parse(Path(sys.argv[2]),'example',['missing'])
except ValueError:pass
else:raise AssertionError('missing parent accepted')
'''
            result=subprocess.run([sys.executable,'-c',script,
                str(Path(__file__).resolve().parents[1]),str(source)],
                capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)


if __name__=='__main__':unittest.main()
