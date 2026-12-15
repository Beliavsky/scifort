# SPDX-License-Identifier: MIT
"""Open-ended native completion codes preserve data and transactional semantics."""
import copy
import os
import re
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import generate


class NonnegativeNativeStatusTests(unittest.TestCase):
    setup_fixture = fixture.ForwardObjectTests.setup_fixture
    python_outputs = fixture.ForwardObjectTests.python_outputs
    emit = fixture.ForwardObjectTests.emit

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        # Return data even on a native error, to check that publication is gated.
        source = re.sub(r' status=1\n if\(mode==2\)then.*? end if\n', '',
                        fixture.SOURCE, count=1, flags=re.S)
        source = source.replace(' status=0\n if(mode==1)status=2', ' status=mode')
        self.native.write_text(source, encoding='ascii')
        self.entry = next(e for e in self.bridge['entries'] if e['name'] == 'push')
        self.entry['native_status_output']['completed'] = 'nonnegative'
        self.emit()

    def test_reviewed_selector_and_invalid_metadata(self):
        text = self.source.read_text(encoding='ascii')
        self.assertIn('if (status>=0) status=0', text)
        baseline = copy.deepcopy(self.entry['native_status_output'])
        for codes in ('positive', '', True, 1, None, [], [1], [0, -2**31-1],
                      [0, 0], [0, True], [0, 2**31]):
            with self.subTest(codes=codes):
                self.entry['native_status_output']['completed'] = codes
                with self.assertRaises(ValueError):
                    self.emit()
        self.entry['native_status_output'] = copy.deepcopy(baseline)
        self.entry['native_status_output']['completed'] = [0, 17]
        self.assertIn('any(status==[0,17])', next(iter(self.emit().values())))
        self.entry['native_status_output'] = baseline
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),
                         'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        (self.root/'check.py').write_text(getattr(self, 'python_script', PYTHON), encoding='ascii')
        header = (self.root/'adapter.h').read_text()

        def call(name, **overrides):
            symbol = 'example_'+name
            params = re.search(r'void '+symbol+r'\(([^;]+)\);', header).group(1)
            names = re.findall(r'\barg_(\w+)\b', params)
            args = dict(handle='&handle', state='handle', start='0', status='&status',
                        position='&position', checksum='&checksum', n='3', p='3', t='3',
                        x='x', values='values', times='times', mode='17',
                        used_values='&used_values', used_times='&used_times',
                        native_status='&native_status')
            args.update(overrides)
            return symbol+'('+','.join(args[n] for n in names)+');'

        accepted = getattr(self, 'c_success', 'INT_MAX')
        rejected = getattr(self, 'c_failure', 'INT_MIN')
        client = ['#include "adapter.h"', '#include <limits.h>',
                  'int main(void){void *handle=NULL;',
                  'double x[3]={1,2,3},values[3],times[3],checksum;',
                  'int status,position,used_values,used_times,native_status;',
                  call('counter_create'), 'if(status||!handle)return 1;',
                  call('initialize'), 'if(status)return 2;',
                  call('push', mode=accepted),
                  'if(status||native_status!='+accepted+'||values[2]!=3)return 3;',
                  call('push', mode=rejected), 'if(status!='+rejected+')return 4;',
                  call('query'), 'if(status||position!=3||checksum!=3)return 5;',
                  call('push', p='2'),
                  'if(status!=9||native_status!=17||used_values!=3)return 6;',
                  call('query'), 'if(status||position!=3||checksum!=3)return 7;',
                  call('counter_destroy'), 'if(status||handle)return 8;', 'return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n', encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none',
                 '-Werror=implicit-interface', '-shared', '-fPIC', self.native,
                 self.source, self.root/'adapter.f90', '-o', library], folder)
            run(['python', self.root/'check.py', self.root/'python', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if not shutil.which(compiler):
                    continue
                exe = folder/(compiler+'.exe')
                run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                     '-I', self.root, self.root/'client.c', library, '-o', exe], folder)
                run([exe], folder)


PYTHON = '''import os,sys,ctypes as C
import numpy as np
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
h=api.counter_create().outputs['handle']
def position():
 r=api.query(h);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
try:
 assert api.initialize(h,0).status==0
 for code in (0,1,2,17,2**31-1):
  before=position()[0]
  r=api.push(h,[1,2,3],code,p=3,t=3)
  assert r.status==0 and r.outputs['native_status']==code
  np.testing.assert_array_equal(r.outputs['values'],np.arange(1,4)+before)
  assert position()==(before+3,before+3)
 before=position()
 for code in (-1,-2,-2**31):
  r=api.push(h,[1,2,3],code,p=3,t=3)
  assert r.status==code and r.outputs['native_status']==code
  assert position()==before
 r=api.push(h,[1,2,3],17,p=2,t=3)
 assert r.status==9 and r.outputs['native_status']==17
 assert r.outputs['used_values']==3 and r.outputs['used_times']==3
 assert position()==before
 r=api.push(h,np.empty(0),17,p=0,t=0)
 assert r.status==0 and r.outputs['native_status']==17
 assert r.outputs['values'].size==0 and position()==before
finally:h.close()
'''
