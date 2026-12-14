# SPDX-License-Identifier: MIT
"""Compiled logical/text record projection, rejection and atomic publication."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_records as fixture
from test_generator import run


class RecordEncodingTests(unittest.TestCase):
    setup_fixture = fixture.ForwardRecordTests.setup_fixture
    python_outputs = fixture.ForwardRecordTests.python_outputs
    emit = fixture.ForwardRecordTests.emit

    def setUp(self):
        fixture.ForwardRecordTests.setUp(self)
        text = fixture.TYPES.replace(' integer :: status=3',
            " logical :: accepted=.false.\n character(len=16) :: label='fail'\n integer :: status=3")
        self.types.write_text(text, encoding='ascii')
        text = fixture.NATIVE.replace(' value%status=0', ''' value%accepted=.true.
 value%label='ok'
 if(present(mode))then
  value%accepted=mode==1
  if(mode==3)value%label='unknown'
  if(mode==4)value%label="it's ok"
  if(mode==5)value%label=''
 end if
 value%status=0''', 1)
        self.native.write_text(text, encoding='ascii')
        for entry in self.bridge['entries']:
            record = entry['result_record']
            record['fields'].update({name: dict(argument=name, sizes=[], allow_unallocated=False)
                                     for name in ('accepted', 'label')})
            record['field_encodings'] = dict(accepted={'false': -3, 'true': 5},
                label={'choices': {'ok': 7, 'fail': -7, "it's ok": -(2**31), '': 0}})
            entry['argument_docs'].update(accepted='reviewed convergence encoding',
                                          label='reviewed termination label code')
            self.config['subroutines'][entry['name']]['argument_docs'].update(
                accepted='reviewed convergence encoding', label='reviewed termination label code')
        self.emit()

    def test_rejects_unreviewed_and_invalid_encodings(self):
        base = copy.deepcopy(self.bridge)
        mutations = [
            lambda r: r.pop('field_encodings'),
            lambda r: r.update(field_encodings={}),
            lambda r: r['field_encodings'].update(missing={'false': 0, 'true': 1}),
            lambda r: r['field_encodings'].update(score={'false': 0, 'true': 1}),
            lambda r: r['field_encodings'].update(status={'false': 0, 'true': 1}),
            lambda r: r['field_encodings']['accepted'].update(true=-3),
            lambda r: r['field_encodings']['accepted'].update(true=True),
            lambda r: r['field_encodings']['accepted'].update(false=2**31),
            lambda r: r['field_encodings']['label']['choices'].update(other=7),
            lambda r: r['field_encodings']['label']['choices'].update(other=True),
            lambda r: r['field_encodings']['label']['choices'].update(other=2**31),
            lambda r: r['field_encodings']['label']['choices'].update({'too long for field': 4}),
            lambda r: r.update(status_output='status'),
            lambda r: r.update(status_output='n'),
            lambda r: r.update(status_output='accepted'),
            lambda r: r.update(status_output='fb_hidden'),
            lambda r: r.update(status_output=True),
            lambda r: r.update(status_output='solver_status', status=None),
        ]
        for mutation in mutations:
            self.bridge = copy.deepcopy(base)
            mutation(self.bridge['entries'][0]['result_record'])
            with self.assertRaises(ValueError):
                self.emit()
        self.bridge = base
        self.assertEqual(self.emit(), self.emit())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_c_cpp_python_and_unknown_label_rollback(self):
        self.check_compiled(False)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_detached_native_failure_status_preserves_result_fields(self):
        text = self.native.read_text().replace(' value%status=0', ''' value%status=0
 if(present(mode))then
  if(mode==1)value%status=-2
  if(mode==6)value%status=3
 end if''', 1)
        self.native.write_text(text, encoding='ascii')
        for entry in self.bridge['entries']:
            entry['result_record']['status_output'] = 'solver_status'
            entry['argument_docs']['solver_status'] = 'native numerical completion code'
            self.config['subroutines'][entry['name']]['argument_docs']['solver_status'] = (
                'native numerical completion code')
        self.emit()
        self.check_compiled(True)

    def check_compiled(self, detached):
        outputs = self.python_outputs()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        parameters = re.search(r'void example_evaluate\(([^;]+)\);',
                               (self.root/'adapter.h').read_text())[1]
        values = dict(rows='3', cols='2', ns='3', nt='3', n='3', has_mode='1', mode='mode',
            matrix='a', rows_used='&nr', cols_used='&nc', spectrum='z', spectrum_used='&nz',
            trace='t', trace_used='&nt', score='&score', accepted='&accepted', label='&label',
            status='&status')
        if detached:
            values['solver_status'] = '&solver_status'
        call = 'example_evaluate('+','.join(values[n] for n in
                    re.findall(r'\barg_(\w+)\b', parameters))+');'
        client = '''#include "adapter.h"
int main(void){
double a[6],z[6],score; int t[3],nr,nc,nz,nt,status,accepted,label;
for(int mode=0;mode<=5;mode++){
CALL
if(mode==2 || mode==3){
 if(status!=9 || accepted || label || score || a[0])return 1;
}else{
 if(status || accepted!=(mode==1?5:-3))return 2;
 if(label!=(mode==4?(-2147483647-1):(mode==5?0:7)))return 3;
}
}return 0;}
'''.replace('CALL', call)
        python = PYTHON
        if detached:
            client = client.replace('int main(void){', 'int main(void){\nint solver_status;')
            client = client.replace('mode<=5', 'mode<=6')
            client = client.replace('if(mode==2 || mode==3){',
                'if(solver_status!=(mode==1?-2:(mode==6?3:0)))return 4;\nif(mode==2 || mode==3){')
            python = python.replace(' if mode in (2,3):',
                " assert r.outputs['solver_status']==(-2 if mode==1 else 3 if mode==6 else 0)\n if mode in (2,3):")
            python = python.replace('range(6)', 'range(7)')
        (self.root/'client.c').write_text(client, encoding='ascii')
        (self.root/'check.py').write_text(python, encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label
            folder.mkdir()
            library = folder/('example.dll' if os.name == 'nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2008', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.types, self.native, self.source,
                 self.root/'adapter.f90', '-o', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if shutil.which(compiler):
                    executable = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-Wall', '-Wextra', '-Werror', '-I', self.root,
                         self.root/'client.c', library, '-o', executable], folder)
                    run([executable], folder)
            run(['python', self.root/'check.py', self.root/'python', library], folder)


PYTHON = '''import ctypes as C,sys,os,shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
if os.name=='nt':
 _dll_handle=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def check(mode):
 r=api.evaluate(3,mode,rows=3,cols=2,ns=3,nt=3)
 if mode in (2,3):
  assert r.status==9
  for name in ('accepted','label','score'):assert r.outputs[name]==0
  assert not r.outputs['matrix'].any()
 else:
  assert r.status==0 and r.outputs['accepted']==(5 if mode==1 else -3)
  assert r.outputs['label']==(-2147483648 if mode==4 else 0 if mode==5 else 7)
 return True
for mode in range(6):check(mode)
with ThreadPoolExecutor(max_workers=4) as pool:
 assert all(pool.map(check,list(range(6))*4))
r=api.label_default(rows=0,cols=2,ns=0,nt=0)
assert r.status==0 and r.outputs['accepted']==-3 and r.outputs['label']==-7
'''
