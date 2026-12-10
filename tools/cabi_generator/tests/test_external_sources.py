# SPDX-License-Identifier: MIT
"""Explicit external CPP modules/includes: reproducible plans and local-Git preparation."""
import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from test_generator import HERE
import external_sources as external
import pipeline


def sha(text):return hashlib.sha256(text.encode()).hexdigest()


class ExternalSourcesTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.package=self.root/'dependency';self.package.mkdir()
        texts={'values.F90':'module external_values\nimplicit none\n#include "values.inc"\nend module\n',
               'values.inc':'integer, parameter :: answer=42\n','LICENSE':'Fixture license\n'}
        for name,text in texts.items():(self.package/name).write_text(text)
        self.dep=dict(name='arithmetic',url='https://example.invalid/source.git',revision='a'*40,
            directory='dependency',license_file='LICENSE',license_sha256=sha(texts['LICENSE']),files={
            'values.F90':dict(sha256=sha(texts['values.F90']),modules=['external_values'],uses=[],includes=['values.inc'],flags=['-frecursive']),
            'values.inc':dict(sha256=sha(texts['values.inc']),modules=[],uses=[],includes=[],flags=[])})
        self.path=self.root/'external.json';self.save()
        self.native=self.root/'native.f90'
        self.native.write_text('module local_values\nuse external_values\nimplicit none\nend module\n')

    def save(self):self.path.write_text(json.dumps(dict(schema_version=1,dependencies=[self.dep])))

    def test_hashes_inputs_module_closure_and_compilation(self):
        ext=external.load(self.path,self.root)
        plan,_=pipeline.build_plan([self.native],['.'],self.root,{},ext)
        self.assertEqual(plan['sources'],['dependency/values.F90','native.f90'])
        self.assertEqual(plan['extra_input_sha256']['dependency/values.inc'],self.dep['files']['values.inc']['sha256'])
        self.assertIn('dependency/LICENSE',plan['extra_input_sha256'])
        self.assertEqual(plan['external_dependencies'][0]['revision'],'a'*40)
        self.assertEqual(plan['source_flags'],{'dependency/values.F90':['-frecursive']})
        if shutil.which('gfortran'):
            for flags in (['-O0','-fcheck=all'],['-O3']):
                subprocess.run(['gfortran',*flags,'-c',*plan['sources']],cwd=self.root,check=True)

    def test_malformed_missing_or_modified_inputs_rejected(self):
        baseline=copy.deepcopy(self.dep)
        for change in (dict(revision='master'),dict(directory='../outside'),dict(license_sha256='bad')):
            self.dep=copy.deepcopy(baseline);self.dep.update(change);self.save()
            with self.assertRaises(ValueError):external.load(self.path,self.root)
        self.dep=baseline;self.save()
        for name in ('values.inc','values.F90','LICENSE'):
            p=self.package/name;old=p.read_text();p.write_text(old+'changed')
            with self.assertRaisesRegex(ValueError,'hash mismatch'):external.load(self.path,self.root)
            p.write_text(old)
        (self.package/'values.inc').unlink()
        with self.assertRaisesRegex(ValueError,'missing external input'):external.load(self.path,self.root)

    @unittest.skipUnless(shutil.which('git'),'git required')
    def test_prepare_pinned_checkout_and_preserve_modified_files(self):
        subprocess.run(['git','init','-q',self.package],check=True)
        subprocess.run(['git','-C',self.package,'add','.'],check=True)
        subprocess.run(['git','-C',self.package,'-c','user.name=Fixture','-c','user.email=fixture@example.invalid',
                        'commit','-qm','fixture'],check=True)
        self.dep['revision']=subprocess.check_output(['git','-C',self.package,'rev-parse','HEAD'],text=True).strip()
        self.dep['url']=str(self.package);self.dep['directory']='prepared';self.save()
        external.prepare(self.path,self.root);external.prepare(self.path,self.root)
        target=self.root/'prepared/values.inc';target.write_text('user changes\n')
        with self.assertRaisesRegex(ValueError,'hash mismatch'):external.prepare(self.path,self.root)
        self.assertEqual(target.read_text(),'user changes\n')
        self.dep['revision']='b'*40;self.save()
        with self.assertRaisesRegex(ValueError,'revision mismatch'):external.prepare(self.path,self.root)

    def test_pipeline_external_configuration_and_output_collision(self):
        from test_pipeline import PipelineTests
        fixture=PipelineTests();fixture.setUp();self.addCleanup(fixture.doCleanups)
        target=fixture.root/'dependency';shutil.copytree(self.package,target)
        path=fixture.root/'external.json'
        path.write_text(json.dumps(dict(schema_version=1,dependencies=[self.dep])))
        fixture.config['external_sources']='external.json'
        fixture.path.write_text(json.dumps(fixture.config))
        source=fixture.root/'source/dependency.f90'
        source.write_text(source.read_text().replace('module numeric_support',
            'module numeric_support\nuse external_values',1))
        outputs=fixture.collect();plan=json.loads(outputs[fixture.root/'plan.json'])
        self.assertLess(plan['sources'].index('dependency/values.F90'),
                        plan['sources'].index('source/dependency.f90'))
        fixture.config['coverage_report']='dependency/values.inc'
        fixture.path.write_text(json.dumps(fixture.config))
        with self.assertRaisesRegex(ValueError,'must not overwrite'):
            fixture.collect()
