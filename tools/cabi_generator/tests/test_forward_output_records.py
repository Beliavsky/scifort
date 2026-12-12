# SPDX-License-Identifier: MIT
"""Native scalar record output arguments reuse transactional field transport."""
import copy
import os
import shutil
import unittest
import test_forward_records as fixture
from test_generator import run
import generate


class OutputRecordTests(fixture.ForwardRecordTests):
    test_metadata_and_rejections=None
    test_optional_array_presence_for_allocated_results=None
    test_checked_optimized_native_c_cpp_python=None

    def setUp(self):
        super().setUp()
        self.text=fixture.NATIVE.replace('recursive function evaluate(n,mode) result(value)',
            'recursive subroutine evaluate(n,mode,value)').replace(
            'recursive function select_label(label) result(value)',
            'recursive subroutine select_label(label,value)')
        self.text=self.text.replace('type(renamed_packet) :: value',
                                    'type(renamed_packet),intent(out) :: value')
        self.text=self.text.replace('end function','end subroutine')
        self.text=self.text.replace('public :: evaluate,select_label','public :: evaluate,select_label,weighted')
        self.text=self.text.replace('end module','''recursive subroutine weighted(n,value,weights)
 integer,intent(in)::n !! sample count
 type(renamed_packet),intent(out)::value !! returned record
 real(c_double),optional,intent(in)::weights(:) !! unrestricted optional weights
 call evaluate(n,value=value)
 if(present(weights))value%score=value%score+100+sum(weights)
end subroutine
end module''')
        self.native.write_text(self.text,encoding='ascii')
        for entry in self.bridge['entries']:
            entry['output_record']=dict(entry.pop('result_record'),argument='value')
        entry=copy.deepcopy(self.bridge['entries'][0]);entry.update(name='weighted',target='weighted')
        entry['shapes']['weights']=['n_weights']
        entry['argument_docs'].pop('mode');entry['argument_docs']['weights']='optional unrestricted weights'
        self.bridge['entries'].append(entry)
        policy=copy.deepcopy(self.config['subroutines']['evaluate'])
        policy.update(symbol='example_weighted',shapes=entry['shapes'],
                      optional_arrays=dict(weights='has_weights'),argument_docs=dict(entry['argument_docs'],has_weights='presence flag'))
        policy.pop('optional_scalars');policy['dimensions'].append(dict(name='n_weights',minimum=0))
        self.config['subroutines']['weighted']=policy
        self.config['argument_docs']['n_weights']='optional input count'
        settings=self.policy['array_groups']['optional']
        settings['output_dimensions']['weighted']=copy.deepcopy(settings['output_dimensions']['evaluate'])
        settings['dimension_defaults']={'weighted':dict(n_weights=0)}
        self.emit()

    def test_output_record_metadata_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        source=self.source.read_text()
        self.assertIn('call fb_native_evaluate(',source)
        self.assertIn('value=fb_result',source)
        self.assertNotIn('fb_result=fb_native_evaluate',source)
        for mutation in (dict(argument='missing'),dict(argument='n'),dict(status='score')):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['output_record'].update(mutation)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for attributes in ('intent(in)','intent(inout)','intent(out),optional','intent(out),pointer'):
            self.native.write_text(self.text.replace('intent(out) :: value',attributes+' :: value'),encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_native_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'client.c').write_text(fixture.CLIENT,encoding='ascii')
        native=fixture.NATIVE_CHECK.replace("direct=select_label('present')","call select_label('present',direct)")
        (self.root/'native_check.f90').write_text(native,encoding='ascii')
        (self.root/'check.py').write_text(fixture.PYTHON+'''
for weights,score in ((None,17),([],117),([2,3],122)):
 r=api.weighted(3,weights,rows=3,cols=2,ns=3,nt=3)
 assert r.status==0 and r.outputs['score']==score
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            sources=[self.types,self.native,self.source,self.root/'adapter.f90']
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',*sources,'-o',library],folder)
            executable=folder/'native.exe'
            run(['gfortran',*flags,'-std=f2008',*sources,self.root/'native_check.f90','-o',executable],folder)
            run([executable],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',self.root,
                     self.root/'client.c',library,'-o',executable],folder)
                run([executable],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
