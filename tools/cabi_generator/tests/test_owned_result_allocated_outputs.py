# SPDX-License-Identifier: MIT
"""Existing output capacities jointly commit owned results and mutable inputs."""
import copy
import os
import re
import shutil
import unittest
import generate
import test_forward_owned_side_outputs as fixture
from test_generator import run


class OwnedResultAllocatedOutputTests(fixture.OwnedSideOutputTests):
    test_schema_and_native_output_rejections = None
    test_checked_optimized_c_cpp_python = None

    def setUp(self):
        super().setUp()
        extra = fixture.EXTRA.replace('summarize', 'allocated_summary')
        extra = extra.replace('x,mode,checksum,matrix,status', 'x,mode,history,checksum,matrix,status')
        extra = extra.replace('real(c_double),intent(in)::x(:)',
                              'type(counter),intent(inout),optional::history !! mutable fitting history\n real(c_double),intent(in)::x(:)')
        extra = extra.replace('intent(out),optional::matrix(2,2)',
                              'intent(out),optional,allocatable::matrix(:,:)')
        extra = extra.replace('out=build(x,0)', '''out=build(x,0)
 if(present(history))then
  history%position=history%position+1
  history%storage%data=[real(history%position,c_double)]
 else
  out%position=out%position+100
  out%storage%data=[real(out%position,c_double)]
 end if''')
        extra = extra.replace('if(present(matrix))matrix=reshape([1d0,2d0,3d0,4d0],[2,2])*sum(x)', '''if(present(matrix).and.mode/=3)then
 allocate(matrix(size(x),2))
 matrix(:,1)=x
 matrix(:,2)=2*x
end if''')
        self.text = self.text.replace('public :: counter,', 'public :: allocated_summary,counter,', 1)
        self.text = self.text.rsplit('end module', 1)[0]+extra+'end module\n'
        self.native.write_text(self.text, encoding='ascii')
        for name, allow in (('allocated_summary', False), ('maybe_summary', True)):
            entry = copy.deepcopy(self.bridge['entries'][-1])
            entry.update(name=name, target='allocated_summary',
                         shapes=dict(x=['n'], matrix=['rows', 'columns']))
            entry['owned_result']['side_outputs'] = dict(checksum='required')
            entry['owned_result']['commit_inputs'] = True
            entry['owned_arguments'] = dict(history=dict(type='counter', access='transactional',
                                                        promote_optional=True))
            entry['output_capacity'] = dict(matrix=dict(sizes=['used_rows', 'used_columns'],
                                                       allow_unallocated=allow))
            entry['argument_docs'].update(history='explicit transactional history',
                                          used_rows='required rows', used_columns='required columns')
            self.bridge['entries'].append(entry)
            policy = copy.deepcopy(self.config['subroutines']['summary_matrix'])
            policy.update(symbol='example_'+name, dimensions=[dict(name=d, minimum=0)
                for d in ('n', 'rows', 'columns')], shapes=entry['shapes'],
                argument_docs=entry['argument_docs'])
            policy['opaque_handles']['history'] = dict(type='counter', release_symbol='example_counter_destroy')
            self.config['subroutines'][name] = policy
            self.policy['array_groups']['optional']['output_dimensions'][name] = dict(rows=0, columns=0)
        entry = copy.deepcopy(self.bridge['entries'][-2])
        entry['name'] = 'stateless_summary'
        entry.pop('owned_arguments')
        entry['owned_result'].pop('commit_inputs')
        entry['argument_docs'].pop('history')
        entry['omit_optional'] = dict(history=dict(type='counter', reason='Preserve native absence of history.'))
        self.bridge['entries'].append(entry)
        policy = copy.deepcopy(self.config['subroutines']['allocated_summary'])
        policy['symbol'] = 'example_stateless_summary'
        policy['opaque_handles'].pop('history')
        policy['argument_docs'] = entry['argument_docs']
        self.config['subroutines']['stateless_summary'] = policy
        self.policy['array_groups']['optional']['output_dimensions']['stateless_summary'] = dict(rows=0, columns=0)
        self.config['argument_docs'].update(rows='row capacity', columns='column capacity')
        self.emit()

    def test_explicit_joint_commit_and_capacity_review(self):
        self.assertEqual(self.emit(), self.emit())
        baseline = copy.deepcopy(self.bridge)
        for change in ('commit_inputs', 'output_capacity', 'promote_optional'):
            self.bridge = copy.deepcopy(baseline)
            entry = self.bridge['entries'][-2]
            if change == 'commit_inputs': entry['owned_result'].pop(change)
            elif change == 'promote_optional': entry['owned_arguments']['history'].pop(change)
            else: entry.pop(change)
            with self.assertRaises(ValueError): self.emit()
        self.bridge = baseline
        self.emit()

    def test_explicit_optional_object_absence_review(self):
        baseline = copy.deepcopy(self.bridge)
        for rule in ('unreviewed mutable omission', {}, dict(type='missing', reason='absent'),
                     dict(type='counter', reason=None), dict(type='counter', reason='absent', extra=True)):
            self.bridge = copy.deepcopy(baseline)
            self.bridge['entries'][-1]['omit_optional']['history'] = rule
            with self.assertRaises(ValueError): self.emit()
        self.bridge = baseline
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'), 'GNU compilers required')
    def test_checked_optimized_joint_commit_c_cpp_python(self):
        outputs = self.python_outputs(); outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True); path.write_text(text, encoding='ascii')
        script = fixture.fixture.PYTHON+'''
h=api.counter_create().outputs['handle']
history=api.counter_create().outputs['handle']
try:
 assert api.initialize(history,10).status==0
 assert api.make_method([4],0,destination=h).status==0
 for name in ('allocated_summary','maybe_summary'):
  for x in ([],[2.],[2.,3.,5.]):
   before=query(history); original=query(h)
   probe=getattr(api,name)(x,0,history,destination=h)
   assert probe.status==9 and query(history)==before and query(h)==original
   assert probe.outputs['used_rows']==len(x) and probe.outputs['used_columns']==2
   out=getattr(api,name)(x,0,history,rows=len(x),columns=2,destination=h)
   assert out.status==0 and query(history)==(before[0]+1,before[0]+1)
   np.testing.assert_array_equal(out.outputs['matrix'],np.column_stack((x,np.asarray(x)*2)))
   assert query(h)==(int(sum(x)),int(sum(x)))
   for mode,code in ((1,5),(2,7)):
    before=query(history); original=query(h)
    out=getattr(api,name)([77],mode,history,rows=1,columns=2,destination=h)
    assert out.status==code and query(history)==before and query(h)==original
 before=query(history); original=query(h)
 assert api.allocated_summary([9],3,history,destination=h).status==9
 assert query(history)==before and query(h)==original
 out=api.maybe_summary([9],3,history,destination=h)
 assert out.status==0 and out.outputs['used_rows']==out.outputs['used_columns']==0
 assert query(history)==(before[0]+1,before[0]+1) and query(h)==(9,9)
 assert api.allocated_summary([1],0,h,rows=1,columns=2,destination=h).status==9
 before=query(history)
 assert api.stateless_summary([2,3],0,rows=2,columns=2,destination=h).status==0
 assert query(h)==(105,105) and query(history)==before
finally:h.close();history.close()
'''
        (self.root/'joint-check.py').write_text(script, encoding='ascii')
        header = (self.root/'adapter.h').read_text()
        def call(name, **changes):
            args = re.findall(r'\barg_(\w+)\b', re.search(r'void example_'+name+r'\(([^;]+)\);', header)[1])
            values = dict(handle='&h', destination='h', state='history', history='history', n='2',
                rows='2', columns='2', mode='0', x='x', checksum='&checksum', matrix='matrix',
                status='&status', position='&position', start='10', used_rows='&rows', used_columns='&columns')
            values.update(changes)
            return 'example_'+name+'('+','.join(values[n] for n in args)+');'
        client = '\n'.join(['#include "adapter.h"', 'int main(void){',
            'void*h=0,*history=0;int status,position,rows,columns;double x[2]={2,3},checksum,matrix[4];',
            call('counter_create'), call('counter_create', handle='&history'), call('initialize'),
            'if(status)return 1;', call('allocated_summary', rows='0', columns='0'),
            'if(status!=9||rows!=2||columns!=2)return 2;', call('query'),
            'if(status||position!=10)return 3;', call('allocated_summary'),
            'if(status||matrix[0]!=2||matrix[3]!=6)return 4;', call('query'),
            'if(status||position!=11)return 5;', call('allocated_summary', mode='1'),
            'if(status!=5)return 6;', call('query'), 'if(status||position!=11)return 7;',
            call('allocated_summary', rows='-1'), 'if(status!=9)return 8;',
            call('counter_destroy'), call('counter_destroy', handle='&history'), 'return status;}'])+'\n'
        (self.root/'joint-client.c').write_text(client, encoding='ascii')
        for label, flags in (('checked', ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-ftrapv']),
                             ('optimized', ['-O3'])):
            folder = self.root/label; folder.mkdir()
            library = folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-fimplicit-none', '-Werror=implicit-interface',
                 '-shared', '-fPIC', self.native, self.source, self.root/'adapter.f90', '-o', library], folder)
            for compiler, standard in (('gcc', 'c11'), ('g++', 'c++11')):
                if shutil.which(compiler):
                    exe = folder/(compiler+'.exe')
                    run([compiler, '-std='+standard, '-pedantic-errors', '-Wall', '-Wextra', '-Werror',
                         '-I', self.root, self.root/'joint-client.c', library, '-o', exe], folder)
                    run([exe], folder)
            run(['python', self.root/'joint-check.py', self.root/'python', library], folder)


if __name__ == '__main__': unittest.main()
