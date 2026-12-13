# SPDX-License-Identifier: MIT
"""Value-state forwarding composes with existing C codecs without type layouts."""
import copy
import os
import shutil
import unittest
from test_state_codecs import StateCodecTests as _Fixture, SOURCE
from test_generator import run
import forward_bridges
import generate

SOURCE=SOURCE.replace('implicit none\ntype :: counter_state',
    'implicit none\nprivate\npublic::counter_state,decode,encode\ntype :: counter_state',1)


class ForwardValueTests(_Fixture):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.source.write_text(SOURCE)
        self.forward=self.root/'forward.f90'
        self.bridge=dict(schema_version=1,source=self.source.name,native_module='example_samples',
            module='example_forward',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=4,output='forward.f90',entries=[dict(
                name='draw',target='draw',description='Forward explicit value state.',
                shapes=dict(samples=['k','n'],scale=['k']),
                argument_docs=dict(state='caller state',samples='samples',scale='offsets',status='completion'),
                value_arguments=dict(state=dict(source=self.source.name,module='example_codec',type='counter_state')))])
        self.config.update(source='forward.f90',module='example_forward')
        del self.config['subroutines']['draw']['optional_status']

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t)
        return output

    def test_contracts_and_rejections(self):
        text=self.emit()[self.forward]
        self.assertEqual(self.emit()[self.forward],text)
        self.assertEqual(text.count('use example_codec, only: counter_state'),1)
        self.assertIn('type(counter_state), intent(inout) :: state',text)
        generate.generate(self.config,self.root)
        original=copy.deepcopy(self.bridge)
        for value in (None,{},[],dict(unknown=original['entries'][0]['value_arguments']['state']),
                      dict(state=dict(source=self.source.name,module='example_samples',type='counter_state')),
                      dict(state=dict(source=self.source.name,module='example_codec',type='missing'))):
            self.bridge=copy.deepcopy(original);self.bridge['entries'][0]['value_arguments']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        for before,after in [('intent(inout) :: state','intent(in) :: state'),
                             ('type(counter_state),intent(inout) :: state','type(counter_state),intent(inout) :: state(:)'),
                             ('type(counter_state),intent(inout) :: state','type(counter_state),pointer,intent(inout) :: state'),
                             ('type(counter_state),intent(inout) :: state','class(counter_state),intent(inout) :: state'),
                             ('type :: counter_state','type,private :: counter_state')]:
            self.source.write_text(SOURCE.replace(before,after))
            with self.assertRaises(ValueError):self.emit()
        self.source.write_text(SOURCE)
        self.bridge['entries'][0]['name']='counter_state'
        with self.assertRaisesRegex(ValueError,'collides'):self.emit()
        self.bridge=copy.deepcopy(original)
        del self.bridge['entries'][0]['value_arguments']
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_required_optional_and_renamed_import(self):
        for optional in (False,True):
            source=SOURCE.replace('subroutine draw(', 'recursive subroutine draw(',1)
            source=source.replace('draw(state,samples,scale,status)',
                                  'draw(state,scale,samples,status)')
            if optional:
                source=source.replace('type(counter_state),intent(inout) :: state',
                    'type(counter_state),intent(inout),optional :: state')
                source=source.replace('    if(present(status)) status=0',
                    '    if(present(status)) status=1\n    if(.not.present(state))return\n'
                    '    if(present(status)) status=0')
            source=source.replace('use example_codec,only:counter_state',
                'use example_codec,only:native_state=>counter_state').replace(
                'type(counter_state),intent(inout)', 'type(native_state),intent(inout)')
            self.source.write_text(source)
            codec=self.config['subroutines']['draw']['state_codecs']['state']
            if optional:codec['promote_optional']=True
            output=self.emit();output.update(generate.generate(self.config,self.root));output.update(self.python_outputs())
            for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
            client=self.root/'client.c';client.write_text(CLIENT)
            script=self.root/'check.py';script.write_text(PYTHON)
            for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
                folder=self.root/(label+str(optional));folder.mkdir()
                lib=folder/('example.dll' if os.name=='nt' else 'example.so')
                run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                    '-shared','-fPIC',self.source,self.forward,self.root/'adapter.f90','-o',lib],folder)
                for compiler,standard in (('gcc','c11'),('g++','c++11')):
                    if not shutil.which(compiler):continue
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,client,lib,'-o',exe],folder)
                    run([exe],folder)
                run(['python',script,self.root/'python',lib],folder)
                if optional:
                    probe=folder/'absent.f90';probe.write_text('''program absent
use iso_c_binding,only:c_double
use example_forward,only:draw
implicit none
real(c_double)::x(1,1),s(1)
integer::status
s=0
call draw(samples=x,scale=s,status=status)
if(status/=1)error stop 1
end program
''')
                    exe=folder/'absent.exe'
                    run(['gfortran',*flags,probe,lib,'-o',exe],folder);run([exe],folder)

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_capacity_outputs_and_separate_completion(self):
        source=SOURCE.replace('subroutine draw(state,samples,scale,status)',
            'recursive subroutine draw(state,scale,samples,status)').replace(
            'real(c_double),intent(out) :: samples(:,:)',
            'real(c_double),allocatable,intent(out) :: samples(:,:)').replace(
            '    if(size(samples,2)==0) return','    allocate(samples(size(scale),2))')
        self.source.write_text(source)
        entry=self.bridge['entries'][0]
        entry['shapes']['samples']=['p','q']
        entry['output_capacity']=dict(samples=dict(sizes=['rows','columns'],allow_unallocated=False))
        entry['native_status_output']=dict(argument='completion',completed=[0,2])
        entry['argument_docs'].update(rows='returned rows',columns='returned columns',completion='native completion')
        policy=self.config['subroutines']['draw']
        policy['dimensions']=[dict(name=d,minimum=0) for d in ('k','p','q')]
        policy['shapes']=entry['shapes']
        policy['argument_docs']=entry['argument_docs']
        self.config['argument_docs'].update(p='row capacity',q='column capacity')
        self.policy['array_groups']['optional']['output_dimensions']=dict(draw=dict(p=0,q=0))
        outputs=self.emit();outputs.update(generate.generate(self.config,self.root));outputs.update(self.python_outputs())
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        script=self.root/'capacity.py';script.write_text('''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
from example._runtime import StateBuffer
lib=C.CDLL(sys.argv[2]);api=Optional(lib);state=StateBuffer(lib,[10,1])
r=api.draw(state,[99.],p=1,q=2)
assert r.status==0 and r.outputs['completion']==2 and state.state[0]==12
np.testing.assert_array_equal(r.outputs['samples'],[[110.,111.]])
r=api.draw(state,[1.,2.],p=0,q=0)
assert r.status==4 and state.state[0]==16
assert (r.outputs['rows'],r.outputs['columns'])==(2,2)
invalid=StateBuffer(lib,[-1,1]);out=np.full((1,2),77.,order='F')
r=api.draw(invalid,[1.],p=1,q=2,out={'samples':out})
assert r.status==3 and invalid.state[0]==-1
np.testing.assert_array_equal(out,77.)
''')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            lib=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                '-shared','-fPIC',self.source,self.forward,self.root/'adapter.f90','-o',lib],folder)
            run(['python',script,self.root/'python',lib],folder)


CLIENT='''#include "adapter.h"
int main(void){
 int64_t state[2]={1099511627776LL,1};double x[1]={77},s[1]={1};int status;
 example_draw(1,1,state,s,x,&status);
 if(status||state[0]!=1099511627777LL||x[0]!=1099511627778.)return 1;
 s[0]=99;x[0]=77;example_draw(1,1,state,s,x,&status);
 if(status!=2||state[0]!=1099511627778LL||x[0]!=1099511627877.)return 2;
 state[0]=-1;x[0]=77;example_draw(1,1,state,s,x,&status);
 return status!=3||state[0]!=-1||x[0]!=77;
}
'''
PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example import _generated
from example._runtime import StateBuffer
lib=C.CDLL(sys.argv[2]);api=_generated.Optional(lib)
def check(index):
 state=StateBuffer(lib,[index,1]);r=api.draw(state,[1.,2.],n=3)
 assert r.status==0 and state.state[0]==index+6
 np.testing.assert_array_equal(r.outputs['samples'],np.arange(index+1,index+7).reshape((2,3),order='F')+np.array([1.,2.])[:,None])
 return state.state[0]
with ThreadPoolExecutor(max_workers=4) as pool:assert list(pool.map(check,range(8)))==list(range(6,14))
state=StateBuffer(lib,[10,1]);out=np.full((1,1),77.,order='F')
assert api.draw(state,[99.],out={'samples':out}).status==2
assert state.state[0]==11 and out[0,0]==110
saved=state.state;assert api.draw(state,[1.],n=0).status==0
np.testing.assert_array_equal(saved,state.state)
'''

for _name in dir(_Fixture):
    if _name.startswith('test_') and _name not in ForwardValueTests.__dict__:
        setattr(ForwardValueTests,_name,None)
del _Fixture
if __name__=='__main__':unittest.main()
