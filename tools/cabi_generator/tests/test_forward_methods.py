# SPDX-License-Identifier: MIT
"""Public bound calls, private generic specifics and object completion status."""
import copy
import os
import shutil
import unittest
import test_forward_objects as fixture
from test_generator import run
import forward_bridges
import generate


class ForwardMethodTests(fixture.ForwardObjectTests):
    test_metadata_rejects_unsafe_copying=None

    def setUp(self):
        super().setUp()
        self.text=fixture.SOURCE.replace('public :: counter,initialize,push,query,combine','public :: counter')
        self.text=self.text.replace('integer :: position=0\nend type',
            '''integer :: position=0
 integer,public :: status=0
contains
 procedure,public :: initialize, push, query
 procedure,public,pass(left) :: combine
 procedure,private :: set_integer, set_real
 generic,public::set=>set_integer,set_real
 procedure,public :: bounds=>bounds_impl, update=>update_impl
end type''')
        self.text=self.text.replace('type(counter),intent','class(counter),intent')
        self.text=self.text.rsplit('end module',1)[0]+'''
recursive subroutine set_integer(me,start)
 class(counter),intent(inout)::me !! owned value
 integer,intent(in)::start !! replacement position
 me%position=999
 me%status=1
 if(start<0)return
 me%position=start
 me%status=0
end subroutine
recursive subroutine set_real(me,start)
 class(counter),intent(inout)::me !! owned value
 real(c_double),intent(in)::start !! replacement position
 call me%set_integer(int(start))
end subroutine
recursive function bounds_impl(self) result(values)
 class(counter),intent(in)::self !! owned value
 integer::values(2)
 values=[self%position,self%position+1]
end function
recursive subroutine update_impl(self,pair,values,status)
 class(counter),intent(inout)::self !! owned value
 integer,intent(in)::pair(2) !! fixed pair
 integer,intent(out)::values(2) !! fixed result pair
 integer,intent(out)::status !! call status
 self%position=self%position+sum(pair)
 values=[self%position,self%position+1]
 status=0
end subroutine
end module
'''
        self.native.write_text(self.text,encoding='ascii')
        for entry in self.bridge['entries']:
            entry['method_receiver']='left' if entry['target']=='combine' else 'state'
        for category in ('integer','real'):
            name='set_'+category
            entry=dict(name=name,target='set',specific=name,method_receiver='me',shapes={},
                description='Set an owned position through its public generic.',
                argument_docs=dict(me='owned value',start='replacement position',status='call status'),
                owned_arguments=dict(me=dict(type='counter',access='transactional')),
                object_status=dict(argument='me',component='status'))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name]=dict(symbol='example_'+name,dimensions=[],shapes={},
                status_argument='status',invalid_status=9,shape_contract=True,scalar_only=True,
                recursive_adapter=True,description=entry['description'],argument_docs=entry['argument_docs'],
                opaque_handles=dict(me=dict(type='counter',release_symbol='example_counter_destroy')))
        for name in ('bounds','update'):
            shapes=dict(values=['n_values'])
            docs=dict(self='owned value',values='position pair',status='call status')
            if name=='update':shapes['pair']=['n_pair'];docs['pair']='two increments'
            entry=dict(name=name,target=name,method_receiver='self',shapes=shapes,
                description='Forward literal-extent native arrays.',argument_docs=docs,
                owned_arguments=dict(self=dict(type='counter',access='read' if name=='bounds' else 'transactional')))
            if name=='bounds':entry['result_argument']='values'
            self.bridge['entries'].append(entry)
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=d,minimum=0) for v in shapes.values() for d in v],shapes=shapes,
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description=entry['description'],argument_docs=docs,
                opaque_handles=dict(self=dict(type='counter',release_symbol='example_counter_destroy')))
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(n_values=2)
        self.config['argument_docs'].update(n_pair='input pair length',n_values='output pair length')
        self.policy['array_groups']['optional']['input_names']={n:dict(self='plan') for n in ('bounds','update')}
        self.emit()

    def test_method_metadata_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        text=next(iter(self.emit().values()))
        self.assertIn('fb_work_state%push(',text)
        self.assertIn('fb_object_state%value%query(',text)
        self.assertIn('fb_work_me%set(',text)
        self.assertNotIn('only: fb_native_',text)
        self.assertNotIn('set_integer =>',text)
        for mutation in (
                dict(method_receiver='missing'),dict(target='set_integer'),
                dict(target='set',specific='query'),dict(target='initialize',specific='initialize'),
                dict(object_status=dict(argument='state',component='position')),
                dict(object_status=dict(argument='state',component='missing'))):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0].update(mutation)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for before,after in (
                ('generic,public::set=>','generic,private::set=>'),
                ('procedure,public :: initialize,','procedure,private :: initialize,'),
                ('procedure,public,pass(left) :: combine','procedure,public,pass(right) :: combine'),
                ('procedure,public,pass(left) :: combine','procedure,public,nopass :: combine'),
                ('integer,public :: status=0','integer,private :: status=0'),
                ('integer,public :: status=0','real(c_double),public :: status=0')):
            self.native.write_text(self.text.replace(before,after),encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    def test_python_input_name_rejections(self):
        baseline=copy.deepcopy(self.policy['array_groups']['optional'])
        for rules in ({'missing':dict(self='plan')},{'bounds':{}},
                      {'bounds':dict(missing='plan')},{'bounds':dict(self='out')},
                      {'bounds':dict(self='n_values')},{'update':dict(self='pair')},
                      {'bounds':dict(self='class')}):
            self.policy['array_groups']['optional']=copy.deepcopy(baseline)
            self.policy['array_groups']['optional']['input_names'].update(rules)
            with self.assertRaises(ValueError):self.python_outputs()
        self.policy['array_groups']['optional']=baseline

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_checked_optimized_object_status_and_private_generic(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'bound-check.py').write_text('''import sys,os,ctypes as C
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
h=api.counter_create().outputs['handle']
try:
 assert api.set_integer(h,7).status==0
 assert api.query(h).outputs['position']==7
 assert api.set_real(h,11.2).status==0
 assert api.query(h).outputs['position']==11
 assert api.set_integer(h,-1).status==1
 assert api.query(h).outputs['position']==11
 assert api.set_real(h,-2.4).status==1
 assert api.query(h).outputs['position']==11
 assert list(api.bounds(plan=h).outputs['values'])==[11,12]
 assert api.bounds(h,n_values=1).status==9
 assert api.update(h,[3],n_values=2).status==9
 assert api.update(h,[3,4],n_values=1).status==9
 assert api.query(h).outputs['position']==11
 assert list(api.update(h,[3,4]).outputs['values'])==[18,19]
 assert api.query(h).outputs['position']==18
finally:h.close()
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir()
            library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'bound-check.py',self.root/'python',library],folder)
