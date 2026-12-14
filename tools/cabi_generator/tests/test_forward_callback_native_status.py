# SPDX-License-Identifier: MIT
"""Forward native status callbacks and explicitly promoted optional procedures."""
import copy
import unittest
from unittest.mock import patch
import forward_array_subroutines
import forward_bridges
import generate
import test_callback_native_status as native_fixture
import test_optional_arrays as fixture


class ForwardCallbackStatusTests(unittest.TestCase):
    setup_fixture = fixture.OptionalArrayTests.setUp
    python_outputs = fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native = self.root/'native.f90'
        source = native_fixture.source().replace('module example_optional','module original')
        source = source.replace('subroutine map_', 'recursive subroutine map_')
        source = source.replace('procedure(map_complex) :: func', 'procedure(map_complex),optional :: func')
        self.text = source
        self.native.write_text(source, encoding='ascii')
        self.bridge = dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output='optional.f90')
        self.config['subroutines']={}
        for category in ('real','complex'):
            records=[dict(category=category,rank=2,intent=intent) for intent in ('in','out')]
            callback=dict(source='native.f90',module='original',interface='map_'+category,
                mode='array_subroutine',arguments=records,lifetime='call',native_status_argument='diagnostic')
            if category=='complex':callback['promote_optional']=True
            docs=dict(x='input array',failed='expected native callback failure',func='synchronous mapping',
                      y='mapped array',total='sum over successful calls',status='completion',context='borrowed context')
            entry=dict(name='apply_'+category,target='apply_'+category,shapes=dict(x=['n','n'],y=['n','n']),
                description='Forward a native status callback.',argument_docs={k:v for k,v in docs.items() if k!='context'},
                callback_adapters=dict(func=callback))
            self.bridge['entries'].append(entry)
            self.config['subroutines'][entry['name']]=dict(symbol='example_'+entry['name'],
                dimensions=[dict(name='n',minimum=0)],shapes=entry['shapes'],status_argument='status',
                invalid_status=1,shape_contract=True,recursive_adapter=True,description=entry['description'],
                callbacks=dict(func=dict(interface=forward_array_subroutines.interface_name(callback),
                    signature='arrays_to_arrays',context='context',error_status=8,
                    native_status_argument='fb_native_status',arguments=records)),argument_docs=docs)
        self.emit()

    def emit(self):
        for path,text in forward_bridges.artifacts(self.bridge,self.root).items():
            path.write_text(text, encoding='ascii')

    def test_reviewed_status_prefix_and_presence(self):
        baseline=copy.deepcopy(self.bridge)
        for name,value in (('native_status_argument',None),('native_status_argument','missing'),
                           ('promote_optional',False)):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][1]['callback_adapters']['func'][name]=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        del self.bridge['entries'][1]['callback_adapters']['func']['promote_optional']
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(baseline)
        self.bridge['entries'][0]['callback_adapters']['func']['promote_optional']=True
        with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        self.native.write_text(self.text.replace('recursive subroutine map_real','pure subroutine map_real'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()
        generate.generate(self.config,self.root)

    def test_checked_optimized_c_cpp_python(self):
        original_run=native_fixture.run
        def run(command,folder):
            command=list(command)
            if command[0]=='gfortran':
                index=command.index(self.source)
                command.insert(index,self.native)
            return original_run(command,folder)
        with patch.object(native_fixture,'run',side_effect=run):
            native_fixture.CallbackNativeStatusTests.test_checked_optimized_c_cpp_python(self)
