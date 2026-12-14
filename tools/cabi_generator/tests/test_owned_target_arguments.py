# SPDX-License-Identifier: MIT
"""Scalar native TARGET dummies borrow caller-owned values only during a call."""
import copy
import unittest
import test_forward_objects as fixture
import test_owned_output_arguments as outputs


class TargetInputTests(unittest.TestCase):
    setup_fixture = fixture.ForwardObjectTests.setup_fixture
    python_outputs = fixture.ForwardObjectTests.python_outputs
    emit = fixture.ForwardObjectTests.emit

    def setUp(self):
        fixture.ForwardObjectTests.setUp(self)
        source = fixture.SOURCE.replace('type(counter),intent(inout)::',
                                        'type(counter),intent(inout),target::')
        source = source.replace('type(counter),intent(in)::state',
                                'type(counter),intent(in),optional,target::state')
        source = source.replace(' position=state%position',
            ' integer,pointer::current\n if(.not.present(state))then\n'
            '  status=1\n  return\n end if\n current=>state%position\n position=current')
        self.text = source
        self.native.write_text(source, encoding='ascii')
        for entry in self.bridge['entries']:
            if entry['target'] == 'query':
                entry['owned_arguments']['state']['promote_optional'] = True
                if entry['name'] == 'other_query':
                    entry['owned_arguments']['state']['access'] = 'snapshot'
        self.emit()

    def test_target_retains_scalar_and_optional_reviews(self):
        self.assertIn('fb_object_state%value', self.source.read_text())
        baseline = copy.deepcopy(self.bridge)
        entry = next(e for e in self.bridge['entries'] if e['name'] == 'query')
        entry['owned_arguments']['state'].pop('promote_optional')
        with self.assertRaises(ValueError):self.emit()
        self.bridge = baseline
        for extra in ('pointer', 'allocatable', 'dimension(1)'):
            self.native.write_text(self.text.replace('optional,target::state',
                                                    'optional,target,'+extra+'::state'), encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text, encoding='ascii');self.emit()

    def test_checked_optimized_c_cpp_python(self):
        fixture.ForwardObjectTests.test_checked_optimized_c_cpp_python(self)


class TargetOutputTests(unittest.TestCase):
    setup_fixture = outputs.OwnedOutputTests.setup_fixture
    emit = outputs.OwnedOutputTests.emit
    python_outputs = outputs.OwnedOutputTests.python_outputs

    def setUp(self):
        outputs.OwnedOutputTests.setUp(self)
        self.text = self.text.replace('type(counter),intent(in)::left',
                                      'type(counter),intent(in),target::left').replace(
            'type(counter),intent(inout)::state', 'type(counter),intent(inout),target::state').replace(
            'type(counter),intent(out)::right', 'type(counter),intent(out),target::right')
        self.native.write_text(self.text, encoding='ascii');self.emit()

    def test_checked_optimized_c_cpp_python(self):
        outputs.OwnedOutputTests.test_checked_optimized_c_cpp_python(self)
