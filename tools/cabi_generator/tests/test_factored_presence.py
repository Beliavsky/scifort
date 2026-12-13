# SPDX-License-Identifier: MIT
"""Factored presence retains rank/presence contracts while bounding native calls."""
import copy
import unittest
from test_coupled_rank_dispatch import CoupledRankTests as _Coupled
from test_independent_rank_dispatch import IndependentRankTests as _Independent
from test_forward_logical_rank_inputs import LogicalRankInputTests as _Optional
from test_integer_array_callbacks import IntegerCallbackTests as _Callback


class FactoredCoupledTests(_Coupled):
    baseline_setup=_Coupled.setUp

    def setUp(self):
        self.baseline_setup()
        for entry in self.bridge['entries']:entry['rank_dispatch']['factor_presence']=True

    def test_bounded_native_calls_and_strict_opt_in(self):
        text=self.emit()[self.source]
        self.assertLess(text.count('call fb_native_evaluate'),16)
        self.assertLess(text.count('call fb_native_wide'),80)
        self.assertIn('subroutine fb_invoke_native',text)
        original=copy.deepcopy(self.bridge)
        for value in (None,0,1,'true'):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['rank_dispatch']['factor_presence']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        dispatch=self.bridge['entries'][0]['rank_dispatch']
        del dispatch['independent_arrays'];del dispatch['coupled_arrays']
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        self.bridge['entries'][0]['rank_dispatch']['arrays']['mask']='fb_private_shape'
        with self.assertRaisesRegex(ValueError,'reserved'):self.emit()
        self.bridge=copy.deepcopy(original)
        for entry in self.bridge['entries']:entry['rank_dispatch']['factor_presence']=False
        disabled=self.emit()
        for entry in self.bridge['entries']:del entry['rank_dispatch']['factor_presence']
        self.assertEqual(disabled,self.emit())


class FactoredIndependentTests(_Independent):
    baseline_setup=_Independent.setUp

    def setUp(self):
        self.baseline_setup()
        self.bridge['entries'][0]['rank_dispatch']['factor_presence']=True
        self.emit()


class FactoredOptionalTests(unittest.TestCase):
    setup_fixture=_Optional.setup_fixture
    python_outputs=_Optional.python_outputs
    emit=_Optional.emit
    baseline_setup=_Optional.setUp
    test_independently_ranked_optional_masks=_Optional.test_independently_ranked_optional_masks

    def setUp(self):
        self.baseline_setup()
        self.bridge['entries'][0]['rank_dispatch']['factor_presence']=True


class FactoredCallbackTests(unittest.TestCase):
    setup_fixture=_Callback.setup_fixture
    python_outputs=_Callback.python_outputs
    setUp=_Callback.setUp
    test_callbacks_with_independent_rank_dispatch=(
        _Callback.test_callbacks_with_independent_rank_dispatch)

    def emit(self):
        for entry in self.bridge['entries']:
            if entry.get('rank_dispatch',{}).get('independent_arrays'):
                entry['rank_dispatch']['factor_presence']=True
        return _Callback.emit(self)


del _Coupled,_Independent,_Optional

if __name__=='__main__':unittest.main()
