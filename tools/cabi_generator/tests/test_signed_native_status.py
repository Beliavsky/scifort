# SPDX-License-Identifier: MIT
"""Explicit signed completion codes publish usable native diagnostics transactionally."""
import unittest
import test_nonnegative_native_status as fixture


class SignedNativeStatusTests(fixture.NonnegativeNativeStatusTests):
    c_success = 'INT_MIN'
    c_failure = '-9'
    python_script = fixture.PYTHON.replace(
        '(0,1,2,17,2**31-1)', '(0,-3,-2**31,17,2**31-1)').replace(
        '(-1,-2,-2**31)', '(-1,-2,-9)')

    def setUp(self):
        super().setUp()
        self.entry['native_status_output']['completed'] = [-2**31, -3, 0, 17, 2**31-1]
        self.emit()

    def test_reviewed_selector_and_invalid_metadata(self):
        self.assertEqual(self.emit(), self.emit())
        self.assertIn('(-2147483647-1)', self.source.read_text())
        for codes in ([-3], [0, -3, -3], [0, -2**31-1], [0, 2**31], [0, False]):
            with self.subTest(codes=codes):
                self.entry['native_status_output']['completed'] = codes
                with self.assertRaises(ValueError):
                    self.emit()


if __name__ == '__main__':
    unittest.main()
