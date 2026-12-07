# SPDX-License-Identifier: MIT
"""Native spheroidal degree-range sizing above the generic array layer."""
import operator

import numpy as np


class SpheroidalSequences:
    """Characteristic values for degrees m through n, including empty ranges."""

    def __init__(self, values):
        self._values = values

    @staticmethod
    def _range(m, n):
        for value in (m, n):
            if isinstance(value, (bool, np.bool_)):
                raise TypeError('m and n must be integer orders/degrees')
        m, n = operator.index(m), operator.index(n)
        if not 0 <= m <= 32766 or not -32766 <= n <= 32766:
            raise ValueError('m must be in 0..32766 and n in -32766..32766')
        return m, n, max(0, n - m + 1)

    def pro_cv_seq(self, m, n, c, *, out=None):
        """Prolate characteristic values with length max(0, n-m+1)."""
        m, n, count = self._range(m, n)
        return self._values.pro_cv_seq(m, n, c, count=count, out=out)

    def obl_cv_seq(self, m, n, c, *, out=None):
        """Oblate characteristic values with length max(0, n-m+1)."""
        m, n, count = self._range(m, n)
        return self._values.obl_cv_seq(m, n, c, count=count, out=out)
