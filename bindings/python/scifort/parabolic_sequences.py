# SPDX-License-Identifier: MIT
"""SciFort sequence sizing rules above the reusable generated array layer."""
import math
from numbers import Real
import operator

import numpy as np


class ParabolicCylinderSequences:
    """Allocate native parabolic-cylinder sequences from their requested order."""

    def __init__(self, values):
        self._values = values

    @staticmethod
    def _real_count(v):
        if isinstance(v, (bool, np.bool_)) or not isinstance(v, Real):
            raise TypeError('v must be a real scalar order')
        if abs(v) > 100000 or not math.isfinite(v):
            raise ValueError('v must be finite with abs(v) <= 100000')
        return max(math.trunc(float(v)), 1) + 1

    def pbdv_seq(self, v, x, *, out=None):
        """D values and x derivatives; length max(int(v), 1) + 1."""
        count = self._real_count(v)
        return self._values.pbdv_seq(v, x, count=count, out=out)

    def pbvv_seq(self, v, x, *, out=None):
        """V values and x derivatives; length max(int(v), 1) + 1."""
        count = self._real_count(v)
        return self._values.pbvv_seq(v, x, count=count, out=out)

    def pbdn_seq(self, n, z, *, out=None):
        """Complex D_k and z derivatives, k=0..max(n, 1)."""
        if isinstance(n, (bool, np.bool_)):
            raise TypeError('n must be an integer order')
        n = operator.index(n)
        if not 0 <= n <= 100000:
            raise ValueError('n must be in 0..100000')
        point = np.asarray(z)
        if point.ndim or point.dtype.kind not in 'iufc':
            raise TypeError('z must be a real or complex scalar point')
        return self._values.pbdn_seq(n, np.array([z], dtype=np.complex128),
                                     count=max(n, 1) + 1, out=out)
