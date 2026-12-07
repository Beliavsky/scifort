# SPDX-License-Identifier: MIT
"""SciFort Lambda sequence sizing above the reusable array layer."""
import math
from numbers import Real

import numpy as np


class LambdaSequences:
    """Jahnke-Emden Lambda values and x derivatives for native fractional orders."""

    def __init__(self, values):
        self._values = values

    def lmbda(self, v, x, *, out=None):
        """Return orders frac(v) through v with count=int(v)+1, including v=0."""
        if isinstance(v, (bool, np.bool_)) or not isinstance(v, Real):
            raise TypeError('v must be a real scalar order')
        if not 0 <= v <= 100000 or not math.isfinite(v):
            raise ValueError('v must be finite and in 0..100000')
        count = math.trunc(float(v)) + 1
        return self._values.lmbda(v, x, count=count, out=out)
