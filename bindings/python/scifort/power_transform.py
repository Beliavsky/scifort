# SPDX-License-Identifier: MIT
"""Stable public facade for generated power-transform interfaces."""
from ._generated import Power_transform as GeneratedPowerTransform


class PowerTransforms(GeneratedPowerTransform):
    """Retain the public class name; NumPy reductions are generated from policy."""
