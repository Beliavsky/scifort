# SPDX-License-Identifier: MIT
"""Existing vector and matrix densities with broadcast parameter batches."""
from ._densities import DensityMethods


class Densities(DensityMethods):
    """Batched densities and log densities with trailing event axes."""
    def __init__(self, api):
        self._bridge = api.density_batch
