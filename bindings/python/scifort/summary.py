# SPDX-License-Identifier: MIT
"""Native distribution summaries with broadcast batch axes and trailing event axes."""
from ._summaries import SummaryMethods


class Summaries(SummaryMethods):
    """Batched existing summaries; inspect native NaNs for undefined statistics."""
    def __init__(self, api):
        self._bridge = api.summary_batch
