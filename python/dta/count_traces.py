"""Frame-resolved counts with their replica and subunit identifiers."""

from dataclasses import dataclass
from typing import Literal

import numpy as np

SubunitMode = Literal["separate", "sum"]


@dataclass(frozen=True, eq=False)
class CountTrace:
    """One count per frame, with zero-based replica and subunit indices.

    A standalone site has no replica index. A summed trace or a plain Site
    has no subunit index. Counts may share storage with the site.
    """

    counts: np.ndarray
    replica_index: int | None = None
    subunit_index: int | None = None
