"""Reusable criteria for selecting exported beads across simulations."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np

from .simulation_data import SimulationData


@dataclass(frozen=True)
class BeadSelection:
    """Match static atom properties by exact value.

    Supply a single value or a tuple of alternatives for each field.
    A bead must match every specified field. Omitted fields impose no
    restriction, so BeadSelection() matches all exported beads.

    For example, BeadSelection(resname="CDL1", name=("PO41", "PO42"))
    selects both phosphates of each cardiolipin. Specify resname with
    resid when residue numbers repeat across species.
    """

    resname: str | tuple[str, ...] | None = None
    name: str | tuple[str, ...] | None = None
    resid: int | tuple[int, ...] | None = None

    def __post_init__(self):
        """Reject mutable criteria and values of the wrong type."""
        for field, kind in (("resname", str), ("name", str), ("resid", Integral)):
            value = getattr(self, field)
            if value is None:
                continue
            values = value if isinstance(value, tuple) else (value,)
            if not values:
                raise ValueError(f"{field} must contain at least one alternative.")
            if any(isinstance(v, bool) or not isinstance(v, kind) for v in values):
                raise TypeError(f"Expected {kind.__name__} values for {field}.")

    def apply(self, data: SimulationData) -> np.ndarray:
        """Return a fresh boolean mask in this simulation's exported atom order."""
        mask = np.ones(data.coordinates.shape[1], dtype=bool)
        for field in ("resname", "name", "resid"):
            values = getattr(self, field)
            if values is None:
                continue
            if field not in data.atom_properties:
                raise ValueError(f"Missing atom property {field} for bead selection.")
            mask &= np.isin(data.atom_properties[field], values)
        return mask


def selection_mask(data: SimulationData, selection: BeadSelection | np.ndarray) -> np.ndarray:
    """Resolve criteria or pass through an existing mask for caller validation."""
    if isinstance(selection, BeadSelection):
        return selection.apply(data)
    return np.asarray(selection)
