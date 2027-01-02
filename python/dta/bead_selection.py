"""Reusable criteria for selecting exported beads across simulations."""

from collections.abc import Sequence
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


Criteria = BeadSelection | Sequence[BeadSelection]
Selection = Criteria | np.ndarray


def is_criteria(value: object) -> bool:
    """Distinguish bead criteria from positional atom indices and masks."""
    return isinstance(value, BeadSelection) or (
        isinstance(value, Sequence) and any(isinstance(item, BeadSelection) for item in value)
    )


def selection_mask(data: SimulationData, selection: Selection) -> np.ndarray:
    """Union criteria in export order, or pass through a mask for caller validation."""
    if isinstance(selection, BeadSelection):
        return selection.apply(data)
    if is_criteria(selection):
        mask = np.zeros(data.coordinates.shape[1], dtype=bool)
        for item in selection:
            if not isinstance(item, BeadSelection):
                raise TypeError("Every item in a selection union must be a BeadSelection.")
            mask |= item.apply(data)
        return mask
    return np.asarray(selection)
