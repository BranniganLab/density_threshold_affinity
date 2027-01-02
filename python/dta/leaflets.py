"""Assign lipid leaflets independently of the analysis grid."""

from __future__ import annotations

from typing import Literal

import numpy as np
from .bead_selection import Selection, selection_mask
from scipy.spatial import cKDTree

from .simulation_data import SimulationData


class LeafletAssignments:
    """Per-frame leaflet signs for selected molecules in one simulation.

    Use from_head_tail_heights, from_reference_height or from_local_midplane. Each method
    accepts a BeadSelection, a union of selections, or a boolean mask. Every bead of a
    selected molecule inherits its sign, including beads outside the grid.
    Signs are +1 for outer and -1 for inner. Ties go to the outer leaflet.

    Attributes
    ----------
    labels : ndarray
        Read-only int8 array shaped (frames, selected molecules).
    molecule_indices : ndarray
        SimulationData molecule index for each column of labels.
    """

    def __init__(self, data: SimulationData, molecule_indices: np.ndarray, labels: np.ndarray):
        """Store precomputed signs, one column per distinct molecule index."""
        indices = np.asarray(molecule_indices)
        signs = np.asarray(labels)
        if (indices.ndim != 1 or indices.dtype.kind not in "iu" or not indices.size):
            raise ValueError("Expected a nonempty vector of molecule indices.")
        if (np.any(indices < 0) or np.any(indices >= len(data.molecule_keys))
                or np.unique(indices).size != indices.size):
            raise ValueError("Expected distinct molecule indices from this simulation.")
        if (signs.shape != (len(data.frame_indices), len(indices))
                or not np.all((signs == 1) | (signs == -1))):
            raise ValueError("Expected +1 or -1 for each frame and selected molecule.")
        self.files = data.record.files
        self.frame_indices = data.frame_indices.copy()
        self.molecule_indices = indices.copy()
        self.labels = signs.astype(np.int8)
        for array in (self.frame_indices, self.molecule_indices, self.labels):
            array.setflags(write=False)

    @classmethod
    def from_head_tail_heights(
        cls, data: SimulationData, selection: Selection | None = None, *,
        heads: Selection | None = None, tails: Selection | None = None,
        head: Selection | None = None, tail: Selection | None = None,
    ) -> LeafletAssignments:
        """Compare mean head and tail z for each molecule (Tcl 0 and 1).

        Each molecule matched by either heads or tails must have both.
        Supply selection to restrict sorting to an explicit set of molecules.
        The singular keywords head and tail are also accepted.

        With selection alone, compare the second exported bead (first for
        names ending in PA) to the last. Export complete lipids for this rule.
        """
        if (heads is not None and head is not None) or (tails is not None and tail is not None):
            raise ValueError("Use only one spelling of each head or tail argument.")
        heads = heads if heads is not None else head
        tails = tails if tails is not None else tail
        if (heads is None) != (tails is None):
            raise ValueError("Supply both head and tail selections or neither.")
        if heads is None:
            if selection is None:
                raise ValueError("Automatic sorting requires a molecule selection.")
            target = _Targets(data, selection)
            rows = np.flatnonzero(np.isin(data.molecule_indices, target.molecule_indices))
            heads, tails = target.termini(data, rows)
            for frame, xyz in enumerate(data.coordinates):
                target.labels[frame] = np.where(xyz[heads, 2] < xyz[tails, 2], -1, 1)
        else:
            head_mask = _checked_mask(data, heads)
            tail_mask = _checked_mask(data, tails)
            target = _Targets(data, head_mask | tail_mask if selection is None else selection)
            ids = target.molecule_indices
            groups = []
            for role, mask in (("head", head_mask), ("tail", tail_mask)):
                selected = np.flatnonzero(mask)
                if selection is not None:
                    selected = selected[np.isin(data.molecule_indices[selected], ids)]
                index = np.searchsorted(ids, data.molecule_indices[selected])
                counts = np.bincount(index, minlength=len(ids))
                if not counts.all():
                    key = data.molecule_keys[ids[np.argmin(counts)]]
                    raise ValueError(f"Each molecule needs both head and tail beads. {key} has no {role} beads.")
                groups.append((selected, index, counts))
            for frame, xyz in enumerate(data.coordinates):
                head_z, tail_z = (np.bincount(index, weights=xyz[sel, 2]) / counts
                                  for sel, index, counts in groups)
                target.labels[frame] = np.where(head_z < tail_z, -1, 1)
        return cls(data, target.molecule_indices, target.labels)

    @classmethod
    def from_reference_height(cls, data: SimulationData, selection: Selection, *,
                              reference: Selection | None = None) -> LeafletAssignments:
        """Compare each selected lipid COM z to zero or a reference COM (Tcl 2).

        Both centers of mass use only the exported beads in their respective
        masks. The reference is recomputed on each frame.
        """
        target = _Targets(data, selection)
        bead_mass, totals = target.masses(data)
        ref = None if reference is None else _select(data, reference)
        mass = None if ref is None else _masses(data, ref)
        for frame, xyz in enumerate(data.coordinates):
            z = np.bincount(target.groups, weights=bead_mass * xyz[target.rows, 2]) / totals
            plane = 0 if ref is None else np.average(xyz[ref, 2], weights=mass)
            target.labels[frame] = np.where(z < plane, -1, 1)
        return cls(data, target.molecule_indices, target.labels)

    @classmethod
    def from_local_midplane(cls, data: SimulationData, selection: Selection, *,
                            radius: float, reference: Selection | None = None,
                            geometry: Literal["3d", "xy"] = "3d") -> LeafletAssignments:
        """Compare each selected lipid COM z to a local reference COM (Tcl 3).

        Radius is in Å. The periodic 3D search includes reference beads
        within radius of any selected target bead, counting each once.
        With geometry="xy", use a periodic circle centered on the target
        COM in the membrane plane. The default reference includes exported
        PO4, GL1, GL2, AM1 and AM2 beads across both leaflets.

        Supply whole, centered molecules. Periodic wrapping applies to
        neighbor searches only. Heights use the original z coordinates.
        """
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("radius must be positive and finite.")
        if geometry not in ("3d", "xy"):
            raise ValueError("geometry must be '3d' or 'xy'.")
        target = _Targets(data, selection)
        if reference is None:
            reference = np.isin(data.atom_properties["name"], ["PO4", "GL1", "GL2", "AM1", "AM2"])
        ref = _select(data, reference)
        mass = _masses(data, ref)
        bead_mass, totals = target.masses(data)
        dims = 2 if geometry == "xy" else 3
        box = data.box_lengths[:, :dims]
        if box.shape != (len(target.labels), dims) or not np.all(np.isfinite(box) & (box > 0)):
            raise ValueError("Periodic searches require positive finite box lengths.")
        order = np.argsort(target.groups, kind="stable")
        starts = np.r_[0, np.bincount(target.groups).cumsum()]
        for frame, xyz in enumerate(data.coordinates):
            targets = xyz[target.rows].astype(float, copy=False)
            centers = np.column_stack([np.bincount(target.groups, weights=bead_mass * axis) / totals
                                       for axis in targets.T])
            lengths = box[frame]
            # A cutoff spanning the minimum-image box includes all references.
            if radius >= np.linalg.norm(lengths) / 2:
                plane = np.average(xyz[ref, 2], weights=mass)
                target.labels[frame] = np.where(centers[:, 2] < plane, -1, 1)
                continue
            wrapped = xyz[ref, :dims].astype(float, copy=False) % lengths
            # Tiny negative coordinates can round up to the box length.
            wrapped[wrapped == lengths] = 0
            tree = cKDTree(wrapped, boxsize=lengths)
            points = (centers[:, :2] if dims == 2 else targets[order]) % lengths
            for i, center in enumerate(centers):
                if dims == 2:
                    neighbors = tree.query_ball_point(points[i], radius)
                else:
                    hits = tree.query_ball_point(points[starts[i]:starts[i + 1]], radius)
                    neighbors = sorted({j for group in hits for j in group})
                if not neighbors or not mass[neighbors].sum():
                    key = data.molecule_keys[target.molecule_indices[i]]
                    raise ValueError(f"No positive-mass reference near {key} in frame {data.frame_indices[frame]}.")
                plane = np.average(xyz[ref[neighbors], 2], weights=mass[neighbors])
                target.labels[frame, i] = -1 if center[2] < plane else 1
        return cls(data, target.molecule_indices, target.labels)


class _Targets:
    """Temporary row groups for frame-wise reductions."""

    def __init__(self, data: SimulationData, selection: Selection):
        self.rows = _select(data, selection)
        self.molecule_indices, self.groups = np.unique(
            data.molecule_indices[self.rows], return_inverse=True
        )
        self.groups = self.groups.ravel()
        self.labels = np.empty((len(data.frame_indices), len(self.molecule_indices)), dtype=np.int8)

    def termini(self, data, rows):
        """Choose default head and tail rows in exported order within each lipid."""
        ids = self.molecule_indices
        rows = rows[np.argsort(data.molecule_indices[rows], kind="stable")]
        starts = np.flatnonzero(np.r_[True, np.diff(data.molecule_indices[rows]) != 0])
        ends = np.r_[starts[1:], len(rows)] - 1
        offsets = np.array([0 if data.molecule_keys[i][0].endswith("PA") else 1 for i in ids])
        if np.any(starts + offsets >= ends):
            raise ValueError("Automatic sorting requires distinct head and tail beads.")
        return rows[starts + offsets], rows[ends]

    def masses(self, data):
        """Return bead masses and molecule totals for division after summation."""
        mass = _masses(data, self.rows)
        totals = np.bincount(self.groups, weights=mass)
        if np.any(totals <= 0):
            raise ValueError("Each selected molecule needs positive total mass.")
        return mass, totals


def _checked_mask(data, mask):
    """Validate each mask before combining selections to prevent broadcasting."""
    mask = selection_mask(data, mask)
    if mask.dtype.kind != "b" or mask.shape != (data.coordinates.shape[1],):
        raise ValueError("Expected one boolean per exported atom.")
    return mask


def _select(data, mask):
    """Return the exported rows of a nonempty boolean selection."""
    rows = np.flatnonzero(_checked_mask(data, mask))
    if not rows.size:
        raise ValueError("Leaflet selections cannot be empty.")
    return rows


def _masses(data, rows):
    """Read validated masses for a center-of-mass calculation."""
    if "mass" not in data.atom_properties:
        raise ValueError("Center-of-mass sorting requires exported masses.")
    mass = np.asarray(data.atom_properties["mass"][rows], dtype=float)
    if not np.all(np.isfinite(mass) & (mass >= 0)) or not mass.sum():
        raise ValueError("Expected finite nonnegative masses with positive total mass.")
    return mass


def leaflet_source(data: SimulationData, leaflets: LeafletAssignments | None,
                   selection: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return sign matrix and per-atom columns without expanding a trajectory."""
    frames, atoms = data.coordinates.shape[:2]
    if leaflets is None:
        labels = data.user_fields.get("user2")
        if labels is None or labels.shape != (frames, atoms):
            raise ValueError("Expected user2 leaflet labels for every frame and atom.")
        return labels, np.arange(atoms)
    if (leaflets.files != data.record.files or len(leaflets.labels) != frames
            or not np.array_equal(leaflets.frame_indices, data.frame_indices)):
        raise ValueError("Leaflet assignments must match the simulation and frames.")
    mapping = np.full(len(data.molecule_keys), -1, dtype=np.intp)
    mapping[leaflets.molecule_indices] = np.arange(len(leaflets.molecule_indices))
    columns = mapping[data.molecule_indices]
    if np.any(columns[selection] < 0):
        raise ValueError("Leaflet assignments must cover every selected molecule.")
    return leaflets.labels, columns
