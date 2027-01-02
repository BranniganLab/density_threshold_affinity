"""Assign beads to a polar grid once and reuse their identities for analysis."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np

from ..bead_selection import Criteria, is_criteria, selection_mask
from ..simulation_data import SimulationData
from .polar_grid import PolarBinGrid
from .utils import BinAddress


@dataclass(frozen=True, eq=False, init=False)
class BinAssignments:
    """Store one flat bin ID per frame and assigned atom, with -1 outside the grid.

    Parameters
    ----------
    grid : PolarBinGrid
        Grid centered at the origin of the supplied Cartesian coordinates.
    coordinates : SimulationData or ndarray
        Loaded simulation or prepared coordinates of shape (frames, atoms, 3). The positive x axis
        defines zero azimuth. Only x and y are used.
    atom_indices : ndarray or BeadSelection or sequence of BeadSelection, optional
        Unique row positions to assign in the input atom axis. Defaults to all
        rows. These positions are independent of the original VMD atom numbers.
        For a simulation, one or more criteria select rows in exported order.
    selection : BeadSelection or sequence of BeadSelection, optional
        Keyword alternative to passing criteria as the third argument.

    Attributes
    ----------
    atom_indices : ndarray
        Input row for each column of bin_ids, in the requested order.
    bin_ids : ndarray
        Read-only int32 array of shape (frames, assigned atoms).

    All reduction inputs follow the assigned column order. Boolean selections
    may be static (atoms,) or frame-dependent (frames, atoms). Omit a selection
    to include all in-grid observations. Coordinates are not retained.
    """

    grid: PolarBinGrid
    atom_indices: np.ndarray
    bin_ids: np.ndarray

    def __init__(self, grid: PolarBinGrid, coordinates: SimulationData | np.ndarray,
                 atom_indices: np.ndarray | Criteria | None = None, *,
                 selection: Criteria | None = None) -> None:
        if selection is not None:
            if atom_indices is not None:
                raise ValueError("Supply either atom_indices or selection, not both.")
            if not is_criteria(selection):
                raise TypeError("selection must be a BeadSelection or a nonempty sequence of them.")
            atom_indices = selection
        if is_criteria(atom_indices):
            if not isinstance(coordinates, SimulationData):
                raise TypeError("A BeadSelection requires SimulationData with atom properties.")
            atom_indices = np.flatnonzero(selection_mask(coordinates, atom_indices))
        if isinstance(coordinates, SimulationData):
            coordinates = coordinates.coordinates
        xyz = np.asarray(coordinates)
        if xyz.ndim != 3 or xyz.shape[2] != 3 or xyz.dtype.kind not in "iuf":
            raise ValueError("Expected real coordinates shaped (frames, atoms, 3).")
        frames, atoms, _ = xyz.shape
        if atom_indices is None:
            indices = np.arange(atoms)
        else:
            indices = np.asarray(atom_indices)
            if (indices.ndim != 1 or indices.dtype.kind not in "iu"
                    or np.any(indices >= atoms) or np.any(indices < 0)
                    or np.unique(indices).size != indices.size):
                raise ValueError("Expected unique, in-range integer atom indices.")
            indices = indices.astype(np.intp, copy=True)

        # Bound temporary coordinate storage to one frame, including for memmaps.
        ids = np.empty((frames, indices.size), dtype=np.int32)
        for frame, positions in enumerate(xyz):
            xy = positions[:, :2] if atom_indices is None else positions[indices, :2]
            x, y = xy.astype(float, copy=False).T
            ids[frame] = grid.map_coords_to_bin_ids(np.hypot(x, y), np.arctan2(y, x))

        indices.setflags(write=False)
        ids.setflags(write=False)
        object.__setattr__(self, "grid", grid)
        object.__setattr__(self, "atom_indices", indices)
        object.__setattr__(self, "bin_ids", ids)

    def _observations(
        self, selection: np.ndarray | None
    ) -> Iterator[tuple[np.ndarray, np.ndarray]]:
        """Yield valid IDs and their atom masks one frame at a time."""
        if selection is not None:
            selection = np.asarray(selection)
            if selection.dtype.kind != "b" or selection.shape not in (
                self.atom_indices.shape, self.bin_ids.shape
            ):
                raise ValueError("Expected a boolean selection per atom or per frame and atom.")
            selection = np.broadcast_to(selection, self.bin_ids.shape)
        for frame, ids in enumerate(self.bin_ids):
            keep = ids >= 0
            if selection is not None:
                keep &= selection[frame]
            yield ids[keep], keep

    def calculate_binned_counts(self, selection: np.ndarray | None = None) -> np.ndarray:
        """Count selected beads in (frame, radial bin, angular bin) order."""
        grid = self.grid
        counts = np.empty((len(self.bin_ids), grid.n_bins), dtype=np.intp)
        for frame, (ids, _) in enumerate(self._observations(selection)):
            counts[frame] = np.bincount(ids, minlength=grid.n_bins)
        return counts.reshape(len(counts), grid.r.n_bins, grid.theta.n_bins)

    def calculate_binned_mean(self, values: np.ndarray,
                              selection: np.ndarray | None = None) -> np.ndarray:
        """Average a property over selected bead observations in each bin.

        Supply one real value per assigned atom or per frame and assigned atom.
        Each observation has equal weight across frames. Empty bins return NaN.
        """
        values = np.asarray(values)
        if values.dtype.kind not in "iuf" or values.shape not in (
            self.atom_indices.shape, self.bin_ids.shape
        ):
            raise ValueError("Expected real values per atom or per frame and atom.")
        values = np.broadcast_to(values, self.bin_ids.shape)
        totals = np.zeros(self.grid.n_bins)
        counts = np.zeros(self.grid.n_bins, dtype=np.int64)
        for frame, (ids, keep) in enumerate(self._observations(selection)):
            weights = values[frame, keep].astype(totals.dtype, copy=False)
            totals += np.bincount(ids, weights=weights, minlength=self.grid.n_bins)
            counts += np.bincount(ids, minlength=self.grid.n_bins)
        means = np.full(self.grid.n_bins, np.nan)
        np.divide(totals, counts, out=means, where=counts > 0)
        return means.reshape(self.grid.r.n_bins, self.grid.theta.n_bins)

    def count_unique_molecules(self, molecule_indices: np.ndarray,
                               selection: np.ndarray | None = None, *,
                               bins: Iterable[BinAddress] | None = None) -> np.ndarray | int:
        """Count distinct visitors to each bin, or to the union of a site's bins.

        Supply a stable integer molecule identity per assigned atom. Multiple
        selected beads and repeat visits by one molecule count once per bin.
        With bins supplied, count that molecule only once across the whole site.
        """
        molecules = np.asarray(molecule_indices)
        if molecules.shape != self.atom_indices.shape or molecules.dtype.kind not in "iu":
            raise ValueError("Expected one integer molecule ID per assigned atom.")
        # Compact even sparse molecule labels before packing (bin, molecule) pairs.
        labels, inverse = np.unique(molecules, return_inverse=True)
        width = max(1, labels.size)
        members = None
        if bins is not None:
            members = np.zeros(self.grid.n_bins, dtype=bool)
            members[[self.grid.bin_id(address) for address in bins]] = True

        # Deduplicate in blocks to avoid a trajectory-sized array of pair IDs.
        blocks = []
        pending = []
        size = 0
        for ids, keep in self._observations(selection):
            visitors = inverse[keep]
            if members is None:
                keys = ids.astype(np.int64) * width + visitors
            else:
                keys = visitors[members[ids]]
            if keys.size:
                pending.append(keys)
                size += keys.size
            if size >= 1_000_000:
                blocks.append(np.unique(np.concatenate(pending)))
                pending.clear()
                size = 0

        if pending:
            blocks.append(np.unique(np.concatenate(pending)))
        if not blocks:
            return 0 if members is not None else np.zeros(
                (self.grid.r.n_bins, self.grid.theta.n_bins), dtype=np.intp
            )
        unique = blocks[0] if len(blocks) == 1 else np.unique(np.concatenate(blocks))
        if members is not None:
            return unique.size
        counts = np.bincount(unique // width, minlength=self.grid.n_bins)
        return counts.reshape(self.grid.r.n_bins, self.grid.theta.n_bins)
