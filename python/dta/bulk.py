"""Bulk membrane reference distributions for site occupancy measurements."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from .bead_selection import BeadSelection, selection_mask

from .bin_logic import CartesianBinGrid
from .leaflets import LeafletAssignments, leaflet_source
from .simulation_data import SimulationData
from .utils import calculate_hist_mode


class BulkOccupancy:
    """Count selected beads in fixed rectangular patches of a bulk membrane.

    Supply a BeadSelection or exported atom mask and leaflet assignments
    covering those molecules. Omit leaflets to use exported user2 signs.
    Sample every stride-th exported frame starting with the first. As in
    get_counts.tcl, beads exactly on patch edges are excluded.

    counts[frame, leaflet, patch] uses sampled frame order, outer then inner
    leaflets and flat Cartesian bin IDs. counts_histogram pools all observations,
    including empty patches. No trajectory coordinates are retained.
    """

    def __init__(self, data: SimulationData, grid: CartesianBinGrid, selection: BeadSelection | np.ndarray,
                 *, leaflets: LeafletAssignments | None = None, stride: int = 1):
        if not isinstance(grid, CartesianBinGrid):
            raise TypeError("grid must be a CartesianBinGrid.")
        if isinstance(stride, bool) or not isinstance(stride, int) or stride < 1:
            raise ValueError("stride must be a positive integer.")
        selection = selection_mask(data, selection)
        if selection.dtype.kind != "b" or selection.shape != (data.coordinates.shape[1],):
            raise ValueError("Expected one boolean per exported atom.")
        if not selection.any() or not len(data.coordinates):
            raise ValueError("Bulk counting requires selected atoms and frames.")

        self.record = data.record
        self.grid = grid
        self.selection = selection.copy()
        self.selection.setflags(write=False)
        self.frame_indices = data.frame_indices[::stride].copy()
        self.frame_indices.setflags(write=False)
        labels, columns = leaflet_source(data, leaflets, selection)
        columns = columns[selection]
        rows = np.flatnonzero(selection)
        counts = np.empty((len(self.frame_indices), 2, grid.n_bins), dtype=np.intp)
        for i, xyz in enumerate(data.coordinates[::stride]):
            signs = labels[i * stride, columns]
            if not np.all((signs == 1) | (signs == -1)):
                raise ValueError(f"Unassigned leaflet in frame {self.frame_indices[i]}.")
            ids = grid.map_coords_to_bin_ids(xyz[rows, 0], xyz[rows, 1], exclude_edges=True)
            for side, sign in enumerate((1, -1)):
                inside = (ids >= 0) & (signs == sign)
                counts[i, side] = np.bincount(ids[inside], minlength=grid.n_bins)
        self._set_counts(counts)

    @staticmethod
    def grid_for_area(data: SimulationData, area: float, *,
                      reference: BeadSelection | np.ndarray | None = None, frame: int = 0) -> CartesianBinGrid:
        """Tile square patches of the requested area (Å²) using Tcl's margins.

        Use the xy extent of PO4 beads or a custom reference selection at one
        exported frame position. Start one patch width inside each minimum
        and stop before the origin reaches the maximum minus one width.
        """
        if not np.isfinite(area) or area <= 0:
            raise ValueError("Patch area must be positive and finite.")
        if reference is None:
            reference = data.atom_properties["name"] == "PO4"
        reference = selection_mask(data, reference)
        if (reference.dtype.kind != "b" or reference.shape != (data.coordinates.shape[1],)
                or not reference.any()):
            raise ValueError("Provide a nonempty reference mask or export PO4 beads.")
        xy = data.coordinates[frame, reference, :2].astype(float)
        width = np.sqrt(area)
        start = xy.min(axis=0) + width
        stop = xy.max(axis=0) - width
        if not np.all(np.isfinite(xy)) or np.any(stop <= start):
            raise ValueError("Reference extent must fit at least one patch on each axis.")
        nx, ny = map(int, np.ceil((stop - start) / width))
        x, y = start
        return CartesianBinGrid(x, x + nx * width, y, y + ny * width, nx, ny)

    @classmethod
    def from_dat_file(cls, filepath: str | Path) -> BulkOccupancy:
        """Load pooled Tcl counts without inferring unavailable grid or frame metadata."""
        counts = np.loadtxt(filepath, ndmin=2)
        if (not counts.size or not np.isfinite(counts).all() or np.any(counts < 0)
                or np.any(counts != np.floor(counts))):
            raise ValueError("Expected nonempty nonnegative integer bulk counts.")
        result = cls.__new__(cls)
        result.record = result.grid = result.selection = result.frame_indices = None
        result._file_shape = counts.shape
        result._set_counts(counts.astype(np.intp).ravel())
        return result

    def to_dat_file(self, filepath: str | Path) -> None:
        """Write Tcl-compatible integer counts, replacing any existing file.

        Each row is a patch trace across sampled frames. Outer rows precede
        inner rows, with x varying fastest within each leaflet. Imported
        counts retain their original row and column layout.
        """
        if self.grid is None:
            rows = self.counts.reshape(self._file_shape)
        else:
            frames = len(self.counts)
            patches = self.counts.reshape(frames, 2, *self.grid.shape)
            rows = patches.transpose(1, 3, 2, 0).reshape(-1, frames)
        np.savetxt(filepath, rows, fmt="%d")

    def _set_counts(self, counts: np.ndarray) -> None:
        """Pool once so multiple sites can share the same reference histogram."""
        self.counts = counts
        self.counts.setflags(write=False)
        self.counts_histogram = np.bincount(counts.ravel())
        self.counts_histogram.setflags(write=False)

    @property
    def n_peak(self) -> int:
        """Most frequent bulk count, choosing the smaller count on ties."""
        return calculate_hist_mode(self.counts_histogram)
