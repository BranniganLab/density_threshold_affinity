"""Axis-aligned rectangular bins with x-major, y-fastest indexing."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .polar_grid import GridDim


@dataclass(frozen=True, init=False)
class CartesianBinGrid:
    """Uniform rectangular lattice with independent x and y dimensions.

    Supply the outer bounds and number of bins on each axis. Addresses
    are (x_index, y_index) pairs. Coordinates do not wrap at the edges.
    """

    x: GridDim
    y: GridDim

    def __init__(self, x_min: float, x_max: float, y_min: float, y_max: float,
                 n_x: int, n_y: int):
        for lower, upper, count in ((x_min, x_max, n_x), (y_min, y_max, n_y)):
            if not np.isfinite([lower, upper]).all() or lower >= upper:
                raise ValueError("Grid bounds must be finite and increasing.")
            if isinstance(count, bool) or not isinstance(count, int) or count <= 0:
                raise ValueError("Bin counts must be positive integers.")
        if n_x * n_y > np.iinfo(np.int32).max:
            raise ValueError("Grid is too large for int32 bin IDs.")
        object.__setattr__(self, "x", GridDim(x_min, x_max, n_x))
        object.__setattr__(self, "y", GridDim(y_min, y_max, n_y))

    @property
    def shape(self) -> tuple[int, int]:
        """Number of bins along x and y."""
        return self.x.n_bins, self.y.n_bins

    @property
    def n_bins(self) -> int:
        """Total number of rectangles."""
        return self.x.n_bins * self.y.n_bins

    @property
    def bin_areas(self) -> np.ndarray:
        """Area of every bin, indexed by x then y."""
        return np.full(self.shape, self.x.bin_width * self.y.bin_width)

    def calc_bin_area(self, bin_address: tuple[int, int]) -> float:
        """Return the area of a valid bin."""
        self.bin_id(bin_address)
        return self.x.bin_width * self.y.bin_width

    def bin_id(self, address: tuple[int, int]) -> int:
        """Flatten a valid address in row-major order."""
        return int(np.ravel_multi_index(address, self.shape))

    def bin_address(self, bin_id: int) -> tuple[int, int]:
        """Recover an (x, y) address from a valid flat ID."""
        x, y = np.unravel_index(bin_id, self.shape)
        return int(x), int(y)

    def map_coords_to_bin_ids(self, x: np.ndarray, y: np.ndarray, *,
                              exclude_edges: bool = False) -> np.ndarray:
        """Map broadcastable coordinates to flat IDs, with -1 outside the grid.

        Bins include their lower edges unless exclude_edges is set. Upper
        edges are always excluded. Nonfinite points are outside the grid.
        """
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        valid = ((x >= self.x.lower_bound) & (x < self.x.upper_bound)
                 & (y >= self.y.lower_bound) & (y < self.y.upper_bound))
        ids = np.full(x.shape, -1, dtype=np.int32)
        i = np.searchsorted(self.x.bin_edges, x[valid], side="right") - 1
        j = np.searchsorted(self.y.bin_edges, y[valid], side="right") - 1
        flat = i * self.y.n_bins + j
        if exclude_edges:
            flat[(x[valid] == self.x.bin_edges[i]) | (y[valid] == self.y.bin_edges[j])] = -1
        ids[valid] = flat
        return ids

    def map_coord_to_bin_idx(self, coord: tuple[float, float]) -> tuple[int, int] | None:
        """Return a point's bin address, or None outside the grid."""
        index = self.map_coords_to_bin_ids(*coord).item()
        return self.bin_address(index) if index >= 0 else None
