"""Check polar assignment and reductions against individual bead observations."""

import numpy as np
import pytest

from dta.bin_logic import BinAddress, BinAssignments, PolarBinGrid
from dta.density import calculate_density
from dta.Site import Site, SiteOccupancy


@pytest.fixture
def assigned():
    """Include a crossing, a repeated visit, and an atom outside the grid."""
    xyz = np.array([
        [[1, 0, 1], [1, 0, 2], [0, 1, 3], [0, 0, 4]],
        [[0, 1, 5], [1, 0, 6], [0, 2, 7], [3, 0, 8]],
    ], dtype=np.float32)
    return BinAssignments(PolarBinGrid(1, 3, 2, 4), xyz), xyz


def test_flat_ids():
    """Use row-major IDs and reject invalid addresses, including the sentinel."""
    grid = PolarBinGrid(0, 5, 5, 72)
    for i in range(grid.n_bins):
        assert grid.bin_address(i) == divmod(i, 72)
        assert grid.bin_id(grid.bin_address(i)) == i
    for bad in (-1, grid.n_bins):
        with pytest.raises(ValueError):
            grid.bin_address(bad)
    with pytest.raises(ValueError):
        grid.bin_id(BinAddress(0, 72))


def test_grid_edges():
    """Every exact edge belongs to the higher bin, including at decimal widths."""
    grid = PolarBinGrid(0.1, 1.1, 10, 72)
    ids = grid.map_coords_to_bin_ids(grid.r.bin_edges[:-1, None], grid.theta.bin_edges[:-1])
    np.testing.assert_array_equal(ids, np.arange(grid.n_bins).reshape(10, 72))
    for r, angle, expected in [
        (0.099, 0, -1), (1.1, 0, -1), (0.1, -0.01, 71), (0.1, 2*np.pi, 0),
        (0.1, -2*np.pi, 0), (0.1, np.inf, -1), (np.nan, 0, -1),
    ]:
        assert grid.map_coords_to_bin_ids(r, angle) == expected
        address = grid.map_coord_to_bin_idx((r, angle))
        assert address == (None if expected < 0 else grid.bin_address(expected))


def test_site_and_density(assigned):
    """Feed the same counts to the existing density and occupancy APIs."""
    a, _ = assigned
    np.testing.assert_array_equal(a.bin_ids, [[0, 0, 1, -1], [1, 0, 5, -1]])
    counts = a.calculate_binned_counts()
    np.testing.assert_array_equal(counts, [
        [[2, 1, 0, 0], [0, 0, 0, 0]], [[1, 1, 0, 0], [0, 1, 0, 0]],
    ])
    site = Site("test", a.grid, 1)
    site.bin_coords = {BinAddress(0, 0), BinAddress(0, 1)}
    occupancy = SiteOccupancy(site, counts)
    np.testing.assert_array_equal(occupancy.site_counts_histogram, [0, 0, 1, 1])
    density = calculate_density(counts.mean(axis=0), a.grid)
    np.testing.assert_allclose(density * a.grid.bin_areas, counts.mean(axis=0))


@pytest.mark.parametrize("dtype", [np.float32, np.longdouble])
def test_mean_height(assigned, dtype):
    """Weight every observation equally and distinguish empty bins from zero."""
    a, xyz = assigned
    means = a.calculate_binned_mean(xyz[:, :, 2].astype(dtype))
    np.testing.assert_allclose(means, [[3, 4, np.nan, np.nan], [np.nan, 7, np.nan, np.nan]])
    assert a.calculate_binned_mean([0, 0, 0, 0])[0, 0] == 0
    assert np.isnan(a.calculate_binned_mean(xyz[:, :, 2], np.zeros(4, bool))).all()


def test_selections_and_visitors(assigned):
    """Deduplicate multiple beads, repeat visits and crossings within a site."""
    a, xyz = assigned
    lipid = np.array([9, 9, 10**12, 12])
    site = {BinAddress(0, 0), BinAddress(0, 1)}
    np.testing.assert_array_equal(a.count_unique_molecules(lipid), [[1, 2, 0, 0], [0, 1, 0, 0]])
    assert a.count_unique_molecules(lipid, bins=site) == 2
    assert a.count_unique_molecules(lipid, bins=[]) == 0
    static = np.array([True, False, False, True])
    assert a.count_unique_molecules(lipid, static, bins=site) == 1
    np.testing.assert_array_equal(a.calculate_binned_counts(static).sum(axis=(1, 2)), [1, 1])
    dynamic = np.array([[True, False, False, True], [False, True, True, True]])
    counts = a.calculate_binned_counts(dynamic)
    np.testing.assert_array_equal(counts.sum(axis=(1, 2)), [1, 2])
    assert a.calculate_binned_mean(xyz[:, :, 2], dynamic)[0, 0] == 3.5
    assert a.count_unique_molecules(lipid, dynamic, bins=site) == 1


def test_subset(assigned):
    """Keep source rows in requested order and reassign from the same input."""
    a, xyz = assigned
    indices = np.array([2, 0])
    subset = BinAssignments(a.grid, xyz, indices)
    np.testing.assert_array_equal(subset.bin_ids, a.bin_ids[:, indices])
    assert subset.calculate_binned_mean(xyz[:, indices, 2])[0, 1] == 4
    indices[0] = 1
    np.testing.assert_array_equal(subset.atom_indices, [2, 0])
    assert not subset.bin_ids.flags.writeable
    assert not subset.atom_indices.flags.writeable
    refined = BinAssignments(PolarBinGrid(1, 3, 4, 8), xyz, subset.atom_indices)
    np.testing.assert_array_equal(refined.bin_ids, [[2, 0], [18, 2]])


def test_bad_inputs(assigned):
    """Reject ambiguous source identities and misaligned reductions."""
    a, xyz = assigned
    for indices in ([0, 0], [-1], [4], [1.0], [True]):
        with pytest.raises(ValueError):
            BinAssignments(a.grid, xyz, indices)
    with pytest.raises(ValueError):
        BinAssignments(a.grid, xyz[0])
    for selection in (np.ones(4), np.ones(3, bool), np.ones((1, 4), bool)):
        with pytest.raises(ValueError):
            a.calculate_binned_counts(selection)
    with pytest.raises(ValueError):
        a.calculate_binned_mean(xyz)
    with pytest.raises(ValueError):
        a.count_unique_molecules([0.1, 1, 2, 3])


def test_visitors_across_blocks():
    """A molecule present on both sides of a reduction block counts once."""
    grid = PolarBinGrid(0, 2, 1, 4)
    xyz = np.broadcast_to([1., 0., 0.], (101, 10_000, 3))
    assigned = BinAssignments(grid, xyz)
    lipids = np.arange(10_000) // 2
    np.testing.assert_array_equal(assigned.count_unique_molecules(lipids), [[5000, 0, 0, 0]])
    assert assigned.count_unique_molecules(lipids, bins=[BinAddress(0, 0)]) == 5000
    empty = np.zeros(10_000, dtype=bool)
    assert not assigned.count_unique_molecules(lipids, empty).any()
    assert assigned.count_unique_molecules(lipids, empty, bins=[]) == 0
