"""Cartesian patch geometry, frame-resolved bulk counts and site references."""

import numpy as np
import pytest

from dta import BulkOccupancy, LeafletAssignments, SimulationData, SimulationRecord, Site, SiteOccupancy
from dta.bin_logic import CartesianBinGrid, PolarBinGrid


def test_rectangular_grid():
    """Rectangles have independent widths and y varies fastest within each column."""
    grid = CartesianBinGrid(-1, 3, 4, 7, 2, 3)
    assert grid == CartesianBinGrid(-1, 3, 4, 7, 2, 3)
    np.testing.assert_array_equal(grid.bin_areas, np.full((2, 3), 2.))
    assert grid.calc_bin_area((1, 0)) == 2
    for index in range(grid.n_bins):
        assert grid.bin_id(grid.bin_address(index)) == index
    assert grid.map_coord_to_bin_idx((1, 5)) == (1, 1)
    assert grid.map_coord_to_bin_idx((1, 7)) is None
    ids = grid.map_coords_to_bin_ids([[-1], [1], [3], [np.nan]], [4, 5.5, 6.5])
    np.testing.assert_array_equal(ids, [[0, 1, 2], [3, 4, 5], [-1]*3, [-1]*3])
    with pytest.raises(ValueError):
        grid.bin_address(-1)
    with pytest.raises(ValueError):
        grid.bin_id((2, 0))


@pytest.mark.parametrize("args", [(0, 0, 0, 1, 1, 1), (0, 1, 0, np.inf, 1, 1), (0, 1, 0, 1, 1, 0)])
def test_invalid_grid(args):
    """Reject degenerate bounds and empty dimensions."""
    with pytest.raises(ValueError):
        CartesianBinGrid(*args)


@pytest.fixture
def data():
    """Two PO4 markers set unequal bounds. A selected bead lies on a shared edge."""
    xyz = np.array([[0, 10, 0], [8, 16, 0], [3, 13, 1], [3, 13, 1],
                    [5, 13, -1], [4, 13, 1], [7, 13, -1]], dtype=float)
    frames = np.stack([xyz, xyz, xyz])
    frames[2, 2, 0] = 5
    frames[2, 3, 2] = -1
    return SimulationData(
        record=SimulationRecord("bulk", "bulk.json"),
        coordinates=frames,
        atom_properties={"name": np.array(["PO4"]*2 + ["C1"]*5),
                         "resname": np.array(["PC"]*7), "resid": np.arange(7),
                         "mass": np.ones(7)},
        frame_indices=np.array([10, 12, 14]),
        box_lengths=np.full((3, 3), 30.),
        user_fields={},
    )


def test_bulk_patches(data, tmp_path):
    """Exclude edge and outside beads. Pool both leaflets and preserve empty patches."""
    grid = BulkOccupancy.grid_for_area(data, 4)
    assert grid == CartesianBinGrid(2, 6, 12, 14, 2, 1)
    selected = data.atom_properties["name"] == "C1"
    labels = LeafletAssignments.from_reference_height(data, selected)
    bulk = BulkOccupancy(data, grid, selected, leaflets=labels, stride=2)
    np.testing.assert_array_equal(bulk.frame_indices, [10, 14])
    np.testing.assert_array_equal(bulk.counts, [[[2, 0], [0, 1]], [[0, 1], [1, 1]]])
    np.testing.assert_array_equal(bulk.counts_histogram, [3, 4, 1])
    assert bulk.n_peak == 1

    path = tmp_path / "sampled.out"
    bulk.to_dat_file(path)
    assert path.read_text(encoding="utf-8") == "2 0\n0 1\n0 1\n1 1\n"
    restored = BulkOccupancy.from_dat_file(path)
    np.testing.assert_array_equal(restored.counts_histogram, bulk.counts_histogram)
    assert not bulk.counts.flags.writeable
    assert not bulk.counts_histogram.flags.writeable

    # An unsampled frame can lack user2 assignments.
    data.user_fields["user2"] = np.sign(data.coordinates[:, :, 2])
    data.user_fields["user2"][1] = 0
    legacy = BulkOccupancy(data, grid, selected, stride=2)
    np.testing.assert_array_equal(legacy.counts, bulk.counts)
    with pytest.raises(ValueError, match="frame 12"):
        BulkOccupancy(data, grid, selected)

    # A histogram is already aggregated. Never histogram its frequencies again.
    site = Site("test", PolarBinGrid(0, 1, 1, 1), 1)
    site.bin_coords = [(0, 0)]
    measured = SiteOccupancy(site, np.array([0, 1, 2, 2])[:, None, None], temperature=310)
    measured.update_bulk_counts_histogram(bulk.counts.ravel())
    expected = measured.dG
    measured.update_bulk_counts_histogram(bulk)
    assert measured.bulk_counts_histogram is bulk.counts_histogram
    assert measured.n_peak == bulk.n_peak
    assert measured.dG == expected


def test_bulk_inputs(data):
    """Reject unusable patches, absent selections and invalid sampling intervals."""
    with pytest.raises(ValueError, match="extent"):
        BulkOccupancy.grid_for_area(data, 100)
    grid = BulkOccupancy.grid_for_area(data, 4)
    with pytest.raises(ValueError, match="stride"):
        BulkOccupancy(data, grid, np.ones(7, bool), stride=0)
    with pytest.raises(ValueError, match="selected"):
        BulkOccupancy(data, grid, np.zeros(7, bool))


def test_bulk_file(tmp_path):
    """Load Tcl samples without guessing frame identities or truncating fractions."""
    path = tmp_path / "counts.out"
    path.write_text("0 1 2\n2 0 0\n", encoding="utf-8")
    bulk = BulkOccupancy.from_dat_file(path)
    np.testing.assert_array_equal(bulk.counts_histogram, [3, 1, 2])
    assert bulk.grid is None and bulk.frame_indices is None
    copy = tmp_path / "copy.dat"
    bulk.to_dat_file(copy)
    assert copy.read_bytes() == path.read_bytes()
    path.write_text("0 1.5", encoding="utf-8")
    with pytest.raises(ValueError, match="integer"):
        BulkOccupancy.from_dat_file(path)
