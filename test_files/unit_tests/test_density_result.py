"""Density maps from assigned coordinates and Tcl output."""

import numpy as np
import pytest

from dta import DensityResult, SimulationData, SimulationRecord
from dta.bin_logic import BinAssignments, PolarBinGrid
from dta.density import aggregate_density_maps


@pytest.fixture
def trajectory():
    """Two beads exchange leaflets, and one leaves the grid."""
    data = SimulationData(
        record=SimulationRecord("rep1", "coordinate_export.json"),
        coordinates=np.array([[[1, 1, 0], [0, 0, 0], [1, -1, 0]],
                              [[3, 0, 0], [0, 0, 0], [1, -1, 0]]]),
        atom_properties={},
        frame_indices=np.arange(2),
        box_lengths=np.full((2, 3), 10),
        user_fields={"user2": np.array([[1, 0, -1], [-1, 0, 1]])},
    )
    grid = PolarBinGrid(0, 2, 1, 2)
    return data, BinAssignments(grid, data.coordinates, np.array([2, 0]))


def test_constructors_agree(trajectory, tmp_path):
    """Both routes preserve individual frames and use the same normalization."""
    data, assignments = trajectory
    result = DensityResult(data, assignments, None, 1)
    assert result.record is data.record
    assert result.leaflet_id == 1
    np.testing.assert_array_equal(result.selection, [True, False, True])
    path = tmp_path / "test.upp.dat"
    path.write_text("NL: 1, NB: 1, Area: 100, Density: 0.01, Step: 2\n"
                    "0 2 180 1 0\n0 2 180 0 1\n", encoding="utf-8")
    loaded = DensityResult.from_dat_file(path)
    assert loaded.record is loaded.selection is loaded.leaflet_id is None
    assert loaded.grid == result.grid
    for source in (loaded, result):
        np.testing.assert_array_equal(source.counts, [[[1, 0]], [[0, 1]]])
        np.testing.assert_allclose(source.mean_counts, [[0.5, 0.5]])
        np.testing.assert_allclose(source.density, [[0.25 / np.pi] * 2])
        assert source.expected_density == 0.01
        np.testing.assert_allclose(source.enrichment, [[25 / np.pi] * 2])


def test_subset_and_empty_leaflet(trajectory):
    """A mask refers to exported rows even when assignment columns are reordered."""
    data, assignments = trajectory
    mask = np.array([False, False, True])
    result = DensityResult(data, assignments, mask, 2)
    mask[:] = False
    assert result.selection[2]
    np.testing.assert_array_equal(result.counts, [[[0, 1]], [[0, 0]]])
    assert result.expected_density == 0
    with pytest.raises(ValueError, match="zero expected density"):
        _ = result.enrichment
    inner = DensityResult(data, assignments, None, 2)
    assert inner.expected_density == 0.01
    np.testing.assert_array_equal(inner.counts, result.counts)


def test_rounded_tcl_density(tmp_path):
    """Preserve counts and explain header precision when enrichment is requested."""
    path = tmp_path / "rare.upp.dat"
    path.write_text("NL: 1, NB: 1, Area: 250000, Density: 0.00000/A^2, Step: 2\n"
                    "0 2 180 1 0\n", encoding="utf-8")
    result = DensityResult.from_dat_file(path)
    assert result.density[0, 0] > 0
    with pytest.raises(ValueError, match="five decimal places.*rounded to zero"):
        _ = result.enrichment


def test_incomplete_assignments(trajectory):
    """Do not normalize by beads absent from the assignment set."""
    data, assignments = trajectory
    data.user_fields["user2"][:, 1] = 1
    with pytest.raises(ValueError, match="cover"):
        DensityResult(data, assignments, np.ones(3, dtype=bool), 1)


@pytest.mark.parametrize("value", ["-1", "nan", "inf"])
def test_invalid_counts(tmp_path, value):
    """Reject malformed count maps even for a single radial ring and frame."""
    path = tmp_path / "bad.dat"
    path.write_text("NL: 1, NB: 1, Area: 100, Density: 0.01, Step: 2\n"
                    f"0 2 180 0 {value}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Counts"):
        DensityResult.from_dat_file(path)


def test_equal_replica_weight(trajectory, tmp_path):
    """Average two frames and one frame equally after per-replica normalization."""
    data, assignments = trajectory
    first = DensityResult(data, assignments, None, 1)
    path = tmp_path / "second.upp.dat"
    path.write_text("NL: 2, NB: 2, Area: 100, Density: 0.02, Step: 2\n"
                    "0 2 180 2 0\n", encoding="utf-8")
    second = DensityResult.from_dat_file(path)
    density, grid = aggregate_density_maps(results=[first, second], quantity="density")
    enrichment, _ = aggregate_density_maps([first, second])
    assert grid == assignments.grid
    np.testing.assert_allclose(density, [[1.25, 0.25]] / grid.bin_areas)
    np.testing.assert_allclose(enrichment, [[75, 25]] / grid.bin_areas)
    legacy, _ = aggregate_density_maps(file_paths=[path])
    np.testing.assert_allclose(legacy, second.enrichment)


def test_aggregation_requires_same_geometry(trajectory):
    """Equal array shapes cannot establish equal radial boundaries."""
    data, assignments = trajectory
    other = BinAssignments(PolarBinGrid(0, 4, 1, 2), data.coordinates, assignments.atom_indices)
    with pytest.raises(ValueError, match="same polar grid"):
        aggregate_density_maps([DensityResult(data, bins, None, 1) for bins in (assignments, other)])


def test_invalid_aggregation_inputs():
    """Reject empty, ambiguous and malformed inputs."""
    with pytest.raises(ValueError, match="At least one"):
        aggregate_density_maps([])
    with pytest.raises(TypeError, match="either"):
        aggregate_density_maps([], file_paths=[])
    with pytest.raises(TypeError, match="sequence"):
        aggregate_density_maps("rep1.dat")
    with pytest.raises(TypeError, match="Each replica"):
        aggregate_density_maps([None])
    with pytest.raises(ValueError, match="quantity"):
        aggregate_density_maps([], quantity="counts")
