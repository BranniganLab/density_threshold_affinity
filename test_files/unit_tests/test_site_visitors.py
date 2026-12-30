"""Optional molecular membership on individual and symmetric sites."""

import numpy as np
import pytest

from dta import DensityResult, SimulationData, SimulationRecord, Site, SiteOccupancy, SymmetricSite
from dta.bin_logic import BinAssignments, PolarBinGrid


@pytest.fixture
def system():
    """Two lipids share a resid. The last bead is excluded from the analysis."""
    east, north, west, outside = (1, 0, 0), (0, 1, 0), (-1, 0, 0), (4, 0, 0)
    xyz = np.array([
        [east, north, west, east],
        [west, outside, east, east],
        [east, west, north, east],
    ])
    data = SimulationData(
        record=SimulationRecord("rep1", "coordinate_export.json"),
        coordinates=xyz,
        atom_properties={"resname": np.array(["POPC", "POPC", "CHOL", "CL"]),
                         "name": np.array(["PO4", "C1A", "ROH", "GL0"]),
                         "resid": np.array([8, 8, 8, 7])},
        frame_indices=np.array([10, 15, 20]),
        box_lengths=np.full((3, 3), 12),
        user_fields={"user2": np.array([[1, 1, 1, 1], [1, 0, -1, 1], [1, 1, 1, 1]])},
    )
    grid = PolarBinGrid(0, 2, 1, 4)
    assignments = BinAssignments(grid, xyz, np.array([2, 1, 0]))
    site = Site("east", grid, 1)
    site.bin_coords = [(0, 0), (0, 1)]
    return data, assignments, site


def test_visit_and_reentry(system):
    """Use the frozen selection, original frames and one observation per lipid."""
    data, assigned, site = system
    occupancy = SiteOccupancy(site, DensityResult(data, assigned, None, 1))
    assert occupancy.visitor_pairs is occupancy.unique_visitors is None
    site.bin_coords = [(0, 2)]
    occupancy.identify_visitors(data, BinAssignments(site.grid, data.coordinates))
    np.testing.assert_array_equal(occupancy.visitor_pairs, [[10, 0], [20, 0], [20, 1]])
    assert not occupancy.visitor_pairs.flags.writeable
    assert occupancy.unique_visitors == (("POPC", 8), ("CHOL", 8))
    np.testing.assert_array_equal(occupancy.site_counts_over_time, [2, 0, 2])
    np.testing.assert_array_equal(occupancy.site_counts_histogram, [1, 0, 2])


def test_symmetric_visitors(system):
    """One lipid can visit two subunits simultaneously without pooling."""
    data, assigned, site = system
    occupancy = SiteOccupancy(SymmetricSite(2, site), DensityResult(data, assigned, None, 1))
    occupancy.identify_visitors(data, assigned)
    east, west = occupancy.occupancies
    np.testing.assert_array_equal(east.visitor_pairs, [[10, 0], [20, 0], [20, 1]])
    np.testing.assert_array_equal(west.visitor_pairs, [[10, 1], [15, 0], [20, 0]])
    assert occupancy.visitor_pairs[1] is west.visitor_pairs
    assert occupancy.unique_visitors == (east.unique_visitors, west.unique_visitors)


def test_inner_leaflet_and_empty_site(system):
    """Exclude other leaflets and distinguish empty results from unmeasured ones."""
    data, assigned, outer = system
    inner = Site("inner", outer.grid, 2)
    inner.bin_coords = outer.bin_coords
    result = DensityResult(data, assigned, None, 2)
    occupancy = SiteOccupancy(SymmetricSite(2, inner), result)
    occupancy.identify_visitors(data, assigned)
    np.testing.assert_array_equal(occupancy.visitor_pairs[0], [[15, 1]])
    assert occupancy.visitor_pairs[1].shape == (0, 2)
    assert occupancy.unique_visitors == ((("CHOL", 8),), ())


def test_incompatible_inputs(system):
    """A count array alone cannot establish identity or reconstruct membership."""
    data, assigned, site = system
    result = DensityResult(data, assigned, None, 1)
    with pytest.raises(ValueError, match="coordinate-based"):
        SiteOccupancy(site, result.counts).identify_visitors(data, assigned)
    occupancy = SiteOccupancy(site, result)
    with pytest.raises(ValueError, match="cover"):
        occupancy.identify_visitors(data, BinAssignments(site.grid, data.coordinates, np.array([0])))
    with pytest.raises(ValueError, match="grid"):
        occupancy.identify_visitors(data, BinAssignments(PolarBinGrid(0, 3, 1, 4), data.coordinates))
    occupancy.identify_visitors(data, assigned)
    previous = occupancy.visitor_pairs
    data.user_fields["user2"][2, 0] = -1
    with pytest.raises(ValueError, match="frame 20"):
        occupancy.identify_visitors(data, assigned)
    assert occupancy.visitor_pairs is previous


def test_whole_molecule_from_headgroup(system):
    """Use original VMD frame numbers and gather even unassigned tail beads."""
    data, _, site = system
    assigned = BinAssignments(site.grid, data.coordinates, np.array([2, 0]))
    occupancy = SiteOccupancy(site, DensityResult(data, assigned, None, 1))
    with pytest.raises(RuntimeError, match="identify_visitors"):
        occupancy.get_visitor_coordinates(data)
    occupancy.identify_visitors(data, assigned)
    poses = occupancy.get_visitor_coordinates(data)
    assert set(poses) == {"POPC", "CHOL"}
    popc = poses["POPC"]
    assert popc.bead_names == ("PO4", "C1A")
    np.testing.assert_array_equal(popc.visitor_pairs, [[10, 0], [20, 0]])
    np.testing.assert_array_equal(popc.coordinates, data.coordinates[[0, 2], :2])
    np.testing.assert_array_equal(popc.aligned_coordinates(), popc.coordinates)
    assert not np.shares_memory(popc.coordinates, data.coordinates)
    np.testing.assert_array_equal(poses["CHOL"].coordinates, data.coordinates[2:, 2:3])

    tails = occupancy.get_visitor_coordinates(data, data.atom_properties["name"] == "C1A")
    assert set(tails) == {"POPC"}
    np.testing.assert_array_equal(tails["POPC"].coordinates, popc.coordinates[:, 1:])
    np.testing.assert_array_equal(tails["POPC"].visitor_pairs, popc.visitor_pairs)
    with pytest.raises(ValueError, match="boolean"):
        occupancy.get_visitor_coordinates(data, np.ones(3, dtype=bool))


def test_symmetric_pose_metadata(system):
    """Keep both copies of a pose that belongs to two different sites."""
    data, assigned, site = system
    occupancy = SiteOccupancy(SymmetricSite(2, site), DensityResult(data, assigned, None, 1))
    occupancy.identify_visitors(data, assigned)
    popc = occupancy.get_visitor_coordinates(data)["POPC"]
    np.testing.assert_array_equal(popc.visitor_pairs, [[10, 0], [20, 0], [15, 0], [20, 0]])
    np.testing.assert_array_equal(popc.subunit_indices, [0, 0, 1, 1])
    np.testing.assert_array_equal(popc.coordinates[1], popc.coordinates[3])
    aligned = popc.aligned_coordinates()
    np.testing.assert_allclose(aligned[1], -aligned[3], atol=1e-12)
    np.testing.assert_array_equal(popc.coordinates[1], popc.coordinates[3])
    with pytest.raises(ValueError, match="reference"):
        popc.aligned_coordinates(reference=2)


def test_fivefold_alignment():
    """Undo the actual bin rotations and preserve z and within-site offsets."""
    angles = np.arange(5) * 2 * np.pi / 5
    xyz = np.array([[[np.cos(a + t) * r, np.sin(a + t) * r, z]
                     for a in angles for t, r, z in [(0.1, 1, 4), (0.2, 1.4, -3)]]])
    data = SimulationData(
        record=SimulationRecord("pentamer", "pentamer.json"),
        coordinates=xyz.copy(),
        atom_properties={"resname": np.repeat("PC", 10), "resid": np.tile(np.arange(5), 2),
                         "name": np.repeat(["PO4", "GL1"], 5)},
        frame_indices=np.array([42]), box_lengths=np.full((1, 3), 12),
        user_fields={"user2": np.ones((1, 10))},
    )
    # Store heads before tails to exercise noncontiguous molecule rows.
    data.coordinates = xyz[:, [0, 2, 4, 6, 8, 1, 3, 5, 7, 9]]
    grid = PolarBinGrid(0, 2, 1, 10)
    site = Site("A", grid, 1)
    site.bin_coords = [(0, 0)]
    assigned = BinAssignments(grid, data.coordinates)
    density = DensityResult(data, assigned, data.atom_properties["name"] == "PO4", 1)
    occupancy = SiteOccupancy(SymmetricSite(5, site), density)
    occupancy.identify_visitors(data, assigned)
    poses = occupancy.get_visitor_coordinates(data)["PC"]
    np.testing.assert_array_equal(poses.coordinates, xyz.reshape(5, 2, 3))
    for ref in (0, 3):
        aligned = poses.aligned_coordinates(reference=ref)
        expected = np.repeat(poses.coordinates[ref:ref + 1], 5, axis=0)
        np.testing.assert_allclose(aligned, expected, atol=1e-14)
    np.testing.assert_array_equal(poses.coordinates, xyz.reshape(5, 2, 3))
    data.atom_properties["name"][1] = "X"
    with pytest.raises(ValueError, match="bead names"):
        occupancy.get_visitor_coordinates(data)


def test_empty_poses(system):
    """Sites without visits have no species groups."""
    data, assigned, site = system
    site.bin_coords = [(0, 3)]
    occupancy = SiteOccupancy(site, DensityResult(data, assigned, None, 1))
    occupancy.identify_visitors(data, assigned)
    assert occupancy.get_visitor_coordinates(data) == {}
