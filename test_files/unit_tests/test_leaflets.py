"""Per-molecule sorting, local periodic neighborhoods and downstream analysis."""

import numpy as np
import pytest

from dta import DensityResult, LeafletAssignments, SimulationData, SimulationRecord, Site, SiteOccupancy
from dta.bin_logic import BinAssignments, PolarBinGrid


@pytest.fixture
def data():
    """Interleaved lipid species with the same resid, plus a reference molecule."""
    xyz = np.ones((2, 7, 3))
    xyz[:, :, 2] = [[-4, 3, 2, -1, 0, 0, 1], [4, -3, -2, 1, 0, 0, -1]]
    return SimulationData(
        record=SimulationRecord("mixed", "mixed.json"),
        coordinates=xyz,
        atom_properties={
            "resname": np.array(["POPC", "DOPA", "POPC", "DOPA", "POPC", "DOPA", "REF"]),
            "resid": np.ones(7, dtype=int),
            "name": np.array(["NC3", "PO4", "PO4", "GL1", "C4A", "C4A", "BB"]),
            "mass": np.array([1., 1., 1., 4., 1., 1., 1.]),
        },
        frame_indices=np.array([7, 12]),
        box_lengths=np.full((2, 3), 20.),
        user_fields={},
    )


def test_head_tail_heights(data):
    """Automatic sorting uses the first PA bead and the second POPC bead."""
    names = data.atom_properties["name"]
    selected = names == "C4A"
    auto = LeafletAssignments.from_head_tail_heights(data, selected)
    np.testing.assert_array_equal(auto.labels, [[1, 1], [-1, -1]])
    np.testing.assert_array_equal(auto.molecule_indices, [0, 1])
    assert auto.labels.dtype == np.int8 and not auto.labels.flags.writeable
    custom = LeafletAssignments.from_head_tail_heights(
        data, selected, head=np.isin(names, ["NC3", "PO4", "GL1"]), tail=selected
    )
    np.testing.assert_array_equal(custom.labels, [[-1, 1], [1, -1]])
    with pytest.raises(ValueError, match="both head and tail"):
        LeafletAssignments.from_head_tail_heights(data, selected, head=names == "PO4")
    with pytest.raises(ValueError, match="both head and tail"):
        LeafletAssignments.from_head_tail_heights(data, selected, head=names == "NC3", tail=selected)


def test_mass_weighted_height(data):
    """Use only selected target beads and recompute the reference each frame."""
    names = data.atom_properties["name"]
    pa = data.atom_properties["resname"] == "DOPA"
    height = LeafletAssignments.from_reference_height(data, pa)
    np.testing.assert_array_equal(height.labels[:, 0], [-1, 1])
    tip = pa & (names == "PO4")
    ref = names == "BB"
    data.coordinates[:, 6, 2] = [4, -3]
    relative = LeafletAssignments.from_reference_height(data, tip, reference=ref)
    np.testing.assert_array_equal(relative.labels[:, 0], [-1, 1])
    data.atom_properties["mass"][pa] = 0
    with pytest.raises(ValueError, match="mass"):
        LeafletAssignments.from_reference_height(data, pa)


def test_equal_height_is_outer(data):
    """Normalizing DOPA's 1:4:1 masses first rounds its height below 1."""
    data.coordinates[:, :, 2] = 1.
    target = data.atom_properties["resname"] == "DOPA"
    ref = data.atom_properties["name"] == "BB"
    global_plane = LeafletAssignments.from_reference_height(data, target, reference=ref)
    local_plane = LeafletAssignments.from_local_midplane(data, target, reference=ref, radius=2)
    np.testing.assert_array_equal(global_plane.labels, [[1], [1]])
    np.testing.assert_array_equal(local_plane.labels, [[1], [1]])


def test_local_midplane(data):
    """Periodic xy includes distant z heights. Three-dimensional distance excludes them."""
    xyz = data.coordinates
    xyz[:, 0] = [0.25, 0, 0]
    xyz[:, 1] = [19.75, 0, -1]
    xyz[:, 2] = [0.5, 0, 5]
    target = data.atom_properties["name"] == "NC3"
    ref = data.atom_properties["name"] == "PO4"
    sort = LeafletAssignments.from_local_midplane
    for geometry, radius, expected in [("3d", 2, 1), ("xy", 2, -1), ("3d", 6, -1)]:
        result = sort(data, target, radius=radius, reference=ref, geometry=geometry)
        np.testing.assert_array_equal(result.labels[:, 0], [expected, expected])
    with pytest.raises(ValueError, match="frame 7"):
        sort(data, target, radius=0.1, reference=ref)
    for bad in [0, -1, np.inf, np.nan]:
        with pytest.raises(ValueError, match="radius"):
            sort(data, target, radius=bad)


def test_local_reference_union(data):
    """A reference near two target beads contributes to the midplane once."""
    data.coordinates[:, :4] = [[0, 0, 0], [1, 0, 1], [2, 0, 0], [3, 0, -1.5]]
    data.atom_properties["mass"][:] = 1
    target = np.isin(np.arange(7), [0, 2])
    reference = np.isin(np.arange(7), [1, 3])
    result = LeafletAssignments.from_local_midplane(data, target, radius=2, reference=reference)
    np.testing.assert_array_equal(result.labels[:, 0], [1, 1])


def test_density_and_visitors_without_user2(data):
    """Use a headgroup to sort a molecule and count a different bead."""
    names = data.atom_properties["name"]
    grid = PolarBinGrid(0, 3, 1, 4)
    assigned = BinAssignments(grid, data.coordinates, np.array([5, 4, 0]))
    pa = data.atom_properties["resname"] == "DOPA"
    sorted_pa = LeafletAssignments.from_reference_height(data, pa & (names == "PO4"))
    result = DensityResult(data, assigned, pa & (names == "C4A"), 2, leaflets=sorted_pa)
    assert result.expected_density == 1 / 400
    np.testing.assert_array_equal(result.counts.sum(axis=(1, 2)), [0, 1])
    site = Site("inner", grid, 2)
    site.bin_coords = [(0, 0)]
    occupancy = SiteOccupancy(site, result)
    occupancy.identify_visitors(data, assigned)
    assert occupancy.unique_visitors == (("DOPA", 1),)
    np.testing.assert_array_equal(occupancy.visitor_pairs, [[12, 1]])
    assert data.user_fields == {}
    with pytest.raises(ValueError, match="cover"):
        DensityResult(data, assigned, None, 1, leaflets=sorted_pa)
    data.frame_indices[1] += 1
    with pytest.raises(ValueError, match="frames"):
        DensityResult(data, assigned, pa & (names == "C4A"), 2, leaflets=sorted_pa)
