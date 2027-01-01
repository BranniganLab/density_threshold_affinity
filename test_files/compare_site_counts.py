"""Compare the ELIC regression trajectory before and after coordinate export."""

import os
from pathlib import Path

import numpy as np
import pytest

from dta import LeafletAssignments, load_simulation, read_coordinate_export
from dta.Site import Site, SiteOccupancy
from dta.SymmetricSite import SymmetricSite
from dta.bin_logic import BinAssignments
from dta.density import DensityResult, parse_tcl_dat_file


@pytest.fixture(scope="module")
def exported_trajectory():
    """Read the exported CDL1 coordinates and locate the leaflet channel by name."""
    root = Path(os.environ["DTA_TEST_BUNDLE"])
    record = read_coordinate_export(root / "coordinate_export.json")
    data = load_simulation(record)
    np.testing.assert_array_equal(data.frame_indices, np.arange(11))
    assert np.all(data.atom_properties["resname"] == "CDL1")
    return data


def test_cardiolipin_identity(exported_trajectory):
    """Group the 27 beads of each ELIC cardiolipin despite split VMD residues."""
    data = exported_trajectory
    assert len(data.molecule_keys) == 95
    np.testing.assert_array_equal(np.bincount(data.molecule_indices), np.full(95, 27))
    assert data.molecule_keys[0] == ("CDL1", 1221)
    assert data.molecule_keys[-1] == ("CDL1", 2227)


@pytest.mark.parametrize("suffix, leaflet_id, sign", [("upp", 1, 1), ("low", 2, -1)])
def test_site_counts(exported_trajectory, suffix, leaflet_id, sign):
    """Require exact agreement for every frame, symmetric site and grid bin."""
    data = exported_trajectory
    user2 = data.user_fields["user2"]
    output = Path(__file__).parent / "MD_files" / "rep1" / "test_vals"
    path = output / f"regr_test.{suffix}.dat"
    reference = DensityResult.from_dat_file(path)
    original, grid, info = parse_tcl_dat_file(path, bulk=False)
    # Tcl counts the whole leaflet at end_frame, even with Rmax filtering enabled.
    assert np.count_nonzero(user2[-1] == sign) == info.NB

    # Recompute bins from XYZ. Only leaflet membership comes from VMD.
    assignments = BinAssignments(grid, data.coordinates)
    result = DensityResult(data, assignments, None, leaflet_id)
    calculated = result.counts
    assert round(result.expected_density, 5) == reference.expected_density
    np.testing.assert_allclose(result.density, reference.density)
    # Tcl writes the expected density to five decimal places.
    np.testing.assert_allclose(result.enrichment, reference.enrichment,
                               rtol=0.000005 / result.expected_density)

    # Use the M1-M4 bins from python_regr_test.py at each of the five subunits.
    base = Site("M1-M4", grid, leaflet_id)
    base.bin_coords = [(5, t) for t in range(13, 24)] + [(6, t) for t in range(18, 24)]
    rotations = SymmetricSite(symmetry=5, base_site=base)
    measured = SiteOccupancy(rotations, result)
    measured.identify_visitors(data, assignments)
    resids = data.atom_properties["resid"]
    for site, occupancy in zip(rotations, measured.occupancies, strict=True):
        r, theta = zip(*site.bin_coords)
        expected = original[:, r, theta].sum(axis=1)
        actual = occupancy.site_counts_over_time
        np.testing.assert_array_equal(actual, expected, err_msg=f"{suffix} {site.name}")

        # All exported molecules are CDL1. Compare directly to their original
        # resid values without using the compact molecular IDs for grouping.
        bins = [grid.bin_id(address) for address in site.bin_coords]
        inside = np.isin(assignments.bin_ids, bins) & (user2 == sign)
        expected_visits = [
            (frame, resid)
            for frame, mask in zip(data.frame_indices, inside, strict=True)
            for resid in np.unique(resids[mask])
        ]
        actual_visits = [(frame, data.molecule_keys[index][1])
                         for frame, index in occupancy.visitor_pairs]
        assert sorted(actual_visits) == sorted(expected_visits)
        assert set(occupancy.unique_visitors) == {("CDL1", resid) for _, resid in expected_visits}

    groups = measured.get_visitor_coordinates(data)
    if any(len(pairs) for pairs in measured.visitor_pairs):
        poses = groups["CDL1"]
        assert poses.coordinates.shape == (len(poses.visitor_pairs), 27, 3)
        np.testing.assert_array_equal(poses.visitor_pairs, np.concatenate(measured.visitor_pairs))
        aligned = poses.aligned_coordinates()
        for row, ((frame, molecule), subunit) in enumerate(
                zip(poses.visitor_pairs, poses.subunit_indices, strict=True)):
            # This regression export contains every frame starting at VMD frame 0.
            resid = data.molecule_keys[molecule][1]
            raw = data.coordinates[frame, resids == resid]
            np.testing.assert_array_equal(poses.coordinates[row], raw)
            phase = np.exp(-2j * np.pi * subunit / rotations.symmetry)
            expected_xy = (raw[:, 0] + 1j * raw[:, 1]) * phase
            np.testing.assert_allclose(aligned[row, :, :2],
                                       np.column_stack((expected_xy.real, expected_xy.imag)), atol=1e-5)
            np.testing.assert_array_equal(aligned[row, :, 2], raw[:, 2])
    else:
        assert groups == {}

    np.testing.assert_array_equal(calculated, original, err_msg=f"{suffix} bin counts")


def test_python_leaflet_sorters():
    """Compare all four rules to VMD, then reproduce both maps without user fields."""
    root = Path(os.environ["DTA_TEST_BUNDLE"] + "-leaflets")
    data = load_simulation(read_coordinate_export(root / "coordinate_export.json"))
    target = data.atom_properties["resname"] == "CDL1"
    names = data.atom_properties["name"]
    reference = data.user_fields
    data.user_fields = {}
    local = LeafletAssignments.from_local_midplane(data, target, radius=200)
    cases = [
        ("user", LeafletAssignments.from_head_tail_heights(
            data, target, head=names == "GL0", tail=names == "GL11"
        )),
        ("user3", LeafletAssignments.from_head_tail_heights(data, target)),
        ("user4", LeafletAssignments.from_reference_height(data, target, reference=names == "PO4")),
        ("user2", local),
    ]
    for field, sorted_lipids in cases:
        cols = np.searchsorted(sorted_lipids.molecule_indices, data.molecule_indices[target])
        np.testing.assert_array_equal(sorted_lipids.labels[:, cols], reference[field][:, target], err_msg=field)

    output = Path(__file__).parent / "MD_files" / "rep1" / "test_vals"
    for suffix, leaflet_id in [("upp", 1), ("low", 2)]:
        expected = DensityResult.from_dat_file(output / f"regr_test.{suffix}.dat")
        assigned = BinAssignments(expected.grid, data.coordinates, np.flatnonzero(target))
        actual = DensityResult(data, assigned, target, leaflet_id, leaflets=local)
        np.testing.assert_array_equal(actual.counts, expected.counts)
        assert round(actual.expected_density, 5) == expected.expected_density
