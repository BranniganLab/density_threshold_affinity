"""Compare the ELIC regression trajectory before and after coordinate export."""

import os
from pathlib import Path

import numpy as np
import pytest

from dta import BulkOccupancy, LeafletAssignments, load_simulation, read_coordinate_export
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


@pytest.fixture(scope="module")
def sorted_trajectory():
    """Recompute local leaflet labels without access to VMD user fields."""
    root = Path(os.environ["DTA_TEST_BUNDLE"] + "-leaflets")
    data = load_simulation(read_coordinate_export(root / "coordinate_export.json"))
    target = data.atom_properties["resname"] == "CDL1"
    reference = data.user_fields
    data.user_fields = {}
    local = LeafletAssignments.from_local_midplane(data, target, radius=200)
    return data, target, local, reference


def test_python_leaflet_sorters(sorted_trajectory):
    """Compare all four rules to VMD, then reproduce both maps without user fields."""
    data, target, local, reference = sorted_trajectory
    names = data.atom_properties["name"]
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


def test_affinity_with_saved_bulk_counts(sorted_trajectory):
    """Always check the site workflow against the saved protein-free PC/CL counts."""
    path = Path(__file__).parent / "sample_tcl_outputs" / "PC_CL_bulk" / "CL_counts_96.out"
    bulk = BulkOccupancy.from_dat_file(path)
    check_affinity(sorted_trajectory, bulk)


def test_bulk_to_affinity(sorted_trajectory, tmp_path):
    """Use only the separate protein-free PC/CL trajectory for bulk sampling."""
    root = Path(os.environ["DTA_TEST_BUNDLE"] + "-bulk")
    data = load_simulation(read_coordinate_export(root / "coordinate_export.json"))
    assert not data.user_fields
    target = data.atom_properties["resname"] == "CDL1"
    names = data.atom_properties["name"]
    labels = LeafletAssignments.from_head_tail_heights(
        data, target, head=names == "GL0", tail=np.isin(names, ["C5A1", "C5B1", "C5A2", "C5B2"])
    )
    # The last frame defines the PO4 bounds used for the saved bulk counts.
    grid = BulkOccupancy.grid_for_area(data, area=96, frame=-1)
    bulk = BulkOccupancy(data, grid, target & (names == "GL0"), leaflets=labels)
    path = Path(os.environ["DTA_TEST_BUNDLE"] + "-bulk.out")
    vmd_bulk = BulkOccupancy.from_dat_file(path)
    traces = vmd_bulk.counts.reshape(2 * grid.n_bins, 11)
    expected = traces.reshape(2, grid.n_bins, 11).transpose(2, 0, 1)
    np.testing.assert_array_equal(bulk.frame_indices, np.arange(11))
    np.testing.assert_array_equal(bulk.counts, expected)
    histogram = vmd_bulk.counts_histogram
    np.testing.assert_array_equal(bulk.counts_histogram, histogram)
    assert histogram[0] > 0 and histogram[1:].sum() > 0

    # Original XTC frames 651, 661, ..., 741 are saved columns 15 through 24.
    saved_dir = Path(__file__).parent / "sample_tcl_outputs" / "PC_CL_bulk"
    for area in (96, 85):
        patches = BulkOccupancy.grid_for_area(data, area=area, frame=-1)
        result = bulk if area == 96 else BulkOccupancy(
            data, patches, target & (names == "GL0"), leaflets=labels
        )
        legacy = BulkOccupancy.from_dat_file(saved_dir / f"CL_counts_{area}.out")
        exported = tmp_path / f"CL_counts_{area}.out"
        result.to_dat_file(exported)
        written = BulkOccupancy.from_dat_file(exported)
        np.testing.assert_array_equal(written.counts.reshape(-1, 11)[:, :10],
                                      legacy.counts.reshape(-1, 50)[:, 15:25])

    check_affinity(sorted_trajectory, bulk, reference_bulk=vmd_bulk)


def check_affinity(sorted_trajectory, bulk, *, reference_bulk=None):
    """Compare the legacy files and the coordinate workflow on the inner M1-M4 site."""
    data, target, local, _ = sorted_trajectory
    output = Path(__file__).parent / "MD_files" / "rep1" / "test_vals"
    original = DensityResult.from_dat_file(output / "regr_test.low.dat")
    assigned = BinAssignments(original.grid, data.coordinates, np.flatnonzero(target))
    calculated = DensityResult(data, assigned, target, 2, leaflets=local)
    base = Site("M1-M4", original.grid, 2)
    base.bin_coords = [(5, t) for t in range(13, 24)] + [(6, t) for t in range(18, 24)]
    sites = SymmetricSite(symmetry=5, base_site=base)
    reference = SiteOccupancy(sites, original, temperature=320)
    reference.update_bulk_counts_histogram(bulk if reference_bulk is None else reference_bulk)
    measured = SiteOccupancy(sites, calculated, temperature=320)
    measured.update_bulk_counts_histogram(bulk)
    for actual, legacy in zip(measured.occupancies, reference.occupancies, strict=True):
        np.testing.assert_array_equal(actual.site_counts_over_time, legacy.site_counts_over_time)
        np.testing.assert_array_equal(actual.site_counts_histogram, legacy.site_counts_histogram)
    np.testing.assert_array_equal(measured.site_counts_histogram, reference.site_counts_histogram)
    np.testing.assert_array_equal(measured.bulk_counts_histogram, reference.bulk_counts_histogram)
    assert measured.n_peak == reference.n_peak == bulk.n_peak
    assert np.isfinite(reference.dG)
    assert measured.dG == reference.dG
