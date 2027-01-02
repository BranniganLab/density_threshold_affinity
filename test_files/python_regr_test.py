# -*- coding: utf-8 -*-
"""
Author:js2746

This is a pytest file for regression testing DTA.
"""

import numpy as np
import pytest
from pathlib import Path

from dta.density import DensityResult, aggregate_density_maps, load_replica_counts
from dta.Site import Site
from dta.bulk import BulkOccupancy
from dta.SymmetricSite import SymmetricSite
from dta.SiteAcrossReplicas import SiteAcrossReplicas


def analyze_sample_outputs():
    root_path = Path(__file__).parent.joinpath("sample_tcl_outputs", "PC_CL").resolve()  # The directory containing your replica subdirectories
    bulk_system_root_path = root_path.joinpath("../PC_CL_bulk").resolve()  # The directory that will contain the outputs of do_get_counts.tcl from your bulk simulation
    system_name = "CL"  # The filestem that PolarDensityBin used.
    replicas = ["rep1", "rep2"]  # names of replica subdirectories, located in the "root_path" directory

    avg_enrichments = []
    for leaf in ["upp", "low"]:
        rep_list = []
        for rep in replicas:
            rep_path = root_path.joinpath(rep, f"{system_name}.{leaf}.avg.dat")
            rep_list.append(rep_path)
        avg_enrichment_over_reps, grid_dims = aggregate_density_maps(rep_list)
        avg_enrichments.append(avg_enrichment_over_reps)

    site1 = Site(name="inner M1-M4", grid=grid_dims, leaflet_id=2)  # step 1
    site1.bin_coords = [(5, 13), (5, 14), (5, 15), (5, 16), (5, 17), (5, 18), (5, 19), (5, 20), (5, 21), (5, 22), (5, 23), (6, 18), (6, 19), (6, 20), (6, 21), (6, 22), (6, 23)]  # step 2
    symm_site1 = SymmetricSite(symmetry=5, base_site=site1)  # step 3
    replica_counts_list = load_replica_counts(root_path, replicas, system_name, site1.leaflet_id)
    symm_site_across_replicas_1 = SiteAcrossReplicas(replica_counts_list, base_site=symm_site1, temperature=320)

    bulk_counts_path = bulk_system_root_path.joinpath(f"{system_name}_counts_96.out")
    bulk = BulkOccupancy.from_dat_file(bulk_counts_path)
    symm_site_across_replicas_1.update_bulk_counts_histogram(bulk)

    return symm_site_across_replicas_1


@pytest.mark.parametrize("filename", [
    "PC_CL_bulk/CL_counts_85.out",
    "PC_CL_bulk/CL_counts_96.out",
    "DPPC_bulk/DPPC_counts_85.out",
    "DPPC_bulk/DPPC_counts_96.out",
    "DPPC_bulk/DPPC_counts_174.out",
])
def test_saved_bulk_counts(filename, tmp_path):
    """Check every saved count, the pooled histogram and the exported row layout."""
    path = Path(__file__).parent / "sample_tcl_outputs" / filename
    expected = np.loadtxt(path, dtype=int, ndmin=2)
    bulk = BulkOccupancy.from_dat_file(path)
    np.testing.assert_array_equal(bulk.counts, expected.ravel())
    np.testing.assert_array_equal(bulk.counts_histogram, np.bincount(expected.ravel()))
    exported = tmp_path / path.name
    bulk.to_dat_file(exported)
    np.testing.assert_array_equal(np.loadtxt(exported, dtype=int, ndmin=2), expected)


def test_occupancy_reproduces_legacy_affinity():
    """Compare against 71edabf, allowing for SciPy differences in the gas constant."""
    ensemble = analyze_sample_outputs()
    assert ensemble.dG == pytest.approx(-1.4472874536818277, rel=1e-9)
    assert ensemble.dG_std == pytest.approx(0.07304871818391726, rel=1e-9)
    np.testing.assert_array_equal(ensemble.bulk_counts_histogram, [63020, 4495, 84, 1])
    assert ensemble.n_peak == 0
    expected = [
        [-1.1085786361118695, -1.132921347968383, -1.6735459870500102,
         -1.978493222241737, -1.5472826783788145],
        [-1.229746463292022, -1.196604861774051, -1.4840628315231186,
         -1.9569860873691287, -1.0523337159219874],
    ]
    assert [rep.dG for rep in ensemble] == pytest.approx([-1.4985813670468, -1.395274879077134], rel=1e-9)
    for replica, energies in zip(ensemble, expected, strict=True):
        assert [item.dG for item in replica.occupancies] == pytest.approx(energies, rel=1e-9)


def test_density_results_match_raw_counts():
    """Check all frame counts and both distributions through the public replica API."""
    reference = analyze_sample_outputs()
    root = Path(__file__).parent / "sample_tcl_outputs"
    results = [DensityResult.from_dat_file(root / "PC_CL" / rep / "CL.low.dat")
               for rep in ("rep1", "rep2")]
    measured = SiteAcrossReplicas(results, reference.base_site, temperature=320)
    bulk = BulkOccupancy.from_dat_file(root / "PC_CL_bulk" / "CL_counts_96.out")
    measured.update_bulk_counts_histogram(bulk)

    for actual, expected in zip(measured, reference, strict=True):
        for subunit, original in zip(actual.occupancies, expected.occupancies, strict=True):
            np.testing.assert_array_equal(subunit.site_counts_over_time, original.site_counts_over_time)
            np.testing.assert_array_equal(subunit.site_counts_histogram, original.site_counts_histogram)
            np.testing.assert_array_equal(subunit.bulk_counts_histogram, original.bulk_counts_histogram)
    assert measured.dG == reference.dG
    assert measured.dG_std == reference.dG_std


@pytest.mark.xfail(strict=True)
def test_if_fail_appropriately():
    site = analyze_sample_outputs()
    assert site.dG == 0


def test_aggregate_density_maps_normalizes_before_averaging(tmp_path):
    paths = [tmp_path / "rep1.avg.dat", tmp_path / "rep2.avg.dat"]
    for path, count, expected_density in zip(paths, [4, 8], [0.1, 0.4], strict=True):
        path.write_text(
            "# Lipids: 10, Beads: 10, Area: 100, "
            f"Expected density: {expected_density}/A^2, dr*dtheta: 12.56637\n"
            f"0 2 360 {count}\n"
            f"2 4 360 {count}\n"
        )

    density, grid = aggregate_density_maps(paths, quantity="density")
    enrichment, _ = aggregate_density_maps(paths)
    np.testing.assert_allclose(density, 6 / grid.bin_areas)
    np.testing.assert_allclose(enrichment, 30 / grid.bin_areas)
