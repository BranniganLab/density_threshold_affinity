# -*- coding: utf-8 -*-
"""
Author:js2746

This is a pytest file for regression testing DTA.
"""

import numpy as np
import pytest
from pathlib import Path

from dta.density import parse_tcl_dat_file, aggregate_density_maps, load_replica_counts
from dta.Site import Site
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

    site1 = Site(name="inner M1-M4", grid=grid_dims, leaflet_id=2, temperature=320)  # step 1
    site1.bin_coords = [(5, 13), (5, 14), (5, 15), (5, 16), (5, 17), (5, 18), (5, 19), (5, 20), (5, 21), (5, 22), (5, 23), (6, 18), (6, 19), (6, 20), (6, 21), (6, 22), (6, 23)]  # step 2
    symm_site1 = SymmetricSite(symmetry=5, base_site=site1)  # step 3
    replica_counts_list = load_replica_counts(root_path, replicas, system_name, site1.leaflet_id)
    symm_site_across_replicas_1 = SiteAcrossReplicas(replica_counts_list, base_site=symm_site1)

    bulk_counts_path = bulk_system_root_path.joinpath(f"{system_name}_counts_96.out")
    bulk_counts_list, _, _ = parse_tcl_dat_file(bulk_counts_path, bulk=True)
    symm_site_across_replicas_1.update_bulk_counts_histogram(bulk_counts_list)

    return symm_site_across_replicas_1


def test_if_delta_G_matches():
    site = analyze_sample_outputs()
    assert round(site.dG, 2) == -1.45, "Delta G value no longer matches!"
    # Two replicas with five subunits each supply ten individual estimates.
    assert round(site.dG_std, 2) == 0.35, "Standard deviation no longer matches!"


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
