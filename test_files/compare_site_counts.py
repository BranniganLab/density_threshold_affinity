"""Compare the ELIC regression trajectory before and after coordinate export."""

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest

from dta.Site import Site
from dta.SymmetricSite import SymmetricSite
from dta.bin_logic import BinAssignments
from dta.density import parse_tcl_dat_file


@pytest.fixture(scope="module")
def exported_trajectory():
    """Read the exported CDL1 coordinates and locate the leaflet channel by name."""
    root = Path(os.environ["DTA_TEST_BUNDLE"])
    meta = json.loads((root / "coordinate_export.json").read_text(encoding="utf-8"))
    files = meta["files"]
    with (root / files["frame_properties"]).open(newline="", encoding="utf-8") as stream:
        frames = [int(row["frame"]) for row in csv.DictReader(stream)]
    assert frames == list(range(11))  # config_for_regr_test.tcl uses frames 0 through 10.
    xyz = np.fromfile(root / files["coordinates"], dtype=meta["dtype"]).reshape(meta["shape"])
    user = np.fromfile(root / files["user_fields"], dtype=meta["dtype"]).reshape(meta["user_shape"])
    assert xyz.shape[:2] == user.shape[:2] == (len(frames), meta["n_atoms"])
    return xyz, user[:, :, meta["user_fields"].index("user2")]


@pytest.mark.parametrize("suffix, leaflet_id, sign", [("upp", 1, 1), ("low", 2, -1)])
def test_site_counts(exported_trajectory, suffix, leaflet_id, sign):
    """Require exact agreement for every frame, symmetric site and grid bin."""
    xyz, user2 = exported_trajectory
    output = Path(__file__).parent / "MD_files" / "rep1" / "test_vals"
    original, grid, _ = parse_tcl_dat_file(output / f"regr_test.{suffix}.dat", bulk=False)
    # Recompute bins from XYZ. Only leaflet membership comes from VMD.
    calculated = BinAssignments(grid, xyz).calculate_binned_counts(user2 == sign)

    # Use the M1-M4 bins from python_regr_test.py at each of the five subunits.
    base = Site("M1-M4", grid, leaflet_id, temperature=320)
    base.bin_coords = [(5, t) for t in range(13, 24)] + [(6, t) for t in range(18, 24)]
    for site in SymmetricSite(symmetry=5, base_site=base):
        r, theta = zip(*site.bin_coords)
        expected = original[:, r, theta].sum(axis=1)
        actual = calculated[:, r, theta].sum(axis=1)
        np.testing.assert_array_equal(actual, expected, err_msg=f"{suffix} {site.name}")

    np.testing.assert_array_equal(calculated, original, err_msg=f"{suffix} bin counts")
