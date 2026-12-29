"""Independent measurements of one reusable binding site."""

import numpy as np
import pytest

from dta import DensityResult, SimulationData, SimulationRecord, Site, SiteOccupancy
from dta.bin_logic import BinAssignments, PolarBinGrid


@pytest.fixture
def measurements():
    """Place three selected beads and a fourth independent bead on the same grid."""
    counts = np.array([0, 1, 2, 3, 2, 1, 2, 3])
    xyz = np.ones((len(counts), 4, 3))
    xyz[:, :3, 1] = np.where(np.arange(3) < counts[:, None], 1, -1)
    data = SimulationData(
        record=SimulationRecord("rep1", "coordinate_export.json"),
        coordinates=xyz,
        atom_properties={},
        frame_indices=np.arange(len(counts)),
        box_lengths=np.full((len(counts), 3), 10),
        user_fields={"user2": np.ones(xyz.shape[:2])},
    )
    grid = PolarBinGrid(0, 2, 1, 2)
    assignments = BinAssignments(grid, xyz)
    mask = np.array([True, True, True, False])
    site = Site("A", grid, 1)
    site.bin_coords = [(0, 0)]
    return site, DensityResult(data, assignments, mask, 1), DensityResult(data, assignments, ~mask, 1)


def test_independent_occupancies(measurements):
    """Editing a site or analyzing another species must leave previous observations intact."""
    site, first, second = measurements
    a = SiteOccupancy(site, first, temperature=320)
    b = SiteOccupancy(site, second)
    a.update_bulk_counts_histogram(np.array([0, 1, 1, 1, 2, 3]))
    site.bin_coords = [(0, 1)]
    assert site.site_counts_histogram is site.bulk_counts_histogram is None
    assert b.bulk_counts_histogram is None
    assert a.bin_coords == b.bin_coords != site.bin_coords
    assert a.record is first.record
    np.testing.assert_array_equal(a.selection, first.selection)
    np.testing.assert_array_equal(b.site_counts_over_time, np.ones(8))
    np.testing.assert_array_equal(a.site_counts_over_time, [0, 1, 2, 3, 2, 1, 2, 3])
    # Reference values from Site before the occupancy refactor.
    np.testing.assert_array_equal(a.site_counts_histogram, [1, 2, 3, 2])
    np.testing.assert_array_equal(a.bulk_counts_histogram, [1, 3, 1, 1])
    assert a.n_peak == 1
    assert a.dG == -0.7656127628941582


def test_occupancy_requires_matching_region(measurements):
    """Reject missing bins, different geometry and the wrong leaflet."""
    site, result, _ = measurements
    with pytest.raises(ValueError, match="bin_coords"):
        SiteOccupancy(Site("empty", site.grid, 1), result)
    for grid, leaflet, message in [(PolarBinGrid(0, 4, 1, 2), 1, "grid"), (site.grid, 2, "leaflet")]:
        other = Site("other", grid, leaflet)
        other.bin_coords = site.bin_coords
        with pytest.raises(ValueError, match=message):
            SiteOccupancy(other, result)


def test_affinity_requires_bulk_and_temperature(measurements):
    """A temperature is only necessary for free energy calculations."""
    site, result, _ = measurements
    occupancy = SiteOccupancy(site, result)
    with pytest.raises(RuntimeError, match="bulk"):
        _ = occupancy.dG
    occupancy.update_bulk_counts_histogram(np.array([0, 1, 1, 2]))
    with pytest.raises(RuntimeError, match="temperature"):
        _ = occupancy.dG
