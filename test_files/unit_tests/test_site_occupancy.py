"""Independent measurements of one reusable binding site."""

import numpy as np
import pytest

from dta.utils import calculate_dG
from dta import DensityResult, SimulationData, SimulationRecord, Site, SiteOccupancy, SymmetricSite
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
    assert not hasattr(site, "site_counts_histogram")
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
    assert a.dG == pytest.approx(-0.7656127628941582, rel=1e-9)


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


@pytest.fixture
def site():
    """A two-bin definition shared across count validation tests."""
    definition = Site("site", PolarBinGrid(0, 2, 2, 8), 2)
    definition.bin_coords = [(0, 0), (1, 1)]
    return definition


@pytest.fixture
def occupancy(site):
    """A measurement ready for bulk reference data."""
    return SiteOccupancy(site, np.zeros((3, 2, 8)), temperature=320)


@pytest.mark.parametrize("temperature", [0, -1, -273.15, np.nan, np.inf, -np.inf])
def test_invalid_temperature(site, temperature):
    """Temperature must be finite and positive when supplied."""
    with pytest.raises(ValueError, match="temperature must be"):
        SiteOccupancy(site, np.zeros((3, 2, 8)), temperature=temperature)


def test_update_bulk_counts_histogram(occupancy):
    """Verify raw bulk counts are histogrammed and expose the modal occupancy as n_peak."""
    occupancy.update_bulk_counts_histogram(np.array([0, 1, 1, 3]))

    np.testing.assert_array_equal(occupancy.bulk_counts_histogram, np.array([1, 2, 0, 1]))
    assert occupancy.n_peak == 1


def test_n_peak_requires_bulk_histogram(occupancy):
    """Verify n_peak fails before bulk data are supplied, because its value is bulk-derived."""
    with pytest.raises(AttributeError, match="update the bulk counts histogram"):
        _ = occupancy.n_peak

def test_update_bulk_counts_histogram_rejects_empty_array(occupancy):
    """
    Verify bulk count data contain at least one frame so the resulting
    histogram represents an observed distribution.
    """
    counts_data = np.array([], dtype=int)

    with pytest.raises(
        ValueError,
        match="counts_data must include at least one frame",
    ):
        occupancy.update_bulk_counts_histogram(counts_data)


def test_update_bulk_counts_histogram_rejects_values_above_intp_max(occupancy):
    """
    Verify unsigned counts outside the np.intp range are rejected before
    conversion so they cannot wrap to negative values.
    """
    counts_data = np.array(
        [np.iinfo(np.intp).max + 1],
        dtype=np.uint64,
    )

    with pytest.raises(
        ValueError,
        match="too large for this platform",
    ):
        occupancy.update_bulk_counts_histogram(counts_data)


def test_update_bulk_counts_histogram_rejects_non_1d_array(occupancy):
    """Verify bulk input must be one-dimensional because it represents one count per frame."""
    with pytest.raises(ValueError, match="counts_data must be 1D"):
        occupancy.update_bulk_counts_histogram(np.zeros((2, 2), dtype=int))


def test_site_occupancy_rejects_non_3d_array(site):
    """Verify site input must have time, radial, and angular axes to locate selected bins."""
    with pytest.raises(ValueError, match="counts_data must be 3D"):
        SiteOccupancy(site, np.zeros((2, 8), dtype=int))


def test_site_occupancy_rejects_wrong_grid_shape(site):
    """Verify count-grid dimensions match the Site grid so bin addresses retain their meaning."""
    with pytest.raises(ValueError, match="counts_data is the wrong shape"):
        SiteOccupancy(site, np.zeros((3, 3, 8), dtype=int))


@pytest.mark.parametrize("value, error, message", [
    ("one", TypeError, "real numeric"),
    (True, TypeError, "real numeric"),
    (1j, TypeError, "real numeric"),
    (np.nan, ValueError, "finite"),
    (np.inf, ValueError, "finite"),
    (-np.inf, ValueError, "finite"),
    (1.5, ValueError, "integer-valued"),
    (-1, ValueError, "negative"),
])
def test_invalid_counts(site, occupancy, value, error, message):
    """Reject invalid observations in both spatial and reference data."""
    with pytest.raises(error, match=message):
        SiteOccupancy(site, np.full((2, 2, 8), value))
    with pytest.raises(error, match=message):
        occupancy.update_bulk_counts_histogram(np.array([value]))


def test_require_arrays(site, occupancy):
    """Reject non-array inputs for both types of counts."""
    with pytest.raises(TypeError, match="NumPy ndarray"):
        SiteOccupancy(site, [[[0]]])
    with pytest.raises(TypeError, match="NumPy ndarray"):
        occupancy.update_bulk_counts_histogram([0])


def test_site_occupancy_sums_selected_bins_over_time(site):
    """Verify selected-bin counts are summed per frame and histogrammed for affinity analysis."""
    counts = np.zeros((4, 2, 8), dtype=float)
    counts[:, 0, 0] = [0.0, 1.0, 1.0, 2.0]
    counts[:, 1, 1] = [1.0, 0.0, 2.0, 1.0]

    occupancy = SiteOccupancy(site, counts, temperature=320)

    # The input is converted to integers before the selected bins are summed.
    np.testing.assert_array_equal(occupancy.site_counts_histogram, np.array([0, 2, 0, 2]))


def test_histogram_updates_accept_integer_valued_float_arrays(site):
    """Verify integral floats are accepted and normalized when parsers return float arrays."""
    site_counts = np.zeros((3, 2, 8), dtype=float)
    site_counts[:, 0, 0] = [0.0, 1.0, 2.0]
    bulk_counts = np.array([0.0, 1.0, 1.0])

    occupancy = SiteOccupancy(site, site_counts, temperature=320)
    occupancy.update_bulk_counts_histogram(bulk_counts)

    np.testing.assert_array_equal(occupancy.site_counts_histogram, np.array([1, 1, 1]))
    np.testing.assert_array_equal(occupancy.bulk_counts_histogram, np.array([1, 2]))


def test_dg_requires_bulk_histogram(site):
    """Verify dG cannot be evaluated without the bulk reference correction."""
    occupancy = SiteOccupancy(site, np.zeros((3, 2, 8), dtype=int), temperature=320)

    with pytest.raises(RuntimeError, match=r"update the bulk counts"):
        _ = occupancy.dG


def test_dg_subtracts_bulk_reference_from_site_free_energy(site):
    """Verify dG is the site free energy minus the bulk-reference free energy."""
    counts = np.zeros((5, 2, 8), dtype=int)
    counts[:, 0, 0] = [0, 1, 2, 2, 3]
    occupancy = SiteOccupancy(site, counts, temperature=320)
    occupancy.update_bulk_counts_histogram(np.array([0, 1, 1, 2, 2]))

    expected = calculate_dG(occupancy.site_counts_histogram, 1, 320)
    expected -= calculate_dG(occupancy.bulk_counts_histogram, 1, 320)
    assert occupancy.dG == pytest.approx(expected)


def test_predict_accessible_area_uses_histogram_modes(site):
    """Verify the default area estimate scales bulk area by modal site-to-bulk occupancy."""
    counts = np.zeros((5, 2, 8), dtype=int)
    counts[:, 0, 0] = [1, 2, 2, 2, 3]
    occupancy = SiteOccupancy(site, counts, temperature=320)
    occupancy.update_bulk_counts_histogram(np.array([1, 1, 2, 2, 2]))

    assert occupancy.predict_accessible_area(100.0) == pytest.approx(100.0)


def test_predict_accessible_area_can_use_histogram_means(site):
    """Verify callers can use mean occupancies when modes discard useful distribution detail."""
    counts = np.zeros((5, 2, 8), dtype=int)
    counts[:, 0, 0] = [1, 2, 2, 2, 3]
    occupancy = SiteOccupancy(site, counts, temperature=320)
    occupancy.update_bulk_counts_histogram(np.array([1, 1, 2, 2, 2]))

    # Site mean = 2.0 and bulk mean = 1.6.
    assert occupancy.predict_accessible_area(100.0, mode=False) == pytest.approx(125.0)




def test_export_site_counts(measurements, tmp_path):
    """Write one row per site without pooling symmetric subunits."""
    site, first, _ = measurements
    path = tmp_path / "counts.dat"
    SiteOccupancy(site, first).to_dat_file(path)
    assert path.read_text(encoding="utf-8") == "0 1 2 3 2 1 2 3\n"

    symmetric = SymmetricSite(symmetry=2, base_site=site)
    SiteOccupancy(symmetric, first).to_dat_file(path)
    assert path.read_text(encoding="utf-8") == "0 1 2 3 2 1 2 3\n3 2 1 0 1 2 1 0\n"
