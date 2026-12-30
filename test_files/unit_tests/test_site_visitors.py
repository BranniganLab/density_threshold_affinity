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
