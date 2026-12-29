"""Whole-leaflet normalization from exported VMD assignments."""

import numpy as np
import pytest

from dta import SimulationData, SimulationRecord
from dta.density import calculate_expected_density


@pytest.fixture
def data():
    """Earlier frames can have incomplete leaflet assignments outside Rmax."""
    return SimulationData(
        record=SimulationRecord("rep1", "coordinate_export.json"),
        coordinates=np.zeros((2, 3, 3)),
        atom_properties={"name": np.array(["PO4", "PO4", "GL1"])},
        frame_indices=np.array([0, 2]),
        box_lengths=np.array([[10, 30, 40], [20, 10, 50]]),
        user_fields={"user2": np.array([[0, 1, -1], [1, -1, 1]])},
    )


def test_whole_leaflet_density(data):
    """Use final populations and the product of separate means over all frames."""
    area = 15 * 20
    assert calculate_expected_density(data, 1) == 2 / area
    assert calculate_expected_density(data, 2) == 1 / area


def test_subset_density(data):
    """Require assignments only for the beads selected for this analysis."""
    data.user_fields["user2"][-1, 2] = 0
    with pytest.raises(ValueError, match="final-frame"):
        calculate_expected_density(data, 1)
    selected = data.atom_properties["name"] == "PO4"
    assert calculate_expected_density(data, 1, selected) == 1 / 300


def test_missing_or_invalid_inputs(data):
    """Reject missing signs, ambiguous masks and invalid normalization lengths."""
    with pytest.raises(ValueError, match="leaflet_id"):
        calculate_expected_density(data, -1)
    with pytest.raises(ValueError, match="boolean"):
        calculate_expected_density(data, 1, np.array([True]))
    data.box_lengths[0, 0] = 0
    with pytest.raises(ValueError, match="box lengths"):
        calculate_expected_density(data, 1)
    data.user_fields.clear()
    with pytest.raises(ValueError, match="user2"):
        calculate_expected_density(data, 1)
