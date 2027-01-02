"""Reusable selection criteria and their simulation-specific masks."""

from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from dta import BeadSelection, SimulationData, SimulationRecord
from dta.bin_logic import BinAssignments, PolarBinGrid


def simulation(rows):
    """Create a one-frame export with species sharing a residue number."""
    return SimulationData(
        record=SimulationRecord("example", "coordinate_export.json"),
        coordinates=np.zeros((1, len(rows), 3)),
        atom_properties={
            "resname": np.array(["PC", "PC", "CL", "CL", "PC"])[rows],
            "name": np.array(["PO4", "C1", "PO4", "GL0", "PO4"])[rows],
            "resid": np.array([1, 1, 1, 1, 2])[rows],
        },
        frame_indices=np.array([0]),
        box_lengths=np.full((1, 3), 20.),
        user_fields={},
    )


def test_reuse_across_exports():
    """Match alternatives within fields and require all fields across reordered rows."""
    heads = BeadSelection(resname="PC", name=("PO4", "C1"), resid=1)
    first = simulation([0, 1, 2, 3, 4])
    second = simulation([4, 2, 0])
    np.testing.assert_array_equal(heads.apply(first), [True, True, False, False, False])
    np.testing.assert_array_equal(heads.apply(second), [False, False, True])
    both = BeadSelection(resname=("PC", "CL"), name="PO4", resid=(1, 2))
    np.testing.assert_array_equal(both.apply(first), [True, False, True, False, True])
    assert BeadSelection().apply(first).all()
    assert not BeadSelection(name="absent").apply(first).any()
    with pytest.raises(FrozenInstanceError):
        heads.name = "other"


def test_invalid_criteria():
    """Reject mutable, empty or incorrectly typed alternatives and missing columns."""
    with pytest.raises(TypeError, match="name"):
        BeadSelection(name=["PO4"])
    with pytest.raises(TypeError, match="resid"):
        BeadSelection(resid=True)
    with pytest.raises(ValueError, match="resname"):
        BeadSelection(resname=())
    data = simulation([0])
    del data.atom_properties["resid"]
    with pytest.raises(ValueError, match="resid"):
        BeadSelection(resid=1).apply(data)


def test_bin_selection():
    """Match explicit atom rows, preserving the export order and bin identities."""
    data = simulation([4, 2, 0, 3])
    data.coordinates[0, :, 0] = [0.5, 1.5, -1.5, -0.5]
    marker = BeadSelection(resname="PC", name="PO4")
    grid = PolarBinGrid(0, 2, 2, 4)
    expected = BinAssignments(grid, data.coordinates, np.array([0, 2]))
    for actual in (BinAssignments(grid, data, marker), BinAssignments(grid, data, selection=marker)):
        np.testing.assert_array_equal(actual.atom_indices, expected.atom_indices)
        np.testing.assert_array_equal(actual.bin_ids, expected.bin_ids)
    np.testing.assert_array_equal(BinAssignments(grid, data).atom_indices, np.arange(4))
    with pytest.raises(TypeError, match="SimulationData"):
        BinAssignments(grid, data.coordinates, marker)
    with pytest.raises(ValueError, match="either"):
        BinAssignments(grid, data, np.array([0]), selection=marker)
