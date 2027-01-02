"""Reusable selection criteria and their simulation-specific masks."""

from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from dta import BeadSelection, DensityResult, LeafletAssignments, SimulationData, SimulationRecord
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


def test_mixed_leaflets_and_counts():
    """Infer molecules across species and count overlapping criteria only once."""
    data = simulation([0, 2, 1, 3, 4, 3])
    data.atom_properties["name"][4] = "BB"
    data.atom_properties["name"][5] = "C2"
    # CL tail mean is 0. Counting GL0 twice would put CL in the outer leaflet.
    data.coordinates[0, :, 2] = [2, -1, 1, -4, 0, 4]
    heads = [BeadSelection(resname="CL", name="PO4"), BeadSelection(name="PO4")]
    tails = (
        BeadSelection(resname="PC", name="C1"),
        BeadSelection(resname="CL", name=("GL0", "C2")),
        BeadSelection(name="GL0"),
    )
    labels = LeafletAssignments.from_head_tail_heights(data, heads=heads, tails=tails)
    np.testing.assert_array_equal(labels.molecule_indices, [0, 1])
    np.testing.assert_array_equal(labels.labels, [[1, -1]])

    grid = PolarBinGrid(0, 2, 2, 4)
    assigned = BinAssignments(grid, data, heads)
    np.testing.assert_array_equal(assigned.atom_indices, [0, 1])
    reverse = BinAssignments(grid, data, selection=heads[::-1])
    np.testing.assert_array_equal(reverse.atom_indices, assigned.atom_indices)
    result = DensityResult(data, assigned, heads, leaflet_id=2, leaflets=labels)
    np.testing.assert_array_equal(result.selection, [True, True, False, False, False, False])
    assert result.counts.sum() == 1


def test_incomplete_molecules():
    """Report the missing role and molecule, even if one side matches no beads."""
    data = simulation([0, 1, 4])
    heads = BeadSelection(name="PO4")
    tails = BeadSelection(name="C1")
    sort = LeafletAssignments.from_head_tail_heights
    with pytest.raises(ValueError, match="PC.*2.*no tail"):
        sort(data, heads=heads, tails=tails)
    with pytest.raises(ValueError, match="PC.*1.*no head"):
        sort(data, heads=BeadSelection(name="absent"), tails=tails)
    limited = sort(data, BeadSelection(resid=1), heads=heads, tails=tails)
    np.testing.assert_array_equal(limited.molecule_indices, [0])
    with pytest.raises(TypeError, match="BeadSelection"):
        sort(data, heads=[heads, "PO4"], tails=tails)
    with pytest.raises(ValueError, match="boolean"):
        sort(data, heads=np.array([True]), tails=tails)
