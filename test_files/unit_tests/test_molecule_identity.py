"""Molecular identity within one exported simulation."""

import numpy as np
import pytest

from dta import SimulationData, SimulationRecord
from dta.bin_logic import BinAssignments, PolarBinGrid


@pytest.fixture
def mixture():
    """Interleave different-sized lipids with shared IDs and split VMD residues."""
    return SimulationData(
        record=SimulationRecord("rep1", "coordinate_export.json"),
        coordinates=np.ones((2, 6, 3)),
        atom_properties={
            "resname": np.array(["POPC", "CHOL", "POPC", "POPC", "CHOL", "POPC"]),
            "resid": np.array([12, 12, 12, 8, 12, 12]),
            "residue": np.arange(6),
            "name": np.array(["NC3", "ROH", "PO4", "PO4", "R1", "C1A"]),
        },
        frame_indices=np.arange(2),
        box_lengths=np.full((2, 3), 10),
        user_fields={},
    )


def test_molecule_lookup(mixture):
    """First occurrence sets the index, independent of bead and VMD residue."""
    assert mixture.molecule_keys == (("POPC", 12), ("CHOL", 12), ("POPC", 8))
    indices = mixture.molecule_indices
    np.testing.assert_array_equal(indices, [0, 1, 0, 2, 1, 0])
    assert not indices.flags.writeable
    assert indices is mixture.molecule_indices
    po4 = mixture.atom_properties["name"] == "PO4"
    np.testing.assert_array_equal(indices[po4], [0, 2])


def test_reordered_beads(mixture):
    """Multiple selected beads and frames still give one visit per molecule."""
    grid = PolarBinGrid(0, 2, 1, 2)
    assigned = BinAssignments(grid, mixture.coordinates, np.array([3, 5, 2]))
    ids = mixture.molecule_indices[assigned.atom_indices]
    np.testing.assert_array_equal(ids, [2, 0, 0])
    np.testing.assert_array_equal(assigned.count_unique_molecules(ids), [[2, 0]])


@pytest.mark.parametrize("column", ["resid", "resname"])
def test_identifiers_required_only_on_demand(mixture, column):
    """A missing identity column only matters when requesting the mapping."""
    del mixture.atom_properties[column]
    with pytest.raises(ValueError, match="resname and resid"):
        _ = mixture.molecule_indices
