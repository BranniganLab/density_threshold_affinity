"""Test inventory management independently of the coordinate export format."""

import json

import pytest

from dta import ReplicaSet, SimulationManifest, SimulationRecord


@pytest.fixture
def inventory(tmp_path):
    """Use repeated labels, a shared topology and heterogeneous annotations."""
    return SimulationManifest(
        SimulationRecord(
            "rep",
            [tmp_path / "topology", tmp_path / structure],
            contents={"frames": 100 + i, "lipids": ["CL", "PC"]},
            metadata={"structure": structure, "seed": i, **extra},
        )
        for i, (structure, extra) in enumerate(
            [("A", {"state": None}), ("B", {}), ("C", {"state": "open"})]
        )
    )


def test_filter_and_edit(inventory):
    """Match alternatives within fields and require agreement across fields."""
    a, b, c = inventory.records
    assert inventory.metadata_fields == {"seed", "structure", "state"}
    assert inventory.select() == (a, b, c)
    assert inventory.select(state=None) == (a,)
    assert inventory.select(structure="D") == ()
    with pytest.raises(ValueError, match="typo"):
        inventory.select(typo="A")

    selected = inventory.select(structure=["C", "A"], seed={0, 2})
    assert selected == (a, c)
    inventory.update_metadata(iter(selected), temperature=320)
    assert "temperature" in inventory.metadata_fields
    assert inventory.select(temperature=320, structure="C") == (c,)
    assert "temperature" not in b.metadata
    assert not inventory.replica_sets


def test_duplicate_inventory_entry(inventory):
    """Reordering paths or changing labels cannot evade duplicate detection."""
    original = inventory.records[0]
    alias = SimulationRecord("alias", reversed(original.files))
    with pytest.raises(ValueError, match="duplicates"):
        inventory.add(alias)
    with pytest.raises(ValueError, match="outside"):
        inventory.remove(alias)
    assert len(inventory) == 3


def test_membership(inventory):
    """Removing a group preserves its records and other memberships."""
    a, b, _ = inventory.records
    first = ReplicaSet("first", [a, b])
    second = ReplicaSet("second", [a])
    inventory.add_replica_set(first)
    inventory.add_replica_set(second)
    with pytest.raises(ValueError, match="already"):
        inventory.add_replica_set(first)
    inventory.remove_replica_set(first)
    with pytest.raises(ValueError, match="second"):
        inventory.remove(a)
    inventory.remove(b)
    assert a in inventory and b not in inventory
    assert inventory.replica_sets == (second,)


def test_unregistered_record(inventory, tmp_path):
    """Reject dangling references before bulk editing or saving."""
    a = inventory.records[0]
    outside = SimulationRecord("outside", tmp_path / "extra")
    with pytest.raises(ValueError, match="outside"):
        inventory.update_metadata([a, outside], new=1)
    assert "new" not in a.metadata
    group = ReplicaSet("A", [outside])
    with pytest.raises(ValueError, match="outside"):
        inventory.add_replica_set(group)
    inventory.add(outside)
    inventory.add_replica_set(group)
    group.add(SimulationRecord("unregistered", tmp_path / "other"))
    with pytest.raises(ValueError, match="outside"):
        inventory.save(tmp_path / "invalid.json")


def test_elic_round_trip(tmp_path):
    """Restore three groups of four replicas without pooling structures."""
    records = [
        SimulationRecord(
            f"rep{i}", tmp_path / structure / str(i), metadata={"structure": structure}
        )
        for structure in "ABC"
        for i in range(4)
    ]
    inventory = SimulationManifest(records)
    for structure in "ABC":
        inventory.add_replica_set(
            ReplicaSet(structure, inventory.select(structure=structure))
        )
    path = tmp_path / "elic.json"
    inventory.save(path)
    restored = SimulationManifest.load(path)
    assert len(restored) == 12
    assert [g.name for g in restored.replica_sets] == list("ABC")
    for group in restored.replica_sets:
        assert len(group) == 4
        assert group.replicas == restored.select(structure=group.name)


def test_portable_inventory(inventory, tmp_path, monkeypatch):
    """Relocate a manifest and retain order, shared identity and standalone records."""
    a, b, c = inventory.records
    inventory.add_replica_set(ReplicaSet("pair", [b, a]))
    inventory.add_replica_set(ReplicaSet("subset", [a]))
    inventory.save(tmp_path / "data.json")
    moved = tmp_path / "moved"
    moved.mkdir()
    path = (tmp_path / "data.json").rename(moved / "data.json")
    monkeypatch.chdir(tmp_path.parent)
    restored = SimulationManifest.load(path)
    first, second, third = restored.records
    assert first.files == (moved / "topology", moved / "A")
    assert third.metadata == c.metadata and third.contents == c.contents
    pair, subset = restored.replica_sets
    assert pair.replicas == (second, first)
    subset.update_metadata(temperature=320)
    assert pair.replicas[1].metadata["temperature"] == 320


@pytest.mark.parametrize("index", [-1, 3, True, "0"])
def test_invalid_reference(inventory, tmp_path, index):
    """Reject indices that could map a group to an unintended simulation."""
    path = tmp_path / "bad.json"
    inventory.save(path)
    data = json.loads(path.read_text())
    data["replica_sets"] = [{"name": "bad", "members": [index]}]
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="index"):
        SimulationManifest.load(path)


def test_save_protection(inventory, tmp_path):
    """Protect inputs and existing manifests from invalid writes."""
    with pytest.raises(ValueError, match="simulation file"):
        inventory.save(tmp_path / "A")
    path = tmp_path / "data.json"
    inventory.save(path)
    inventory.records[0].metadata["unexpected"] = (1, 2)
    with pytest.raises(ValueError, match="JSON"):
        inventory.save(path)
    assert len(SimulationManifest.load(path)) == 3


def test_empty_inventory(tmp_path):
    """Persist an empty inventory and reject unknown versions."""
    path = tmp_path / "empty.json"
    SimulationManifest().save(path)
    assert not SimulationManifest.load(path)
    path.write_text('{"version": 2}')
    with pytest.raises(ValueError, match="version"):
        SimulationManifest.load(path)
