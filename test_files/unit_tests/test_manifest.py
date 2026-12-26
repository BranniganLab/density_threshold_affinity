"""Test inventory management independently of the coordinate export format."""

import json
import tempfile
from pathlib import Path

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


def test_duplicate_inventory_entry(inventory):
    """Reordering paths or changing labels cannot evade duplicate detection."""
    original = inventory.records[0]
    alias = SimulationRecord("alias", reversed(original.files))
    assert inventory.add(alias) == 0
    assert inventory.records[0] is original
    with pytest.raises(ValueError, match="outside"):
        inventory.remove(alias)
    assert len(inventory) == 3


def test_add_counts(inventory):
    """Count only new records for individual, batch and empty inputs."""
    a, b, c = inventory.records
    result = SimulationManifest()
    assert result.add(a) == 1
    assert result.add([b, a, c, b]) == 2
    assert result.add([]) == 0
    assert result.records == (a, b, c)
    assert SimulationManifest([a, a]).records == (a,)


def test_cumulative_searches(inventory, tmp_path):
    """Retain annotations and record identity when searches overlap."""
    a, b, c = inventory.records
    alias = SimulationRecord("renamed", reversed(a.files), metadata={"seed": 99})
    extra = SimulationRecord("rep", [tmp_path / "topology", tmp_path / "D"])
    assert inventory.add(iter([alias, extra, extra])) == 1
    assert inventory.add([a, extra]) == 0
    assert inventory.records == (a, b, c, extra)
    assert a.metadata["seed"] == 0
    with pytest.raises(TypeError):
        inventory.add(["invalid"])


def test_unregistered_record(inventory, tmp_path):
    """Validate the entire selection before applying any edits."""
    a = inventory.records[0]
    outside = SimulationRecord("outside", tmp_path / "extra")
    with pytest.raises(ValueError, match="outside"):
        inventory.update_metadata([a, outside], new=1)
    assert "new" not in a.metadata


def test_elic_groups_are_external(tmp_path):
    """Build study groups from twelve records accumulated across directories."""
    inventory = SimulationManifest()
    for structure in "ABC":
        inventory.add(
            SimulationRecord(
                f"rep{i}", tmp_path / structure / str(i),
                metadata={"structure": structure},
            )
            for i in range(4)
        )
    groups = [ReplicaSet(s, inventory.select(structure=s)) for s in "ABC"]
    path = tmp_path / "elic.json"
    inventory.save(path)
    assert set(json.loads(path.read_text())) == {"version", "records"}
    restored = SimulationManifest.load(path)
    assert len(restored) == 12
    for group in groups:
        assert len(group) == 4
        assert [r.files for r in restored.select(structure=group.name)] == [
            r.files for r in group
        ]

    first = inventory.records[0]
    inventory.remove(first)
    assert first not in inventory
    assert first in groups[0]


def test_portable_inventory(inventory, tmp_path, monkeypatch):
    """Relocate the manifest, then resume searching without losing edits."""
    inventory.update_metadata(inventory, temperature=320)
    inventory.save(tmp_path / "data.json")
    moved = tmp_path / "moved"
    moved.mkdir()
    path = (tmp_path / "data.json").rename(moved / "data.json")
    monkeypatch.chdir(tmp_path.parent)
    restored = SimulationManifest.load(path)
    restored.add([SimulationRecord("alias", [moved / "A", moved / "topology"])])
    assert len(restored) == 3
    assert restored.records[0].files == (moved / "topology", moved / "A")
    for original, record in zip(inventory, restored):
        assert record.metadata == original.metadata
        assert record.contents == original.contents


def test_draft_groups_are_not_silently_lost(tmp_path):
    """Warn users before importing an earlier draft with embedded groups."""
    path = tmp_path / "draft.json"
    path.write_text(
        '{"version":1,"records":[],"replica_sets":[{"name":"A","members":[]}]}'
    )
    with pytest.raises(ValueError, match="replica groups"):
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


def test_set_filter_with_unhashable_metadata(inventory):
    """Skip nonmatching lists and dictionaries without losing scalar matches."""
    a, b, c = inventory.records
    a.metadata["state"] = ["open"]
    b.metadata["state"] = {"name": "open"}
    assert inventory.select(state={"open", "closed"}) == (c,)


@pytest.mark.parametrize("constant", ["NaN", "Infinity", "-Infinity"])
def test_nonfinite_json(tmp_path, constant):
    """Reject nonstandard JSON numbers even when nested in annotations."""
    path = tmp_path / "data.json"
    record = {
        "name": "a",
        "files": ["a"],
        "metadata": {"values": [float(constant)]},
        "contents": {},
    }
    path.write_text(json.dumps({"version": 1, "records": [record]}))
    with pytest.raises(ValueError, match=constant):
        SimulationManifest.load(path)


@pytest.mark.parametrize("stage", ["write", "close", "replace"])
def test_failed_save_preserves_manifest(inventory, tmp_path, monkeypatch, stage):
    """Keep the original bytes and remove partial output at each failure point."""
    path = tmp_path / "inventory.json"
    inventory.save(path)
    original = path.read_bytes()
    inventory.update_metadata(inventory, temperature=320)
    create = tempfile.NamedTemporaryFile

    def failing_file(**kwargs):
        stream = create(**kwargs)
        assert Path(stream.name).parent == tmp_path
        operation = getattr(stream.file, stage)

        def fail(*args):
            delattr(stream.file, stage)
            operation(*args)
            raise OSError(stage)

        setattr(stream.file, stage, fail)
        return stream

    def failing_replace(source, destination):
        assert destination == path
        raise OSError(stage)

    if stage == "replace":
        monkeypatch.setattr(Path, "replace", failing_replace)
    else:
        monkeypatch.setattr(tempfile, "NamedTemporaryFile", failing_file)
    with pytest.raises(OSError, match=stage):
        inventory.save(path)
    assert path.read_bytes() == original
    assert list(tmp_path.iterdir()) == [path]
