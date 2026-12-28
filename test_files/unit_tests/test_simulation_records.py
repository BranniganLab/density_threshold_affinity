"""Exercise simulation records and replica grouping with synthetic data."""

from pathlib import Path

import pytest

from dta import ReplicaSet, SimulationRecord


def test_standalone_record(tmp_path, monkeypatch):
    """A record retains file order and location without requiring an export."""
    monkeypatch.chdir(tmp_path)
    record = SimulationRecord("rep1", ["topology", Path("coordinates")])
    monkeypatch.chdir(tmp_path.parent)
    assert record.files == (tmp_path / "topology", tmp_path / "coordinates")
    assert not any(tmp_path.iterdir())
    with pytest.raises(AttributeError):
        record.files = ()


def test_annotations_are_independent():
    """Editing one record leaves source dictionaries and other records intact."""
    fields = {"frames": 1000}
    first = SimulationRecord("one", "a", contents=fields, metadata=fields)
    second = SimulationRecord("two", "b", metadata=fields)
    first.metadata["frames"] = 500
    assert first.contents == second.metadata == fields == {"frames": 1000}
    assert first.files == (Path("a").resolve(),)


@pytest.mark.parametrize("cls", [SimulationRecord, ReplicaSet])
def test_blank_name(cls):
    """Require a visible label for both records and groups."""
    with pytest.raises(ValueError, match="name"):
        cls("  ", [])


@pytest.mark.parametrize("files", [[], ["a", Path("./a")]])
def test_invalid_file_list(files):
    """Reject empty and repeated file references."""
    with pytest.raises(ValueError, match="file"):
        SimulationRecord("rep1", files)


def test_membership_changes():
    """An empty set can grow and shrink without exposing a mutable member list."""
    group = ReplicaSet("ELIC A")
    first = SimulationRecord("rep1", "a")
    second = SimulationRecord("rep2", "b")
    assert len(group) == 0
    group.add(first)
    group.add(second)
    assert group.replicas == (first, second)
    group.remove(first)
    assert list(group) == [second]
    with pytest.raises(ValueError):
        group.remove(first)


def test_duplicate_membership():
    """Relabeling or reordering the same files cannot increase replica count."""
    record = SimulationRecord("one", ["a", "b"])
    alias = SimulationRecord("two", ["b", "./a"], metadata={"seed": 3})
    with pytest.raises(ValueError, match="duplicates"):
        ReplicaSet("A", [record, alias])
    group = ReplicaSet("A", [record])
    with pytest.raises(ValueError, match="duplicates"):
        group.add(record)
    assert len(group) == 1


def test_invalid_member():
    """Apply the same type check at construction and during editing."""
    with pytest.raises(TypeError, match="SimulationRecord"):
        ReplicaSet("A", ["rep1"])
    with pytest.raises(TypeError, match="SimulationRecord"):
        ReplicaSet("A").add(None)


def test_elic_replica_sets():
    """Keep three ELIC structures separate while allowing variation within each."""
    groups = []
    for structure in "ABC":
        records = [
            SimulationRecord(
                f"rep{i}",
                ["shared_topology", f"{structure}/rep{i}"],
                contents={"frames": 1000 + i},
                metadata={"structure": structure, "seed": i},
            )
            for i in range(4)
        ]
        groups.append(ReplicaSet(structure, records))

    groups[0].update_metadata(temperature=320)
    for group in groups:
        assert len(group) == 4
        assert {r.metadata["structure"] for r in group} == {group.name}
        assert [r.metadata["seed"] for r in group] == list(range(4))
        assert [r.contents["frames"] for r in group] == list(range(1000, 1004))
        expected = 320 if group.name == "A" else None
        assert all(r.metadata.get("temperature") == expected for r in group)


@pytest.mark.parametrize("invalid", ["", "   ", None])
def test_edit_display_name(invalid):
    """Invalid edits leave an existing label unchanged on a standalone record."""
    record = SimulationRecord("rep1", "data", metadata={"condition": "open"})
    record.name = "Open 1"
    with pytest.raises(ValueError, match="name"):
        record.name = invalid
    assert record.name == "Open 1"
    assert record.directory_name is None
    assert "condition: open" in str(record)


@pytest.mark.parametrize("extra", [
    {},
    {"user_fields": None},
    {"residue_counts": None, "atom_names": {}},
    {"atom_names": None},
    {"atom_names": {"PC": None}},
    {"user_fields": [None], "atom_names": {"PC": [None]}},
])
def test_partial_summary(extra):
    """Missing export details leave a standalone record printable."""
    contents = {"directory_name": "run", "residue_counts": {"PC": 2}, **extra}
    record = SimulationRecord("rep1", "run/data", contents=contents)
    summary = str(record)
    assert summary.startswith("rep1\n")
    assert "User fields: None exported" in summary
    if isinstance(contents.get("atom_names"), dict) and contents["residue_counts"]:
        assert "PC | 2 |" in summary
