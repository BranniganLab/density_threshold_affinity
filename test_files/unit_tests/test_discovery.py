"""Discover synthetic version 2 exports independently of a VMD installation."""

import json

import numpy as np
import pytest

from dta import (
    ReplicaSet,
    SimulationData,
    SimulationManifest,
    discover_simulations,
    load_simulation,
    read_coordinate_export,
)


def make_export(root, user=False):
    """Write a tiny bundle with nondefault names and a strided frame range."""
    root.mkdir(parents=True)
    files = {
        "atom_properties": "atoms.csv",
        "frame_properties": "frames.csv",
        "coordinates": "xyz.bin",
    }
    data = {
        "format": "coordinate_export",
        "format_version": 2,
        "files": files,
        "source_files": ["unavailable.dcd"],
        "selection": "all",
        "preparation": "aligned",
        "n_atoms": 2,
        "n_frames": 2,
        "first": 1,
        "last": 4,
        "stride": 2,
        "shape": [2, 2, 3],
        "dtype": "<f4",
        "order": "C",
        "axes": "xyz",
    }
    (root / "atoms.csv").write_text(
        "index,resid,fragment,resname,name,chain,segname,mass,occupancy\n"
        '1,1,0,PC,PO4,A,"A,1",72,0\n2,2,1,CL,BB,B,B,72,1\n'
    )
    (root / "frames.csv").write_text(
        "frame,a,b,c\n"
        "1,10,10,10\n3,10,10,10\n"
    )
    (root / "xyz.bin").write_bytes(bytes(48))
    if user:
        files["user_fields"] = "values.bin"
        data["user_fields"] = ["user", "user2", "user3", "user4"]
        data["user_shape"] = [2, 2, 4]
        (root / "values.bin").write_bytes(bytes(64))
    path = root / "coordinate_export.json"
    path.write_text(json.dumps(data))
    return path


def test_cumulative_discovery(tmp_path):
    """Combine roots, preserve annotations and keep replica assignment explicit."""
    first = make_export(tmp_path / "A" / "rep1")
    second = make_export(tmp_path / "B" / "rep1", user=True)
    manifest = SimulationManifest()
    assert manifest.discover(first.parent, recursive=False) == 1
    original = manifest.records[0]
    original.metadata["condition"] = "A"
    assert manifest.discover([tmp_path, second.parent]) == 1
    assert manifest.discover(tmp_path) == 0
    assert manifest.select(condition="A") == (original,)
    assert [r.name for r in manifest] == ["rep1", "rep1"]
    assert [len(r.files) for r in manifest] == [4, 5]
    assert original.contents["resnames"] == ["CL", "PC"]
    assert original.contents["preparation"] == "aligned"
    assert original.metadata == {"condition": "A"}
    assert original.files[0] == first
    assert second.parent / "values.bin" in manifest.records[1].files

    path = tmp_path / "inventory.json"
    manifest.save(path)
    restored = SimulationManifest.load(path)
    assert restored.discover(tmp_path) == 0
    assert restored.records[0].contents == original.contents
    group = ReplicaSet("A", restored.select(condition="A"))
    assert group.replicas == (restored.records[0],)


def test_search_order_and_scope(tmp_path):
    """Skip staging folders and avoid duplicates from overlapping searches."""
    make_export(tmp_path / "z")
    make_export(tmp_path / "a")
    make_export(tmp_path / "export.partial.123")
    (tmp_path / "notes.json").write_text("unrelated")
    assert not list(discover_simulations(tmp_path, recursive=False))
    results = discover_simulations([str(tmp_path), tmp_path / "a"])
    assert [r.name for r in results] == ["a", "z"]


def test_staging_symlink_root(tmp_path):
    """A search through a directory alias must skip unpublished exports."""
    staging = tmp_path / "run.partial.123"
    make_export(staging)
    alias = tmp_path / "alias"
    try:
        alias.symlink_to(staging, target_is_directory=True)
    except (OSError, NotImplementedError):
        pytest.skip("Directory symlinks unavailable")
    assert not list(discover_simulations(alias))


@pytest.mark.parametrize("lengths", [",10,10", "10,bad,10", "10,10,nan", "inf,10,10"])
def test_invalid_box_lengths(tmp_path, lengths):
    """Skip invalid box lengths and continue to the next bundle."""
    path = make_export(tmp_path / "bad")
    frames = path.parent / "frames.csv"
    frames.write_text(frames.read_text().replace("3,10,10,10", f"3,{lengths}"))
    make_export(tmp_path / "good")
    with pytest.warns(UserWarning, match="bad.*box length"):
        assert [r.name for r in discover_simulations(tmp_path)] == ["good"]


@pytest.mark.parametrize(
    "field,value",
    [
        ("format", "other"),
        ("format_version", 3),
        ("n_atoms", True),
        ("shape", [2, 2, 4]),
        ("shape", [2.0, 2, 3]),
        ("user_shape", [2, 2, 4.0]),
        ("stride", 0),
        ("user_shape", [1, 2, 4]),
        ("dtype", ">f4"),
        ("n_frames", 3),
        ("preparation", float("nan")),
    ],
)
def test_invalid_metadata(tmp_path, field, value):
    """Skip invalid exports and continue to the next valid simulation."""
    bad = make_export(tmp_path / "bad", user=True)
    data = json.loads(bad.read_text())
    data[field] = value
    bad.write_text(json.dumps(data))
    make_export(tmp_path / "good")
    with pytest.warns(UserWarning, match="bad"):
        assert [r.name for r in discover_simulations(tmp_path)] == ["good"]


@pytest.mark.parametrize(
    "filename,content",
    [
        ("xyz.bin", b"short"),
        ("values.bin", bytes(65)),
        ("atoms.csv", b"index,resname\n1,PC\n"),
        ("coordinate_export.json", b"{"),
    ],
)
def test_damaged_bundle(tmp_path, filename, content):
    """Reject damaged tables, descriptors and binary arrays."""
    path = make_export(tmp_path / "bad", user=True)
    (path.parent / filename).write_bytes(content)
    with pytest.warns(UserWarning, match="coordinate_export.json"):
        assert SimulationManifest().discover(tmp_path) == 0


@pytest.mark.parametrize("filename", ["atoms.csv", "frames.csv"])
def test_excess_rows(tmp_path, filename):
    """Reject the first extra row before checking its columns."""
    path = make_export(tmp_path / "extra")
    with (path.parent / filename).open("a") as stream:
        stream.write("malformed\n")
    with pytest.raises(ValueError, match="Expected 2 rows.*found at least 3"):
        read_coordinate_export(path)


def test_table_consistency(tmp_path):
    """Detect wrong frame indices and truncated atom tables with valid headers."""
    path = make_export(tmp_path / "bad")
    frames = path.parent / "frames.csv"
    frames.write_text(frames.read_text().replace("3,10", "2,10"))
    with pytest.raises(ValueError, match="Unexpected frame"):
        read_coordinate_export(path)
    atoms = path.parent / "atoms.csv"
    atoms.write_text(atoms.read_text().splitlines()[0] + "\n")
    with pytest.raises(ValueError, match="Expected 2 rows"):
        read_coordinate_export(path)


def test_nonlocal_files(tmp_path):
    """A descriptor must reference files inside its own bundle."""
    path = make_export(tmp_path / "bad")
    outside = tmp_path / "other.bin"
    outside.write_bytes(bytes(48))
    data = json.loads(path.read_text())
    for member in ("../other.bin", str(outside), "missing.bin"):
        data["files"]["coordinates"] = member
        path.write_text(json.dumps(data))
        with pytest.raises(ValueError, match="coordinates"):
            read_coordinate_export(path)


def test_incomplete_search(tmp_path):
    """Identify missing roots and recognizable bundles lacking a descriptor."""
    (tmp_path / "atom_properties.csv").touch()
    (tmp_path / "coordinates.bin").touch()
    with pytest.warns(UserWarning, match="missing coordinate_export.json"):
        assert not list(discover_simulations(tmp_path))
    with pytest.warns(UserWarning, match="missing_root"):
        assert not list(discover_simulations(tmp_path / "missing_root"))


def test_exported_residue_summary(tmp_path):
    """Count distinct resid values within each resname, including shared IDs across species."""
    path = make_export(tmp_path / "rep1", user=True)
    data = json.loads(path.read_text())
    data.update(n_atoms=5, shape=[2, 5, 3], user_shape=[2, 5, 4])
    path.write_text(json.dumps(data))
    (path.parent / "xyz.bin").write_bytes(bytes(120))
    (path.parent / "values.bin").write_bytes(bytes(160))
    with (path.parent / "atoms.csv").open("a") as stream:
        stream.write("3,1,0,PC,NC3,A,A,72,0\n")
        stream.write("4,2,2,PC,PO4,B,B,72,0\n")
        stream.write("5,2,2,PC,NC3,B,B,72,0\n")

    record = read_coordinate_export(path)
    assert record.contents["residue_counts"] == {"PC": 2, "CL": 1}
    assert record.contents["atom_names"] == {"PC": ["NC3", "PO4"], "CL": ["BB"]}

    # Inspecting a record should still work when its data are offline.
    path.parent.rename(tmp_path / "offline")
    summary = str(record)
    assert "PC | 2 | NC3, PO4" in summary
    assert "User fields: user, user2, user3, user4" in summary
    assert "Frames: 2" in summary and "Atoms: 5" in summary
    assert "Selection: all" in summary and "Preparation: aligned" in summary


def test_display_label_persistence(tmp_path):
    """Retain the user's label and source directory across reload and discovery."""
    root = tmp_path / "data"
    path = make_export(root / "rep1")
    inventory = SimulationManifest()
    inventory.discover(root)
    record = inventory.records[0]
    group = ReplicaSet("3:1 PC:CL Open", [record])
    record.name = "3:1 PC:CL Open — Rep 1"
    assert group.replicas == (record,)
    assert group.name == "3:1 PC:CL Open"
    assert record.files[0] == path
    assert "User fields: None exported" in str(record)

    inventory.save(root / "inventory.json")
    moved = root.rename(tmp_path / "moved")
    restored = SimulationManifest.load(moved / "inventory.json")
    assert restored.discover(moved) == 0
    saved = restored.records[0]
    assert saved.name == record.name
    assert saved.directory_name == "rep1"
    assert str(moved / "rep1") in str(saved)
    assert record.name in str(saved)
    assert saved.contents == record.contents


@pytest.mark.parametrize("fields", [["user2"], ["user2", "user4"]])
def test_populated_user_fields(tmp_path, fields):
    """Validate user data against the retained field count."""
    path = make_export(tmp_path / "run", user=True)
    data = json.loads(path.read_text())
    data.update(user_fields=fields, user_shape=[2, 2, len(fields)])
    path.write_text(json.dumps(data))
    binary = path.parent / "values.bin"
    binary.write_bytes(bytes(16 * len(fields)))
    assert read_coordinate_export(path).contents["user_fields"] == fields
    binary.write_bytes(bytes(64))
    with pytest.raises(ValueError, match="byte count"):
        read_coordinate_export(path)


@pytest.mark.parametrize("fields", [[], ["user1"], ["user2", "user2"], ["user4", "user"]])
def test_invalid_user_fields(tmp_path, fields):
    """Reject missing, unknown, repeated and out-of-order channel names."""
    path = make_export(tmp_path / "run", user=True)
    data = json.loads(path.read_text())
    data.update(user_fields=fields, user_shape=[2, 2, len(fields)])
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="user_fields"):
        read_coordinate_export(path)


def test_load_simulation(tmp_path):
    """Keep original identifiers, CSV quoting and row order after a manifest move."""
    root = tmp_path / "data"
    path = make_export(root / "run")
    xyz = np.arange(12, dtype="<f4").reshape(2, 2, 3)
    xyz.tofile(path.parent / "xyz.bin")
    (path.parent / "frames.csv").write_text("c,frame,b,a\n30,1,20,10\n31,3,21,11\n")
    inventory = SimulationManifest()
    inventory.discover(root)
    inventory.records[0].name = "Open 1"
    inventory.records[0].metadata["protein"] = "ELIC"
    inventory.save(root / "inventory.json")
    moved = root.rename(tmp_path / "moved")
    record = SimulationManifest.load(moved / "inventory.json").records[0]

    data = load_simulation(record)
    assert isinstance(data, SimulationData)
    assert data.record is record
    assert data.record.name == "Open 1" and data.record.metadata["protein"] == "ELIC"
    assert isinstance(data.coordinates, np.memmap)
    assert not data.coordinates.flags.writeable
    np.testing.assert_array_equal(data.coordinates, xyz)
    np.testing.assert_array_equal(data.frame_indices, [1, 3])
    np.testing.assert_array_equal(data.box_lengths, [[10, 20, 30], [11, 21, 31]])
    assert data.user_fields == {}
    atoms = data.atom_properties
    np.testing.assert_array_equal(atoms["segname"], ["A,1", "B"])
    np.testing.assert_array_equal(atoms["index"], [1, 2])
    np.testing.assert_array_equal(atoms["resid"], [1, 2])
    assert "residue" not in atoms
    assert atoms["fragment"].dtype.kind == "i"
    assert atoms["mass"].dtype.kind == atoms["occupancy"].dtype.kind == "f"
    np.testing.assert_array_equal(data.coordinates[:, atoms["name"] == "PO4"], xyz[:, :1])


@pytest.mark.parametrize("fields", [["user3"], ["user2", "user4"]])
def test_load_named_fields(tmp_path, fields):
    """Read retained channels by name even when earlier fields were omitted."""
    path = make_export(tmp_path / "run", user=True)
    meta = json.loads(path.read_text())
    meta.update(user_fields=fields, user_shape=[2, 2, len(fields)])
    path.write_text(json.dumps(meta))
    values = np.arange(4 * len(fields), dtype="<f4").reshape(meta["user_shape"])
    values.tofile(path.parent / "values.bin")
    data = load_simulation(read_coordinate_export(path))
    assert list(data.user_fields) == fields
    for i, name in enumerate(fields):
        assert not data.user_fields[name].flags.writeable
        np.testing.assert_array_equal(data.user_fields[name], values[:, :, i])


def test_load_revalidates_files(tmp_path):
    """Catch a truncated binary and a replacement bundle with a different layout."""
    path = make_export(tmp_path / "run")
    record = read_coordinate_export(path)
    (path.parent / "xyz.bin").write_bytes(b"short")
    with pytest.raises(ValueError, match="byte count"):
        load_simulation(record)

    meta = json.loads(path.read_text())
    meta["files"]["coordinates"] = "other.bin"
    path.write_text(json.dumps(meta))
    (path.parent / "other.bin").write_bytes(bytes(48))
    with pytest.raises(ValueError, match="changed since discovery"):
        load_simulation(record)


def test_load_invalid_atom_property(tmp_path):
    """Reject malformed numeric atom data with the offending column name."""
    path = make_export(tmp_path / "run")
    atoms = path.parent / "atoms.csv"
    atoms.write_text(atoms.read_text().replace(",72,", ",bad,"))
    with pytest.raises(ValueError, match="mass"):
        load_simulation(read_coordinate_export(path))


@pytest.mark.parametrize("before, after", [
    ("PO4", "NC3"),
    ("PC", "PE"),
    ("2,2,1", "2,1,1"),
])
def test_load_changed_atom_summary(tmp_path, before, after):
    """Reject changed bead names, residue names or distinct residue counts."""
    path = make_export(tmp_path / "run")
    atoms = path.parent / "atoms.csv"
    original = atoms.read_text().replace("CL", "PC")
    atoms.write_text(original)
    record = read_coordinate_export(path)
    atoms.write_text(original.replace(before, after))
    with pytest.raises(ValueError, match="changed since discovery"):
        load_simulation(record)


def test_load_renumbered_resid(tmp_path):
    """Renumbering a residue can leave every cached summary unchanged."""
    path = make_export(tmp_path / "run")
    record = read_coordinate_export(path)
    atoms = path.parent / "atoms.csv"
    atoms.write_text(atoms.read_text().replace("2,2,1", "2,7,1"))
    np.testing.assert_array_equal(load_simulation(record).atom_properties["resid"], [1, 7])


def test_ignore_obsolete_atom_column(tmp_path):
    """Older exports can split one lipid across several VMD indices."""
    path = make_export(tmp_path / "run")
    atoms = path.parent / "atoms.csv"
    header, first, second = atoms.read_text().splitlines()
    second = second.replace("2,2,1,CL", "2,1,1,PC")
    atoms.write_text(f"{header},residue\n{first},11\n{second},12\n")
    record = read_coordinate_export(path)
    assert record.contents["residue_counts"] == {"PC": 1}
    assert "residue" not in load_simulation(record).atom_properties
