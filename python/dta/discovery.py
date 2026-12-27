"""Find coordinate export bundles and describe them without reading binary arrays."""

from __future__ import annotations

import csv
import json
import os
import re
import warnings
from collections.abc import Iterable, Iterator
from pathlib import Path

from .simulation_records import SimulationRecord


def read_coordinate_export(path: str | Path) -> SimulationRecord:
    """Read one version 2 coordinate_export.json and check its associated files.

    The directory name supplies a display label. The descriptor and its local
    data files form the record's file list. Original input paths are provenance
    only. Store the original directory name, export properties, residue counts
    and available atom names in record.contents. Reserve record.metadata for
    user annotations.

    Stream the CSV tables to check row counts and frame order. Check binary
    lengths without loading coordinates or user fields. Invalid bundles raise
    ValueError and inaccessible files raise OSError.
    """
    path = Path(path).absolute()
    root = path.parent.resolve()
    if path.is_symlink() or not path.is_file():
        raise ValueError("Expected a regular export descriptor")
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("format") != "coordinate_export":
        raise ValueError("Expected format 'coordinate_export'")
    if type(data.get("format_version")) is not int or data["format_version"] != 2:
        raise ValueError("Unsupported coordinate export version")
    # Ensure all captured properties can be saved in a strict JSON manifest.
    json.dumps(data, allow_nan=False)

    for field in ("n_atoms", "n_frames", "first", "last", "stride"):
        if type(data.get(field)) is not int:
            raise ValueError(f"Expected an integer for {field}")
    atoms, frames = data["n_atoms"], data["n_frames"]
    first, last, stride = data["first"], data["last"], data["stride"]
    if atoms < 1 or frames < 1 or first < 0 or stride < 1:
        raise ValueError("Invalid atom count, frame count or frame range")
    if (last - first) // stride + 1 != frames:
        raise ValueError("Frame range and stride disagree with n_frames")
    if (data.get("dtype"), data.get("order"), data.get("axes")) != ("<f4", "C", "xyz"):
        raise ValueError("Unsupported coordinate layout")
    if data.get("shape") != [frames, atoms, 3]:
        raise ValueError("Coordinate shape disagrees with frame or atom count")

    files = data.get("files")
    required = {"atom_properties", "frame_properties", "coordinates"}
    if not isinstance(files, dict) or set(files) - {"user_fields"} != required:
        raise ValueError("Expected atom_properties, frame_properties and coordinates")
    sizes = {"coordinates": 12 * frames * atoms}
    if "user_fields" in files:
        fields = data.get("user_fields")
        allowed = ("user", "user2", "user3", "user4")
        if not isinstance(fields, list) or not fields:
            raise ValueError("Expected a nonempty user_fields list")
        if fields != [name for name in allowed if name in fields]:
            raise ValueError("Invalid user_fields order")
        if data.get("user_shape") != [frames, atoms, len(fields)]:
            raise ValueError("Invalid user_shape")
        sizes["user_fields"] = 4 * len(fields) * frames * atoms
    elif "user_fields" in data or "user_shape" in data:
        raise ValueError("User field metadata has no corresponding file")

    paths = {}
    for role, name in files.items():
        if not isinstance(name, str) or not name or Path(name).is_absolute():
            raise ValueError(f"Expected a relative path for {role}")
        member = (root / name).resolve()
        if not member.is_relative_to(root) or not member.is_file():
            raise ValueError(f"Missing or nonlocal {role} file: {name}")
        if role in sizes:
            with member.open("rb") as stream:
                if os.fstat(stream.fileno()).st_size != sizes[role]:
                    raise ValueError(f"Unexpected byte count for {name}")
        paths[role] = member

    counts, names = _read_export_tables(paths, atoms, frames, first, stride)
    data["directory_name"] = root.name
    data["resnames"] = sorted(counts)
    data["residue_counts"] = counts
    data["atom_names"] = names
    return SimulationRecord(root.name, [path, *paths.values()], contents=data)


def _read_export_tables(
    paths: dict[str, Path], atoms: int, frames: int, first: int, stride: int
) -> tuple[dict[str, int], dict[str, list[str]]]:
    """Check both tables and summarize the exported residues in one pass."""
    residues: dict[str, set[int]] = {}
    names: dict[str, set[str]] = {}
    for role, column, expected, columns in (
        (
            "atom_properties",
            "resname",
            atoms,
            "index resid residue fragment resname name chain segname mass occupancy",
        ),
        ("frame_properties", "frame", frames, "frame a b c"),
    ):
        with paths[role].open(encoding="utf-8", newline="") as stream:
            rows = csv.reader(stream, strict=True)
            header = next(rows, [])
            missing = set(columns.split()) - set(header)
            if missing or len(set(header)) != len(header):
                raise ValueError(f"Missing or duplicate columns in {role}: {header}")
            index = header.index(column)
            if role == "atom_properties":
                residue_index = header.index("residue")
                name_index = header.index("name")
            else:
                # Earlier version 2 exports included explicit cell angles.
                angles = [header.index(key) for key in ("alpha", "beta", "gamma") if key in header]
            count = 0
            for count, row in enumerate(rows, start=1):
                if len(row) != len(header):
                    raise ValueError(f"Malformed {role} row {count}")
                if role == "atom_properties":
                    # VMD's residue index distinguishes repeated resid values.
                    resname = row[index]
                    residues.setdefault(resname, set()).add(int(row[residue_index]))
                    names.setdefault(resname, set()).add(row[name_index])
                elif int(row[index]) != first + (count - 1) * stride:
                    raise ValueError(f"Unexpected frame at row {count}")
                elif angles and any(float(row[i]) != 90 for i in angles):
                    raise ValueError(f"Expected 90-degree cell angles at frame {row[index]}")
            if count != expected:
                raise ValueError(f"Expected {expected} rows in {role}, found {count}")
    return (
        {key: len(values) for key, values in residues.items()},
        {key: sorted(values) for key, values in names.items()},
    )


def discover_simulations(
    roots: str | Path | Iterable[str | Path], *, recursive: bool = True
) -> Iterator[SimulationRecord]:
    """Yield each valid bundle once, in root order then sorted directory order.

    Search the supplied directories themselves and, by default, descendants.
    Ignore exporter staging directories and do not follow directory symlinks.
    Warn with the path and reason for each inaccessible directory or invalid
    bundle so a failed replica is visible while the search continues.
    """
    if isinstance(roots, (str, Path)):
        roots = (roots,)
    seen = set()

    def report_error(error: OSError) -> None:
        warnings.warn(f"Cannot scan {error}", stacklevel=2)

    for root in roots:
        for folder, dirs, names in os.walk(root, onerror=report_error):
            directory = Path(folder)
            if re.search(r"\.partial\.\d+$", directory.name):
                dirs.clear()
                continue
            dirs[:] = sorted(dirs) if recursive else []
            if "coordinate_export.json" not in names:
                if {"atom_properties.csv", "coordinates.bin"}.issubset(names):
                    warnings.warn(f"{directory}: missing coordinate_export.json")
                continue
            descriptor = directory / "coordinate_export.json"
            try:
                key = directory.resolve()
                if key in seen:
                    continue
                seen.add(key)
                record = read_coordinate_export(descriptor)
            except (OSError, ValueError, csv.Error, RuntimeError) as error:
                warnings.warn(f"Skipping {descriptor}: {error}", stacklevel=2)
            else:
                yield record
