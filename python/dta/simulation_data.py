"""Load one coordinate export for analysis while keeping the inventory lightweight."""

from dataclasses import dataclass

import numpy as np

from .discovery import _read_export
from .simulation_records import SimulationRecord


@dataclass(eq=False)
class SimulationData:
    """Arrays for one simulation, in the row order of the exported tables.

    Attributes
    ----------
    record : SimulationRecord
        Original inventory entry, including its label and annotations.
    coordinates : ndarray
        Read-only mapped XYZ coordinates in Å, shaped (frames, atoms, 3).
    atom_properties : dict of ndarray
        One array per exported column. The index column holds original VMD
        atom numbers. Use row positions to index the coordinate array.
    frame_indices : ndarray
        Original loaded VMD frame numbers, including any export stride.
    box_lengths : ndarray
        Box lengths a, b, c in Å, shaped (frames, 3).
    user_fields : dict of ndarray
        Read-only (frames, atoms) views keyed by the exported VMD field names.
        Empty when the bundle contains no user fields.
    """

    record: SimulationRecord
    coordinates: np.ndarray
    atom_properties: dict[str, np.ndarray]
    frame_indices: np.ndarray
    box_lengths: np.ndarray
    user_fields: dict[str, np.ndarray]


def load_simulation(record: SimulationRecord) -> SimulationData:
    """Load a discovered coordinate export, including records restored from a manifest.

    Before mapping the binaries, raise ValueError if the file set, layout
    or cached atom summaries have changed. Edits that preserve these checks
    can go undetected. Keep the bundle available while using the mapped arrays.
    """
    if not isinstance(record, SimulationRecord):
        raise TypeError("Expected a SimulationRecord.")
    if record.contents.get("format") != "coordinate_export":
        raise ValueError("Expected a discovered coordinate export record.")

    descriptor = record.files[0]
    tables = {}
    data, paths = _read_export(descriptor, tables)
    checked_keys = (
        "files", "shape", "first", "last", "stride", "user_fields",
        "resnames", "residue_counts", "atom_names",
    )
    if set(paths.values()) != set(record.files[1:]) or any(
        data.get(key) != record.contents.get(key) for key in checked_keys
    ):
        raise ValueError("Coordinate export changed since discovery. Rediscover the bundle.")

    properties = {}
    for name, values in tables["atom_properties"].items():
        if name in ("index", "resid", "residue", "fragment"):
            dtype = np.int64
        elif name in ("mass", "occupancy"):
            dtype = np.float64
        else:
            dtype = str
        try:
            properties[name] = np.asarray(values, dtype=dtype)
        except (ValueError, OverflowError) as error:
            raise ValueError(f"Invalid atom property in column {name}") from error

    frames = tables["frame_properties"]
    frame_indices = np.asarray(frames["frame"], dtype=np.int64)
    box_lengths = np.column_stack([frames[axis] for axis in "abc"]).astype(float)
    coordinates = np.memmap(
        paths["coordinates"], mode="r", dtype=data["dtype"], shape=tuple(data["shape"])
    )
    fields = {}
    if "user_fields" in paths:
        user = np.memmap(
            paths["user_fields"], mode="r", dtype=data["dtype"], shape=tuple(data["user_shape"])
        )
        fields = {name: user[:, :, i] for i, name in enumerate(data["user_fields"])}

    return SimulationData(record, coordinates, properties, frame_indices, box_lengths, fields)
