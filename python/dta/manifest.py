"""Inventory simulations independently of file discovery and analysis."""

from __future__ import annotations

import json
from collections.abc import Iterable, Iterator
from pathlib import Path

from .simulation_records import ReplicaSet, SimulationRecord


class SimulationManifest:
    """Keep an ordered inventory of simulations and explicit replica groups.

    Parameters
    ----------
    records : iterable of SimulationRecord
        Simulations to register. Labels may repeat. The complete set of
        file paths identifies a duplicate, just as in ReplicaSet.
    replica_sets : iterable of ReplicaSet
        Groups referencing the supplied records. Groups may overlap and
        records may stand alone.

    Examples
    --------
    >>> record = SimulationRecord("rep1", "a", metadata={"structure": "A"})
    >>> inventory = SimulationManifest([record])
    >>> selected = inventory.select(structure="A")
    >>> inventory.update_metadata(selected, temperature=320)
    >>> inventory.add_replica_set(ReplicaSet("ELIC A", selected))
    """

    def __init__(
        self,
        records: Iterable[SimulationRecord] = (),
        replica_sets: Iterable[ReplicaSet] = (),
    ) -> None:
        self._records: dict[frozenset[Path], SimulationRecord] = {}
        self._replica_sets: list[ReplicaSet] = []
        for record in records:
            self.add(record)
        for group in replica_sets:
            self.add_replica_set(group)

    def __iter__(self) -> Iterator[SimulationRecord]:
        return iter(self._records.values())

    def __len__(self) -> int:
        return len(self._records)

    @property
    def records(self) -> tuple[SimulationRecord, ...]:
        """Return the registered records in insertion order."""
        return tuple(self)

    @property
    def replica_sets(self) -> tuple[ReplicaSet, ...]:
        """Return the explicitly registered groups in insertion order."""
        return tuple(self._replica_sets)

    def add(self, record: SimulationRecord) -> None:
        """Register a simulation once, regardless of file order or label."""
        if not isinstance(record, SimulationRecord):
            raise TypeError("Expected a SimulationRecord.")
        key = frozenset(record.files)
        if key in self._records:
            raise ValueError(f"{record.name!r} duplicates files in the manifest.")
        self._records[key] = record

    def remove(self, record: SimulationRecord) -> None:
        """Forget an ungrouped record without touching its files."""
        if record not in self:
            raise ValueError("Record is outside the manifest.")
        for group in self._replica_sets:
            if record in group:
                raise ValueError(f"Remove the record from {group.name!r} first.")
        del self._records[frozenset(record.files)]

    def add_replica_set(self, group: ReplicaSet) -> None:
        """Register a group of existing records, retaining shared references."""
        if not isinstance(group, ReplicaSet):
            raise TypeError("Expected a ReplicaSet.")
        if group in self._replica_sets:
            raise ValueError("Replica set is already registered.")
        if not set(group).issubset(self):
            raise ValueError(f"{group.name!r} contains records outside the manifest.")
        self._replica_sets.append(group)

    def remove_replica_set(self, group: ReplicaSet) -> None:
        """Unregister a group while retaining its simulations."""
        self._replica_sets.remove(group)

    @property
    def metadata_fields(self) -> set[str]:
        """Collect current annotation names across all records."""
        return {key for record in self for key in record.metadata}

    def select(self, **filters: object) -> tuple[SimulationRecord, ...]:
        """Return records matching every supplied metadata field in order.

        A list, tuple or set offers alternatives within a field. Missing
        fields never match, even when filtering for an explicit None.
        Unknown field names raise ValueError to catch misspellings.
        Selecting records leaves replica membership unchanged.
        """
        unknown = filters.keys() - self.metadata_fields
        if unknown:
            raise ValueError(f"Unknown metadata fields: {sorted(unknown)}")
        choices = {
            key: value if isinstance(value, (list, tuple, set)) else (value,)
            for key, value in filters.items()
        }
        return tuple(
            record
            for record in self
            if all(
                key in record.metadata and record.metadata[key] in values
                for key, values in choices.items()
            )
        )

    def update_metadata(
        self, records: Iterable[SimulationRecord], /, **fields: object
    ) -> None:
        """Update selected records together. Pass the manifest to edit all."""
        selected = tuple(records)
        if not set(selected).issubset(self):
            raise ValueError("Selection contains records outside the manifest.")
        for record in selected:
            record.metadata.update(fields)

    def save(self, path: str | Path) -> None:
        """Write a versioned JSON inventory without reading simulation files.

        Contents and metadata must use JSON values with string object keys.
        Files beneath the manifest directory use relative paths. Other paths
        remain absolute. Group members refer to positions in the record list.
        """
        target = Path(path).resolve()
        if any(target in record.files for record in self):
            raise ValueError("Cannot overwrite a simulation file with a manifest.")
        positions = {record: i for i, record in enumerate(self)}
        groups = []
        for group in self._replica_sets:
            # A caller may have edited a shared group after registration.
            if any(member not in positions for member in group):
                raise ValueError(
                    f"{group.name!r} contains records outside the manifest."
                )
            groups.append(
                {"name": group.name, "members": [positions[r] for r in group]}
            )

        records = []
        for record in self:
            files = [
                (
                    p.relative_to(target.parent).as_posix()
                    if p.is_relative_to(target.parent)
                    else str(p)
                )
                for p in record.files
            ]
            records.append(
                {
                    "name": record.name,
                    "files": files,
                    "contents": record.contents,
                    "metadata": record.metadata,
                }
            )
        data = {"version": 1, "records": records, "replica_sets": groups}
        encoded = json.dumps(data, indent=2, allow_nan=False)
        if json.loads(encoded) != data:
            raise ValueError(
                "Use JSON values and string keys for contents and metadata."
            )
        target.write_text(encoded + "\n", encoding="utf-8")

    @classmethod
    def load(cls, path: str | Path) -> SimulationManifest:
        """Restore one shared record per simulation, resolving paths at the manifest."""
        source = Path(path).resolve()
        data = json.loads(source.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or data.get("version") != 1:
            raise ValueError("Unsupported manifest version.")
        try:
            if not isinstance(data["records"], list) or not isinstance(
                data["replica_sets"], list
            ):
                raise ValueError("Expected lists of records and replica sets.")
            records = []
            for item in data["records"]:
                files = item["files"]
                if not isinstance(files, list) or not all(
                    isinstance(p, str) and p for p in files
                ):
                    raise ValueError("Expected a list of file paths.")
                if not isinstance(item["contents"], dict) or not isinstance(
                    item["metadata"], dict
                ):
                    raise ValueError("Expected objects for contents and metadata.")
                records.append(
                    SimulationRecord(
                        item["name"],
                        [source.parent / p for p in files],
                        contents=item["contents"],
                        metadata=item["metadata"],
                    )
                )
            manifest = cls(records)
            for group in data["replica_sets"]:
                members = group["members"]
                if not isinstance(members, list) or any(
                    type(i) is not int or not 0 <= i < len(records) for i in members
                ):
                    raise ValueError("Invalid replica member index.")
                manifest.add_replica_set(
                    ReplicaSet(group["name"], [records[i] for i in members])
                )
        except (KeyError, TypeError) as exc:
            raise ValueError(f"Invalid manifest structure: {exc}") from exc
        return manifest
