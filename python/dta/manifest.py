"""Inventory simulations independently of file discovery and analysis."""

from __future__ import annotations

import json
import tempfile
from collections.abc import Iterable, Iterator
from pathlib import Path

from .discovery import discover_simulations
from .simulation_records import SimulationRecord


class SimulationManifest:
    """Keep a cumulative inventory of simulations across searches.

    Parameters
    ----------
    records : iterable of SimulationRecord
        Simulations to register. Labels may repeat. The complete set of
        file paths identifies a duplicate, just as in ReplicaSet.

    Notes
    -----
    Use add() for overlapping search results. Existing records retain
    their annotations. Define replica sets separately from selected records.

    Examples
    --------
    >>> record = SimulationRecord("rep1", "a", metadata={"structure": "A"})
    >>> inventory = SimulationManifest([record])
    >>> selected = inventory.select(structure="A")
    >>> inventory.update_metadata(selected, temperature=320)
    >>> inventory.add([record, SimulationRecord("rep2", "b")])
    1
    >>> len(inventory)
    2
    """

    def __init__(self, records: Iterable[SimulationRecord] = ()) -> None:
        self._records: dict[frozenset[Path], SimulationRecord] = {}
        self.add(records)

    def __iter__(self) -> Iterator[SimulationRecord]:
        return iter(self._records.values())

    def __len__(self) -> int:
        return len(self._records)

    @property
    def records(self) -> tuple[SimulationRecord, ...]:
        """Return the registered records in insertion order."""
        return tuple(self)

    def add(self, records: SimulationRecord | Iterable[SimulationRecord]) -> int:
        """Append one simulation or an iterable and return the number added.

        Keep the first record for each complete set of file paths, including
        its annotations and position. Repeating a search returns zero.
        """
        if isinstance(records, SimulationRecord):
            records = (records,)
        before = len(self)
        for record in records:
            if not isinstance(record, SimulationRecord):
                raise TypeError("Expected a SimulationRecord.")
            self._records.setdefault(frozenset(record.files), record)
        return len(self) - before

    def discover(
        self, roots: str | Path | Iterable[str | Path], *, recursive: bool = True
    ) -> int:
        """Add valid exports under one or more roots and return the number added.

        Search subdirectories unless recursive is False. Invalid bundles emit
        warnings. Earlier records and user annotations survive repeat searches.
        """
        return self.add(discover_simulations(roots, recursive=recursive))

    def remove(self, record: SimulationRecord) -> None:
        """Forget a record without changing its files or external groups."""
        if record not in self:
            raise ValueError("Record is outside the manifest.")
        del self._records[frozenset(record.files)]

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
            key: tuple(value) if isinstance(value, (list, tuple, set)) else (value,)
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
        remain absolute. Only simulation records are persisted.
        """
        target = Path(path).resolve()
        if any(target in record.files for record in self):
            raise ValueError("Cannot overwrite a simulation file with a manifest.")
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
        data = {"version": 1, "records": records}
        encoded = json.dumps(data, indent=2, allow_nan=False)
        if json.loads(encoded) != data:
            raise ValueError(
                "Use JSON values and string keys for contents and metadata."
            )
        stream = tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=target.parent, delete=False
        )
        temporary = Path(stream.name)
        try:
            with stream:
                stream.write(encoded + "\n")
            temporary.replace(target)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise

    @classmethod
    def load(cls, path: str | Path) -> SimulationManifest:
        """Restore the inventory, resolving relative paths at the manifest."""
        source = Path(path).resolve()

        def reject_constant(value: str) -> None:
            raise ValueError(f"Invalid JSON number: {value}")

        data = json.loads(
            source.read_text(encoding="utf-8"), parse_constant=reject_constant
        )
        if not isinstance(data, dict) or data.get("version") != 1:
            raise ValueError("Unsupported manifest version.")
        try:
            if data.get("replica_sets"):
                raise ValueError(
                    "This draft manifest contains replica groups. "
                    "Preserve them separately before importing records."
                )
            if not isinstance(data["records"], list):
                raise ValueError("Expected a list of records.")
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
            return cls(records)
        except (KeyError, TypeError) as exc:
            raise ValueError(f"Invalid manifest structure: {exc}") from exc
