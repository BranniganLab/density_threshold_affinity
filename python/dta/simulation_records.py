"""Describe simulations and group independent replicas without loading data."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping, Sequence
from pathlib import Path


class SimulationRecord:
    """Describe one independently analyzable simulation.

    Parameters
    ----------
    name : str
        Display label. Different simulations may have the same label.
    files : path or iterable of paths
        Files belonging to the simulation, in the supplied order. Relative
        paths are anchored to the current directory at construction. Files
        need not exist yet. No coordinates are read.
    contents : mapping, optional
        Descriptions of the data, such as frame count or residue names.
    metadata : mapping, optional
        User annotations, such as temperature or alignment reference.
        Both mappings are shallow-copied and can be edited independently.
    """

    def __init__(
        self,
        name: str,
        files: str | Path | Iterable[str | Path],
        *,
        contents: Mapping[str, object] | None = None,
        metadata: Mapping[str, object] | None = None,
    ) -> None:
        self.name = name
        if isinstance(files, (str, Path)):
            files = (files,)
        self._files = tuple(Path(path).resolve() for path in files)
        if not self._files:
            raise ValueError("A simulation requires at least one file.")
        if len(set(self._files)) != len(self._files):
            raise ValueError("A simulation cannot list the same file twice.")
        self.contents = dict(contents or {})
        self.metadata = dict(metadata or {})

    @property
    def name(self) -> str:
        """Editable display label, independent of the simulation's files."""
        return self._name

    @name.setter
    def name(self, value: str) -> None:
        if not isinstance(value, str) or not value.strip():
            raise ValueError("A simulation requires a nonempty name.")
        self._name = value

    @property
    def directory_name(self) -> str | None:
        """Original directory label, if captured during discovery."""
        return self.contents.get("directory_name")

    def __str__(self) -> str:
        """Summarize the simulation from stored properties without file I/O."""
        def format_names(value: object) -> str:
            """Show available names even when a standalone record is incomplete."""
            if isinstance(value, str):
                return value
            if not isinstance(value, Sequence):
                return ""
            return ", ".join(name for name in value if isinstance(name, str))

        lines = [self.name]
        if self.directory_name is not None:
            lines.append(f"Directory: {self.files[0].parent}")
            if self.files[0].parent.name != self.directory_name:
                lines.append(f"Original directory: {self.directory_name}")
        for key, label in (
            ("n_atoms", "Atoms"),
            ("n_frames", "Frames"),
            ("selection", "Selection"),
            ("preparation", "Preparation"),
        ):
            if key in self.contents and self.contents[key] != "":
                lines.append(f"{label}: {self.contents[key]}")
        if self.directory_name is not None:
            fields = format_names(self.contents.get("user_fields"))
            lines.append("User fields: " + (fields or "None exported"))

        counts = self.contents.get("residue_counts")
        atom_names = self.contents.get("atom_names")
        if isinstance(counts, Mapping) and counts and isinstance(atom_names, Mapping):
            lines.append("Resname | Unique resids | Atom names")
            for resname in sorted(counts):
                names = format_names(atom_names.get(resname))
                lines.append(f"{resname} | {counts[resname]} | {names}")
        lines.extend(f"{key}: {value}" for key, value in self.metadata.items())
        return "\n".join(lines)

    @property
    def files(self) -> tuple[Path, ...]:
        """Return the ordered file references used to identify this record."""
        return self._files


class ReplicaSet:
    """Group records the user identifies as independent replicas of one system.

    Parameters
    ----------
    name : str
        Label for the shared simulation condition.
    replicas : iterable of SimulationRecord, optional
        Initial members in analysis order. An empty group is allowed.
        Records are shared by reference so their annotations stay current.

    Notes
    -----
    Two records referencing the same complete set of paths would count the
    same data twice. Replicas may share individual files, such as a topology.
    The user determines scientific comparability. Frame counts, contents,
    and annotations may differ.
    """

    def __init__(
        self, name: str, replicas: Iterable[SimulationRecord] = ()
    ) -> None:
        if not isinstance(name, str) or not name.strip():
            raise ValueError("A replica set requires a nonempty name.")
        self.name = name
        self._replicas: list[SimulationRecord] = []
        for record in replicas:
            self.add(record)

    @property
    def replicas(self) -> tuple[SimulationRecord, ...]:
        """Return members in insertion order as a read-only snapshot."""
        return tuple(self._replicas)

    def __iter__(self) -> Iterator[SimulationRecord]:
        return iter(self._replicas)

    def __len__(self) -> int:
        return len(self._replicas)

    def add(self, record: SimulationRecord) -> None:
        """Append a record, rejecting repeated datasets even under new labels."""
        if not isinstance(record, SimulationRecord):
            raise TypeError("Expected a SimulationRecord.")
        files = set(record.files)
        if any(files == set(member.files) for member in self):
            raise ValueError(f"{record.name!r} duplicates files in {self.name!r}.")
        self._replicas.append(record)

    def remove(self, record: SimulationRecord) -> None:
        """Remove the supplied record, raising ValueError if it is absent."""
        self._replicas.remove(record)

    def update_metadata(self, **fields: object) -> None:
        """Apply named annotations to every member, preserving other fields."""
        for record in self:
            record.metadata.update(fields)
