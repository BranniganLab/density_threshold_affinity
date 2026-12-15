"""Identify protein positions in DTA's Tcl coordinate files."""

from collections.abc import Iterable
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class ProteinLandmark:
    """One chain/occupancy position with a radius and an angle in degrees.

    Occupancy is a numeric string in the same form as the Tcl identifier.
    """

    chain_id: str
    occupancy: str
    radius: float
    theta: float

    @property
    def identifier(self) -> str:
        """Return the chain and occupancy as written by Tcl, such as A/1."""
        return f"{self.chain_id}/{self.occupancy}"


def parse_protein_landmarks(lines: Iterable[str]) -> list[ProteinLandmark]:
    """Read rows of repeated ``chain/occupancy: radius theta`` groups."""
    landmarks = []
    identifiers = set()
    for line_number, line in enumerate(lines, start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        tokens = line.split()
        if len(tokens) % 3:
            raise ValueError(f"Line {line_number}: expected groups of identifier, radius, and angle.")

        for label, radius, theta in zip(tokens[::3], tokens[1::3], tokens[2::3], strict=True):
            identifier = label.removesuffix(":")
            chain_id, separator, occupancy = identifier.partition("/")
            if not (label.endswith(":") and chain_id and separator and occupancy) or "/" in occupancy:
                raise ValueError(f"Line {line_number}: expected chain/occupancy:, got {label!r}.")
            if identifier in identifiers:
                raise ValueError(f"Line {line_number}: duplicate landmark {identifier!r}.")

            try:
                occupancy_value = float(occupancy)
            except ValueError as error:
                raise ValueError(f"Line {line_number}: occupancy in {identifier!r} must be numeric.") from error
            if not math.isfinite(occupancy_value):
                raise ValueError(f"Line {line_number}: occupancy in {identifier!r} must be finite.")

            try:
                radius, theta = float(radius), float(theta)
            except ValueError as error:
                raise ValueError(f"Line {line_number}: invalid coordinates for {identifier!r}.") from error
            if not (math.isfinite(radius) and radius >= 0 and math.isfinite(theta)):
                raise ValueError(
                    f"Line {line_number}: {identifier!r} needs a finite nonnegative radius and finite angle."
                )

            landmarks.append(ProteinLandmark(chain_id, occupancy, radius, theta))
            identifiers.add(identifier)
    return landmarks
