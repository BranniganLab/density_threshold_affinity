"""Extract observed lipid poses and rotate symmetry-related sites into register."""

from dataclasses import dataclass

import numpy as np
from .bead_selection import BeadSelection, selection_mask

from .simulation_data import SimulationData


@dataclass(frozen=True, eq=False)
class VisitorPoses:
    """Clustering inputs for one lipid species, in subunit then visitor-pair order.

    Attributes
    ----------
    coordinates : ndarray
        Original Cartesian coordinates in Å, shaped (poses, beads, 3).
    bead_names : tuple of str
        Bead order shared by all poses.
    visitor_pairs : ndarray
        Original VMD frame number and export-local molecule index for each pose.
    subunit_indices : ndarray
        Zero-based source subunit for each pose, in SymmetricSite order.
    symmetry : int
        Total number of subunits, including empty ones. One for a single site.
    """

    coordinates: np.ndarray
    bead_names: tuple[str, ...]
    visitor_pairs: np.ndarray
    subunit_indices: np.ndarray
    symmetry: int

    def aligned_coordinates(self, reference: int = 0) -> np.ndarray:
        """Return a copy rotated about the grid's z axis to a zero-based subunit.

        The default undoes the angular shift used to construct each symmetric
        site. The reference subunit and all z coordinates remain unchanged.
        This assumes a centered, aligned trajectory with whole molecules.
        """
        if (isinstance(reference, bool) or not isinstance(reference, (int, np.integer))
                or not 0 <= reference < self.symmetry):
            raise ValueError("reference must be a zero-based subunit index.")
        result = self.coordinates.astype(np.result_type(self.coordinates.dtype, np.float32))
        for subunit in range(self.symmetry):
            if subunit == reference:
                continue
            angle = (int(reference) - subunit) * 2 * np.pi / self.symmetry
            c, s = np.cos(angle), np.sin(angle)
            # Coordinates are row vectors. Rotate around the grid origin,
            # preserving each molecule's displacement within its site.
            mask = self.subunit_indices == subunit
            result[mask, :, :2] = result[mask, :, :2] @ np.array([[c, s], [-s, c]])
        return result


def extract_visitor_poses(data: SimulationData, pairs_by_site: tuple[np.ndarray, ...],
                          selection: BeadSelection | np.ndarray | None) -> dict[str, VisitorPoses]:
    """Gather coordinates from the exported rows of visiting molecules only."""
    molecules = data.molecule_indices
    if selection is not None:
        selection = selection_mask(data, selection)
        if selection.dtype.kind != "b" or selection.shape != molecules.shape:
            raise ValueError("Expected one boolean per exported atom.")
    pairs = np.concatenate(pairs_by_site)
    if not len(pairs):
        return {}
    subunits = np.repeat(np.arange(len(pairs_by_site)), [len(p) for p in pairs_by_site])
    frames = np.searchsorted(data.frame_indices, pairs[:, 0])
    if (np.any(frames >= len(data.frame_indices))
            or not np.array_equal(data.frame_indices[frames], pairs[:, 0])):
        raise ValueError("Visitor frames are missing from the supplied simulation.")

    # Build the atom lookup once, keeping the original order within each lipid.
    rows = np.arange(len(molecules)) if selection is None else np.flatnonzero(selection)
    rows = rows[np.argsort(molecules[rows], kind="stable")]
    offsets = np.bincount(molecules[rows], minlength=len(data.molecule_keys)).cumsum()
    offsets = np.insert(offsets, 0, 0)
    names = data.atom_properties["name"]
    by_species = {}
    for index in np.unique(pairs[:, 1]):
        beads = rows[offsets[index]:offsets[index + 1]]
        if beads.size:
            species, _ = data.molecule_keys[index]
            by_species.setdefault(species, {})[index] = beads

    results = {}
    for species, bead_rows in by_species.items():
        first = next(iter(bead_rows.values()))
        order = names[first]
        if any(not np.array_equal(names[beads], order) for beads in bead_rows.values()):
            raise ValueError(f"Inconsistent bead names or order among {species} visitors.")
        # Repeated visits reuse the same row lookup, even for a strided export.
        indices = np.fromiter(bead_rows, dtype=np.intp)
        keep = np.isin(pairs[:, 1], indices)
        lookup = np.searchsorted(indices, pairs[keep, 1])
        atom_rows = np.stack(list(bead_rows.values()))[lookup]
        xyz = data.coordinates[frames[keep, None], atom_rows]
        results[species] = VisitorPoses(
            xyz, tuple(order.tolist()), pairs[keep], subunits[keep], len(pairs_by_site)
        )
    return results
