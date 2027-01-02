"""Reusable site geometry and selection-specific occupancy measurements."""
from __future__ import annotations
from pathlib import Path
from typing import TYPE_CHECKING, Literal
import numpy as np
from .bead_selection import Selection
from dta.utils import calculate_hist_mode, calculate_hist_mean, calculate_dG, aggregate_site_counts_histograms
from dta.bin_logic import PolarBinGrid, BinAddress, BinAssignments
from dta.simulation_data import SimulationData
from dta.density import DensityResult
from dta.leaflets import leaflet_source
from dta.bulk import BulkOccupancy
from dta.visitor_poses import VisitorPoses, extract_visitor_poses


if TYPE_CHECKING:
    from dta.SymmetricSite import SymmetricSite


class Site:
    """A named region on a polar grid in the outer (1) or inner (2) leaflet.

    Assign bin_coords to define the region. Reuse the same definition for
    different selections by creating a SiteOccupancy for each measurement.
    """

    def __init__(self, name: str, grid: PolarBinGrid, leaflet_id: Literal[1, 2]):
        self.name = name
        if not isinstance(grid, PolarBinGrid):
            raise TypeError("grid must be a PolarBinGrid object.")
        self.grid = grid
        if leaflet_id not in [1, 2]:
            raise ValueError("leaflet_id must be 1 or 2 (1 for outer leaflet or 2 for inner leaflet)")
        self.leaflet_id = leaflet_id
        self._bin_coords = None

    @property
    def bin_coords(self) -> frozenset[BinAddress] | None:
        """
        Return the bins defining this Site.

        The returned collection is immutable. Assign a new collection to
        ``bin_coords`` to change the Site definition.

        Returns
        -------
        frozenset of BinAddress
            The bins that belong to this site in (r, theta) format. e.g. \
            [(2, 10), (2, 11), (2, 12)] would correspond to the 11th, 12th, and \
            13th theta bins (starting at theta=0) in the 3rd radial bin from \
            the origin. Bin coordinates are zero-indexed by convention.

        """
        return self._bin_coords

    @bin_coords.setter
    def bin_coords(
        self,
        bin_addresses: (
            list[BinAddress]
            | tuple[BinAddress, ...]
            | set[BinAddress]
            | frozenset[BinAddress]
        )
    ) -> None:
        """
        Validate and replace the bins defining this Site.

        Parameters
        ----------
        bin_addresses : list, tuple, set, or frozenset of BinAddress
            The bins that belong to this site in (r, theta) format. e.g.
            [(2, 10), (2, 11), (2, 12)] would correspond to the 11th, 12th, and
            13th theta bins (starting at theta=0) in the 3rd radial bin from
            the origin. Bin coordinates are zero-indexed by convention.

        Returns
        -------
        None.

        """
        if not isinstance(bin_addresses, (list, tuple, set, frozenset)):
            raise TypeError("bin_addresses must be provided as a list, tuple, set, or frozenset")
        if not bin_addresses:
            raise ValueError("bin_addresses cannot be empty.")
        validated = set()
        for item in bin_addresses:
            address = item if isinstance(item, BinAddress) else BinAddress(*item)
            if not 0 <= address.r_index < self.grid.r.n_bins:
                raise IndexError(
                    f"Radial bin {address.r_index} out of range."
                )
            if not 0 <= address.theta_index < self.grid.theta.n_bins:
                raise IndexError(
                    f"Angular bin {address.theta_index} out of range."
                )
            validated.add(address)

        self._bin_coords = frozenset(validated)

    def copy(self, new_name: str) -> Site:
        """Return a copy of this site under a new name."""
        copy = Site(new_name, self.grid, self.leaflet_id)
        if self.bin_coords is not None:
            copy.bin_coords = self.bin_coords
        return copy

    def calculate_geometric_area(self) -> float:
        """
        Calculate the geometric area of the site.

        Returns
        -------
        float
            The geometric area of the site in square Angstroms.

        """
        area = 0.0
        for bin_address in self.bin_coords:
            area += self.grid.calc_bin_area(bin_address)
        return area


class _OccupancyStatistics:
    """Statistics shared by individual measurements and pooled observations."""

    def __init__(self, temperature: float | None):
        if temperature is not None:
            if not np.isfinite(temperature):
                raise ValueError("temperature must be finite.")
            if temperature <= 0:
                raise ValueError("temperature must be positive.")
        self.temperature = temperature
        self._occupancies = ()
        self._bulk_counts_histogram = None
        self._site_counts_histogram = None

    @property
    def occupancies(self) -> tuple[SiteOccupancy, ...]:
        """Subunit or replica measurements in order, empty for a single site."""
        return self._occupancies

    @property
    def site_counts_histogram(self) -> np.ndarray:
        """Frequency of each bead count, pooling observations across members."""
        if self.occupancies:
            return aggregate_site_counts_histograms(self.occupancies)
        return self._site_counts_histogram

    @property
    def bulk_counts_histogram(self) -> np.ndarray | None:
        """Reference distribution shared by all members, without pooling copies."""
        if not self.occupancies:
            return self._bulk_counts_histogram
        reference = self.occupancies[0].bulk_counts_histogram
        if any(not np.array_equal(item.bulk_counts_histogram, reference)
               for item in self.occupancies[1:]):
            raise ValueError("All occupancies must use the same bulk histogram.")
        return reference

    @property
    def n_peak(self) -> int:
        """Mode of the reference distribution."""
        if self.bulk_counts_histogram is None:
            raise AttributeError("You need to update the bulk counts histogram first.")
        return calculate_hist_mode(self.bulk_counts_histogram)

    @property
    def dG(self) -> float:
        """Binding affinity in kcal/mol, corrected by the bulk reference."""
        if self.bulk_counts_histogram is None:
            raise RuntimeError("You need to update the bulk counts histogram before calculating dG.")
        if self.temperature is None:
            raise RuntimeError("A temperature in K is required to calculate dG.")
        peak = self.n_peak
        site = calculate_dG(self.site_counts_histogram, peak, self.temperature)
        bulk = calculate_dG(self.bulk_counts_histogram, peak, self.temperature)
        return site - bulk

    @property
    def dG_std(self) -> float:
        """Sample standard deviation across immediate subunits or replicas."""
        if not self.occupancies:
            raise ValueError("A single site has no subunit or replica distribution.")
        return np.std([item.dG for item in self.occupancies], ddof=1)

    def update_bulk_counts_histogram(self, counts_data: np.ndarray | BulkOccupancy) -> None:
        """Share a BulkOccupancy histogram or histogram raw 1D counts for each member."""
        if self.occupancies:
            for item in self.occupancies:
                item.update_bulk_counts_histogram(counts_data)
        elif isinstance(counts_data, BulkOccupancy):
            self._bulk_counts_histogram = counts_data.counts_histogram
        else:
            counts = self._validate_counts_data(counts_data, expected_ndim=1)
            self._bulk_counts_histogram = np.bincount(counts)

    def predict_accessible_area(self, bulk_area: float, mode: bool = True) -> float:
        """Scale the bulk area by the ratio of site and bulk modes or means."""
        statistic = calculate_hist_mode if mode else calculate_hist_mean
        return bulk_area * (statistic(self.site_counts_histogram) / statistic(self.bulk_counts_histogram))

    @staticmethod
    def _validate_counts_data(
        counts_data: np.ndarray,
        expected_ndim: int,
    ) -> np.ndarray:
        """
        Validate and normalize frame-resolved molecular count data.

        Confirm that ``counts_data`` is a NumPy array with the dimensionality
        required by the calling histogram-update method. The array must have a
        real numeric dtype and contain only finite, integer-valued,
        non-negative values. Integer-valued floating-point arrays, such as
        ``[0.0, 1.0, 2.0]``, are accepted because some input parsers represent
        discrete counts as floats. Fractional values are rejected rather than
        silently truncated.

        After validation, return a new array containing the same values cast
        to NumPy's default integer dtype. The returned array is suitable for
        indexing operations and for use with ``numpy.bincount``; the input
        array is not modified.

        Parameters
        ----------
        counts_data : numpy.ndarray
            Frame-resolved count data to validate. Bulk counts are expected to
            be one-dimensional. Site counts can cover selected bins (2D)
            or a complete polar grid (3D).
        expected_ndim : int
            Number of dimensions required by the calling method.

        Returns
        -------
        numpy.ndarray
            A newly allocated integer array with the same shape and count
            values as ``counts_data``.

        Raises
        ------
        TypeError
            If ``counts_data`` is not a NumPy array or does not have a real
            numeric dtype.
        ValueError
            If the array has the wrong number of dimensions or contains NaN,
            infinity, fractional values, or negative counts.
        """
        if not isinstance(counts_data, np.ndarray):
            raise TypeError(
                "counts_data must be provided as a NumPy ndarray."
            )

        if counts_data.ndim != expected_ndim:
            raise ValueError(
                f"counts_data must be {expected_ndim}D; "
                f"received shape {counts_data.shape}."
            )

        if counts_data.shape[0] == 0:
            raise ValueError("counts_data must include at least one frame.")

        if (
            not np.issubdtype(counts_data.dtype, np.number)
            or np.issubdtype(counts_data.dtype, np.complexfloating)
        ):
            raise TypeError(
                "counts_data must contain real numeric values; "
                f"received dtype {counts_data.dtype}."
            )

        if not np.all(np.isfinite(counts_data)):
            raise ValueError(
                "counts_data must contain only finite values."
            )

        if not np.all(counts_data == np.floor(counts_data)):
            raise ValueError(
                "counts_data must contain integer-valued counts."
            )

        if np.any(counts_data < 0):
            raise ValueError(
                "counts_data cannot contain negative counts."
            )

        max_supported_count = np.iinfo(np.intp).max

        if np.any(counts_data > max_supported_count):
            raise ValueError(
                "counts_data contains values too large for this platform; "
                f"the maximum supported count is {max_supported_count}."
            )

        return counts_data.astype(np.intp)


class SiteOccupancy(_OccupancyStatistics):
    """Measure one bead selection in a snapshot of a site or symmetric sites.

    Parameters
    ----------
    site : Site or SymmetricSite
        Defined bins. Later edits to the definition leave measurements intact.
    density_result : DensityResult or ndarray
        Frame-resolved counts on the same grid and leaflet. Raw counts must
        have shape (frames, radial bins, angular bins) and carry no provenance.
    temperature : float, optional
        Temperature in kelvin, required for dG only.

    Attributes
    ----------
    site_counts_over_time : ndarray or tuple of ndarray
        Counts by frame, kept separate for each symmetric subunit.
    occupancies : tuple of SiteOccupancy
        Individual subunit observations in rotation order for symmetric sites.
    record, selection, expected_density
        Simulation, selected beads and baseline when available. Supply bulk
        counts separately with update_bulk_counts_histogram.
    visitor_pairs : ndarray or None
        After identify_visitors, one (VMD frame number, molecule index) row
        per molecule present per frame. None until tracking is requested.
    unique_visitors : tuple or None
        Distinct (resname, resid) keys across all frames. For symmetric sites
        both visitor attributes are tuples in subunit order.
    """

    def __init__(self, site: Site | SymmetricSite, density_result: DensityResult | np.ndarray,
                 *, temperature: float | None = None):
        from dta.SymmetricSite import SymmetricSite

        if not isinstance(site, (Site, SymmetricSite)):
            raise TypeError("Expected a Site or SymmetricSite.")
        if not site.bin_coords:
            raise ValueError("Define site bin_coords before measuring occupancy.")
        super().__init__(temperature)
        self.name = site.name
        self.grid = site.grid
        self.leaflet_id = site.leaflet_id
        self.bin_coords = site.bin_coords
        self.record = self.selection = self.expected_density = self.leaflets = None
        self.visitor_pairs = None
        self.unique_visitors = None
        if isinstance(density_result, DensityResult):
            if site.grid != density_result.grid:
                raise ValueError("Site and density result must use the same grid.")
            if density_result.leaflet_id not in (None, site.leaflet_id):
                raise ValueError("Site and density result must use the same leaflet.")
            self.leaflets = density_result.leaflets
            self.record = density_result.record
            if density_result.selection is not None:
                self.selection = density_result.selection.copy()
                self.selection.setflags(write=False)
            self.expected_density = density_result.expected_density
            counts = density_result.counts
        else:
            counts = density_result

        if isinstance(site, SymmetricSite):
            self._occupancies = tuple(SiteOccupancy(member, density_result, temperature=temperature)
                                      for member in site)
            self.site_counts_over_time = tuple(item.site_counts_over_time for item in self.occupancies)
            return

        if not isinstance(counts, np.ndarray):
            raise TypeError("counts_data must be provided as a NumPy ndarray.")
        if counts.ndim != 3:
            raise ValueError("counts_data must be 3D.")
        if counts.shape[1:] != (self.grid.r.n_bins, self.grid.theta.n_bins):
            raise ValueError("counts_data is the wrong shape for this lattice.")
        radial, angular = zip(*self.bin_coords)
        selected = self._validate_counts_data(counts[:, radial, angular], expected_ndim=2)
        self.site_counts_over_time = selected.sum(axis=1)
        self.site_counts_over_time.setflags(write=False)
        self._site_counts_histogram = np.bincount(self.site_counts_over_time)

    def to_dat_file(self, filepath: str | Path) -> None:
        """Write integer bead counts, replacing any existing file.

        Columns follow frame order. A single site occupies one row and a
        symmetric site has one row per subunit in rotation order.
        """
        np.savetxt(filepath, np.atleast_2d(self.site_counts_over_time), fmt="%d")

    def identify_visitors(self, data: SimulationData, assignments: BinAssignments) -> None:
        """Record molecular membership using the original density inputs.

        A molecule visits a site on a frame if any selected bead in the
        measured leaflet occupies a site bin. Count the molecule once per
        frame and subunit, even if its beads span several bins. Re-entry
        produces additional frame observations but no new unique visitor.

        Parameters
        ----------
        data : SimulationData
            The original export. Python leaflet assignments are reused when supplied.
        assignments : BinAssignments
            Bins for that trajectory covering every selected bead.

        Raises
        ------
        ValueError
            If the occupancy lacks coordinate provenance, the inputs are
            incompatible, or they do not reproduce the measured bead counts.
        """
        if self.record is None or self.selection is None:
            raise ValueError("Visitor tracking requires a coordinate-based DensityResult.")
        if data.record.files != self.record.files or assignments.grid != self.grid:
            raise ValueError("Use the same simulation and grid as the occupancy.")
        rows = assignments.atom_indices
        frames, atoms = data.coordinates.shape[:2]
        sites = self.occupancies or (self,)
        if (data.frame_indices.shape != (frames,) or assignments.bin_ids.shape[0] != frames
                or len(sites[0].site_counts_over_time) != frames):
            raise ValueError("Frame counts must match the occupancy.")
        if self.selection.shape != (atoms,) or np.any(rows >= atoms):
            raise ValueError("Atom rows must match the occupancy.")
        columns = np.flatnonzero(self.selection[rows])
        if columns.size != np.count_nonzero(self.selection):
            raise ValueError("Assignments must cover every selected atom.")
        rows = rows[columns]
        labels, atom_columns = leaflet_source(data, self.leaflets, self.selection)
        label_columns = atom_columns[rows]
        molecules = data.molecule_indices[rows]
        sign = 1 if self.leaflet_id == 1 else -1

        # Symmetric sites are disjoint. The last entry maps out-of-grid ID -1
        # to no site, so each frame needs only one pass over selected beads.
        owner = np.full(self.grid.n_bins + 1, -1, dtype=np.intp)
        for index, site in enumerate(sites):
            owner[[self.grid.bin_id(address) for address in site.bin_coords]] = index

        observations = [[] for _ in sites]
        for frame, ids in enumerate(assignments.bin_ids):
            membership = owner[ids[columns]]
            inside = (membership >= 0) & (labels[frame, label_columns] == sign)
            subunits = membership[inside]
            visitors = molecules[inside]
            for index, site in enumerate(sites):
                hits = visitors[subunits == index]
                if hits.size != site.site_counts_over_time[frame]:
                    raise ValueError(f"Visitor inputs disagree with bead counts at frame {data.frame_indices[frame]}.")
                if hits.size:
                    unique = np.unique(hits)
                    numbers = np.full(unique.size, data.frame_indices[frame], dtype=np.int64)
                    observations[index].append(np.column_stack((numbers, unique)))

        # Publish only after every frame agrees with the original measurement.
        for site, blocks in zip(sites, observations, strict=True):
            pairs = np.concatenate(blocks) if blocks else np.empty((0, 2), dtype=np.int64)
            pairs.setflags(write=False)
            site.visitor_pairs = pairs
            site.unique_visitors = tuple(data.molecule_keys[i] for i in np.unique(pairs[:, 1]))
        if self.occupancies:
            self.visitor_pairs = tuple(site.visitor_pairs for site in sites)
            self.unique_visitors = tuple(site.unique_visitors for site in sites)

    def get_visitor_coordinates(self, data: SimulationData,
                                selection: Selection | None = None) -> dict[str, VisitorPoses]:
        """Extract one pose per observed molecule and frame, grouped by resname.

        Call identify_visitors first. By default, retrieve every exported bead
        of each visitor, including beads outside the site. An optional
        BeadSelection, sequence of criteria, or boolean mask restricts only the coordinates retrieved.
        Molecules with no selected beads are omitted. An empty site returns {}.

        For symmetric sites, poses follow subunit order, then visitor_pairs
        order within each subunit. Use VisitorPoses.aligned_coordinates to
        bring them into a common orientation before clustering.
        """
        sites = self.occupancies or (self,)
        if any(site.visitor_pairs is None for site in sites):
            raise RuntimeError("Call identify_visitors before extracting coordinates.")
        if data.record.files != self.record.files:
            raise ValueError("Use the same simulation as the occupancy.")
        return extract_visitor_poses(data, tuple(site.visitor_pairs for site in sites), selection)
