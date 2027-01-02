#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 11 09:44:53 2024.

@author: js2746
"""
from typing import Literal
from pathlib import Path
from collections import namedtuple
from collections.abc import Sequence
import numpy as np
from .bead_selection import Selection, selection_mask
from dta.utils import validate_path, evenly_divided_quotient
from dta.bin_logic import BinAssignments, PolarBinGrid
from dta.simulation_data import SimulationData
from dta.leaflets import LeafletAssignments, leaflet_source

SysInfo = namedtuple('SysInfo', ['NL', 'NB', 'BoxArea', 'ExpBeadDensity', 'DrDtheta'])


def parse_tcl_dat_file(filepath: str | Path, bulk: bool) -> tuple[np.ndarray, PolarBinGrid, namedtuple]:
    """
    Extract bin counts and bin dimensions from a TCL output .dat file.

    Parameters
    ----------
    filepath : Path or str
        The path to the TCL .dat or .out output file.
    bulk : boolean
        If True, assume output is from do_get_counts. If False, assume
        output is from polarDensityBin.

    Returns
    -------
    counts : ndarray
        If bulk is True, return a 1D ndarray. If bulk is False, return a 3D
        ndarray of integer counts. Dimension 0 is time, dimension 1 is r and
        dimension 2 is theta. IE the count for the 4th radial bin and 12th
        theta bin on the 33rd frame of the trajectory would be counts[32, 3, 11].
    grid : PolarBinGrid or None
        If bulk is True, return None. If bulk is False, return the PolarBinGrid
        object pertaining to this system.
    system_info : namedtuple or None
        The information taken from the header row of the .dat file specified in
        filepath. If bulk is True, returns None.

    """
    filepath = validate_path(filepath, file=True)
    assert (filepath.suffixes[-1] == '.dat') or (filepath.suffixes[-1] == '.out'), "You must provide the .dat or .out file output from VMD."
    if bulk:
        return np.loadtxt(filepath).astype(int).flatten(), None, None
    unrolled_data = np.loadtxt(filepath, skiprows=1, ndmin=2)
    system_info = _parse_system_info(np.loadtxt(filepath, comments=None, max_rows=1, delimiter=',', dtype=str))
    grid = _create_grid_from_dat_file(unrolled_data)
    counts = _package_counts(unrolled_data, grid)
    return counts, grid, system_info


def load_replica_counts(
    root_path: str | Path,
    replicas_list: list[str],
    system_name: str,
    leaflet_id: Literal[1, 2],
    avg: bool = False
) -> list[np.ndarray]:
    """
    Load the counts from all replicas of a single system. Return them as a list.

    Parameters
    ----------
    root_path : str or Path
        The path to directory containing your replica subdirectories.
    replicas_list : list
        The list of replica subdirectory names.
    system_name : str
        The file stem for your PolarDensityBin outputs.
    leaflet_id : int
        Which leaflet your Site is in. 1=outer and 2=inner.
    avg : bool
        If True, load the average density file. If False (default), load the \
        individual frame counts.

    Returns
    -------
    list of ndarrays.

    """
    assert leaflet_id in [1, 2], "leaflet_id must be 1 (outer) or 2 (inner)."
    assert isinstance(root_path, (str, Path)), "root_path must be a str or Path."
    if isinstance(root_path, str):
        root_path = Path(root_path)
    assert root_path.exists(), f"could not find root_path {root_path}"
    assert isinstance(replicas_list, list), "replicas_list must be a list."
    assert (len(replicas_list) > 1), "Less than 2 replicas found."
    replica_counts_list = []
    leaflet = {1: "upp", 2: "low"}
    for rep in replicas_list:
        if avg:
            fname = root_path.joinpath(rep, f"{system_name}.{leaflet[leaflet_id]}.avg.dat")
        else:
            fname = root_path.joinpath(rep, f"{system_name}.{leaflet[leaflet_id]}.dat")
        assert fname.is_file(), f"could not find file {fname}"
        counts, _, _ = parse_tcl_dat_file(fname, bulk=False)
        replica_counts_list.append(counts)
    return replica_counts_list


def calculate_expected_density(
    data: SimulationData,
    leaflet_id: Literal[1, 2],
    selection: Selection | None = None,
    *, leaflets: LeafletAssignments | None = None,
) -> float:
    """Estimate whole-leaflet bead density in beads per square angstrom.

    Parameters
    ----------
    data : SimulationData
        Source trajectory. The final
        exported frame must contain assignments for the full bead selection.
    leaflet_id : int
        1 for outer (user2 = +1), 2 for inner (user2 = -1).
    selection : BeadSelection, sequence of BeadSelection, or ndarray, optional
        Criteria or boolean mask over exported atoms, before leaflet or radial filtering.
        Defaults to all exported atoms.
    leaflets : LeafletAssignments, optional
        Python assignments. Defaults to the exported user2 field.

    Returns
    -------
    float
        Final leaflet bead count divided by the product of mean box lengths
        a and b. Matching Tcl requires exporting the final analysis frame and
        the same frames used for its box averages.
    """
    if leaflet_id not in (1, 2):
        raise ValueError("Expected leaflet_id 1 (outer) or 2 (inner).")
    if selection is None:
        selection = np.ones(data.coordinates.shape[1], dtype=bool)
    selection = selection_mask(data, selection)
    if selection.dtype.kind != "b" or selection.shape != (data.coordinates.shape[1],):
        raise ValueError("Expected one boolean per exported atom.")
    labels, columns = leaflet_source(data, leaflets, selection)
    final = labels[-1, columns[selection]]
    if not np.all((final == 1) | (final == -1)):
        raise ValueError("Every selected bead needs a final-frame leaflet sign of +1 or -1.")

    lengths = data.box_lengths[:, :2]
    if not np.all(np.isfinite(lengths) & (lengths > 0)):
        raise ValueError("Expected positive finite box lengths a and b.")
    a, b = lengths.mean(axis=0, dtype=np.float64)
    sign = 1 if leaflet_id == 1 else -1
    return float(np.count_nonzero(final == sign) / (a * b))


def calculate_density(avg_counts: np.ndarray, grid: PolarBinGrid) -> np.ndarray:
    """
    Calculate the average bead density in each bin.

    Parameters
    ----------
    avg_counts : ndarray
        2D array of average bead counts per bin in simulation. [r,theta] format.
    grid : PolarBinGrid
        The PolarBinGrid object corresponding to this system.

    Returns
    -------
    density : ndarray
        The average bead density in each bin.

    """
    if not isinstance(avg_counts, np.ndarray):
        raise TypeError("avg_counts must be an ndarray")
    if len(avg_counts.shape) != 2:
        raise ValueError("avg_counts must be a 2D array.")
    if not isinstance(grid, PolarBinGrid):
        raise TypeError("grid must be a PolarBinGrid.")
    if avg_counts.shape != (grid.r.n_bins, grid.theta.n_bins):
        raise ValueError(f"Shape mismatch. {avg_counts.shape} != {(grid.r.n_bins, grid.theta.n_bins)}.")
    density = avg_counts / grid.bin_areas
    return density


def calculate_density_enrichment(density: np.ndarray, expected_density: float) -> np.ndarray:
    """
    Divide the average bead densities in each bin by the expected bead density \
    to calculate an enrichment score.

    Parameters
    ----------
    density : ndarray
        2D array of average bead density values.
    expected_density : float
        The expected bead density; output from polarDensityBin.

    Returns
    -------
    ndarray
        Array of same shape as density containing density enrichment scores.

    """
    assert isinstance(density, np.ndarray), "density must be a numpy array."
    assert len(density.shape) == 2, "density must be a 2d array."
    assert isinstance(expected_density, (float, int)), "expected_density must be a scalar."
    return density / expected_density


class DensityResult:
    """Bead counts and density maps for one selection in one leaflet.

    Parameters
    ----------
    data : SimulationData
        Source trajectory used for binning.
    assignments : BinAssignments
        Bins calculated from this trajectory, possibly for a subset of atoms.
    selection : BeadSelection, sequence of BeadSelection, or ndarray or None
        Criteria or mask in exported order. Every selected atom must have
        been assigned. Pass None to use all atoms in the assignments.
    leaflet_id : int
        1 for outer or 2 for inner.
    leaflets : LeafletAssignments, optional
        Reusable Python assignments. Defaults to the exported user2 field.

    Attributes
    ----------
    grid : PolarBinGrid
        Geometry shared by counts and maps.
    counts : ndarray
        Counts in (frame, radial bin, angular bin) order.
    expected_density : float
        Whole-leaflet bead density in beads per square angstrom.
    record, selection, leaflet_id
        Source record, exported atom mask and leaflet ID. All three are
        None for Tcl files, which do not reliably encode this information.
    """

    def __init__(self, data: SimulationData, assignments: BinAssignments,
                 selection: Selection | None, leaflet_id: Literal[1, 2], *,
                 leaflets: LeafletAssignments | None = None):
        rows = assignments.atom_indices
        frames, atoms = data.coordinates.shape[:2]
        if assignments.bin_ids.shape[0] != frames or np.any(rows >= atoms):
            raise ValueError("Assignments must match the simulation frames and atom rows.")
        if selection is None:
            selection = np.zeros(atoms, dtype=bool)
            selection[rows] = True
        else:
            selection = selection_mask(data, selection).copy()
        expected = calculate_expected_density(data, leaflet_id, selection, leaflets=leaflets)
        selected = selection[rows]
        if np.count_nonzero(selected) != np.count_nonzero(selection):
            raise ValueError("Assignments must cover every selected atom.")

        sign = 1 if leaflet_id == 1 else -1
        # Gather one frame at a time to avoid copying the full user2 trajectory.
        membership = np.empty(assignments.bin_ids.shape, dtype=bool)
        labels, columns = leaflet_source(data, leaflets, selection)
        selected_columns = columns[rows[selected]]
        membership.fill(False)
        for frame, signs in enumerate(labels):
            membership[frame, selected] = signs[selected_columns] == sign
        counts = assignments.calculate_binned_counts(membership)
        self._initialize(assignments.grid, counts, expected)
        self.leaflets = leaflets
        self.record = data.record
        self.selection = selection
        self.leaflet_id = leaflet_id

    @classmethod
    def from_dat_file(cls, filepath: str | Path) -> "DensityResult":
        """Read polarDensityBin output. Averaged files supply a single count map."""
        counts, grid, info = parse_tcl_dat_file(filepath, bulk=False)
        result = cls.__new__(cls)
        result._initialize(grid, counts, info.ExpBeadDensity)
        result.leaflets = None
        result.record = result.selection = result.leaflet_id = None
        return result

    def _initialize(self, grid: PolarBinGrid, counts: np.ndarray, expected: float):
        """Validate and store the observations shared by both input paths."""
        if counts.ndim != 3 or not len(counts) or counts.shape[1:] != (grid.r.n_bins, grid.theta.n_bins):
            raise ValueError("Expected at least one count map matching the grid.")
        if not np.isfinite(counts).all() or np.any(counts < 0):
            raise ValueError("Counts must be finite and nonnegative.")
        if not np.isfinite(expected) or expected < 0:
            raise ValueError("Expected density must be finite and nonnegative.")
        self.grid = grid
        self.counts = counts
        self.expected_density = expected

    @property
    def mean_counts(self) -> np.ndarray:
        """Time-averaged bead count in each bin."""
        return self.counts.mean(axis=0)

    @property
    def density(self) -> np.ndarray:
        """Time-averaged bead density in each bin in beads per square angstrom."""
        return calculate_density(self.mean_counts, self.grid)

    @property
    def enrichment(self) -> np.ndarray:
        """Density relative to the whole leaflet, defined for positive baselines."""
        if self.expected_density == 0:
            message = "Enrichment is undefined for zero expected density."
            if self.record is None and self.counts.any():
                message += (" Tcl writes expected density to five decimal places,"
                            " so a positive value may have rounded to zero.")
            raise ValueError(message)
        return calculate_density_enrichment(self.density, self.expected_density)


def aggregate_density_maps(
    results: Sequence[DensityResult | str | Path] | None = None,
    *,
    quantity: Literal["enrichment", "density"] = "enrichment",
    file_paths: list[str | Path] | None = None,
) -> tuple[np.ndarray, PolarBinGrid]:
    """Average maps with equal weight per replica, regardless of trajectory length.

    Parameters
    ----------
    results : sequence of DensityResult, str or Path
        One result per replica on a common grid. Tcl count file paths are
        loaded with DensityResult.from_dat_file.
    quantity : {"enrichment", "density"}, optional
        Average each replica's density over its own frames. For enrichment
        (the default), divide each map by its own expected density before
        averaging across replicas.
    file_paths : list of str or Path, optional
        Existing keyword for Tcl inputs. Supply either results or file_paths.

    Returns
    -------
    average_map : ndarray
        The mean map in [radius, angle] order.
    grid : PolarBinGrid
        The common grid shared by the replicas.
    """
    if quantity not in ("enrichment", "density"):
        raise ValueError("quantity must be 'enrichment' or 'density'.")
    if file_paths is not None:
        if results is not None:
            raise TypeError("Supply either results or file_paths, not both.")
        results = file_paths
    if not isinstance(results, Sequence) or isinstance(results, (str, bytes)):
        raise TypeError("Expected a sequence of DensityResult objects or Tcl paths.")
    if not results:
        raise ValueError("At least one density result is required.")

    maps = []
    grid = None
    for result in results:
        if isinstance(result, (str, Path)):
            result = DensityResult.from_dat_file(result)
        if not isinstance(result, DensityResult):
            raise TypeError("Each replica must be a DensityResult or a Tcl path.")
        if grid is None:
            grid = result.grid
        elif result.grid != grid:
            raise ValueError("All replicas must use the same polar grid.")
        maps.append(result.enrichment if quantity == "enrichment" else result.density)

    return np.nanmean(np.stack(maps), axis=0), grid


# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%  UTIL FUNCTIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%% #


def _parse_system_info(dat_file_header: list[str]) -> SysInfo:
    """
    Turn the list of strings from the .dat file header into a namedtuple with \
    useable float values.

    Parameters
    ----------
    dat_file_header : list
        The header line of the .dat file output by polarDensityBin, saved as a \
        list of strings.

    Returns
    -------
    sysInfo : namedtuple
        Namedtuple containing system information output by polarDensityBin.

    """
    # this is done for backwards-compatibility with a discontinued feature
    if len(dat_file_header) == 6:
        NL, NB, BoxArea, ExpBeadDensity, _, DrDtheta = dat_file_header
    elif len(dat_file_header) == 5:
        NL, NB, BoxArea, ExpBeadDensity, DrDtheta = dat_file_header
    else:
        raise ValueError("The header in your .dat file has an unexpected number of entries.")
    NL = _isolate_number_from_header_string(NL)
    NB = _isolate_number_from_header_string(NB)
    BoxArea = _isolate_number_from_header_string(BoxArea)
    ExpBeadDensity = _isolate_number_from_header_string(ExpBeadDensity)
    DrDtheta = _isolate_number_from_header_string(DrDtheta)
    sysInfo = SysInfo(NL, NB, BoxArea, ExpBeadDensity, DrDtheta)
    return sysInfo


def _isolate_number_from_header_string(string: str) -> float:
    """
    Return the number following the colon in the input string. \
    Example: 'sample header info : 185.72 sample units' should return 185.72.

    Parameters
    ----------
    string : str
        A string from the header of the .dat file output by polarDensityBin.

    Returns
    -------
    float
        The number following the colon in the input string.

    """
    right_side = string.split(':')[1].strip()
    if "/" in right_side:
        # Expected bead density has a division symbol in it
        return float(right_side.split('/')[0])
    return float(right_side.split()[0])


def _create_grid_from_dat_file(dat_file_contents: np.ndarray) -> PolarBinGrid:
    """
    Calculate correct lattice dimensions and create PolarBinGrid object from file.

    Parameters
    ----------
    dat_file_contents : ndarray
        The data from the .dat file output by polarDensityBin, minus its header row.

    Returns
    -------
    grid : PolarBinGrid
        Contains r_min, r_max, n_r, and n_theta.

    """
    r_min = dat_file_contents[0, 0]
    d_r = dat_file_contents[0, 1] - r_min
    r_max = np.max(dat_file_contents[:, 1])
    n_r = evenly_divided_quotient((r_max - r_min), d_r)
    d_theta_degrees = dat_file_contents[0, 2]
    n_theta = evenly_divided_quotient(360, d_theta_degrees)
    grid = PolarBinGrid(r_min, r_max, int(n_r), int(n_theta))
    return grid


def _package_counts(unrolled_data: np.ndarray, grid: PolarBinGrid) -> np.ndarray:
    """
    Package the unrolled data into a 3d array in [time, r, theta] format.

    Parameters
    ----------
    unrolled_data : ndarray
        2d array output from polarDensityBin, minus header row.
    grid : PolarBinGrid
        Contains bin dimensions and number of frames.

    Returns
    -------
    counts : ndarray
        3d array of counts in [time, r, theta] format.

    """
    n_rows = unrolled_data.shape[0]
    if n_rows % grid.r.n_bins != 0:
        raise ValueError(f"Expected rows to be divisible by {grid.r.n_bins} radial bins, got {n_rows}.")
    nframes = n_rows // grid.r.n_bins

    # chop off columns containing metadata
    unrolled_counts = unrolled_data[:, 3:]
    if unrolled_counts.shape[1] != grid.theta.n_bins:
        if (unrolled_counts.shape[1] == grid.theta.n_bins + 1) and ((unrolled_counts[:, -1] == 0).all()):
            # backwards compatibility for off-by-one grid generation in previous dta version
            unrolled_counts = unrolled_counts[:, :-1]
        else:
            raise ValueError(f"Expected {grid.theta.n_bins} theta columns, got {unrolled_counts.shape[1]}.")

    # 'sideways' because it is in [r, time, theta] format at first
    sideways_counts = np.zeros((grid.r.n_bins, nframes, grid.theta.n_bins))
    for i in range(grid.r.n_bins):
        sideways_counts[i, :, :] = unrolled_counts[(nframes * i):(nframes * (i + 1)), :]

    # swap axes to put it in [time, r, theta] format
    counts = np.swapaxes(sideways_counts, 0, 1)

    return counts
