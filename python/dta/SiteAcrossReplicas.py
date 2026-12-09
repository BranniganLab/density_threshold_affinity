#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jan 27 17:20:36 2025.

@author: js2746
"""
from dataclasses import replace

import numpy as np
from dta.count_traces import CountTrace, SubunitMode
from dta.Site import Site
from dta.SymmetricSite import SymmetricSite
from dta.utils import calculate_hist_mode, calculate_hist_mean, calculate_dG, aggregate_site_counts_histograms, check_bulk_counts_histogram


class SiteAcrossReplicas:
    """
    An aggregation of a single binding site across multiple replicas. 

    User defines the base_site SymmetricSite and/or Site object first (including
    setting the bin_coords!) and then provides it to the Site_Across_Replicas
    constructor.

    Attributes
    ----------
    name: str
        A user-generated name for this site. Inherits from base_site.
    temperature : float
        The temperature of your system in K. Inherits from base_site.
    grid : PolarBinGrid
        Contains lattice information. Inherits from base_site.

    Calculated Properties
    ---------------------
    name : str
        The name of the Site. Will be inherited from base_site.
    sites : tuple
        Tuple of constituent Site or SymmetricSite objects that make up
        this Site_Across_Replicas.
    site_counts_histogram : numpy ndarray
        One-dimensional ndarray where the histogrammed ligand bead counts are
        stored. e.g. [12, 5, 0, 0, 1, 0] would correspond to 12 frames having
        zero beads in the Site, 5 frames having one bead in the Site, 0 frames
        having 2, 3, or 5 beads in the site, and 1 frame having 4 beads in the
        Site.
    bulk_counts_histogram : numpy ndarray
        One-dimensional ndarray where the histogrammed ligand bead counts are
        stored. e.g. [12, 5, 0, 0, 1, 0] would correspond to 12 frames having
        zero beads in the bulk patch, 5 frames having one bead in the patch, 0
        frames having 2, 3, or 5 beads in the patch, and 1 frame having 4 beads
        in the patch.
    n_peak : int
        The mode of the bulk histogram. Indicates the cut-off for P_unocc.
    dG : float
        The binding affinity of the lipid for the Site, in kcal/mol.
    dG_std : float
        The standard deviation of the mean binding affinity for the
        SymmetricSites and/or Sites that comprise this SiteAcrossReplicas.
    """

    def __init__(self, replica_list: list[np.ndarray], base_site: Site | SymmetricSite):
        """
        Create a Site_Across_Replicas.

        Parameters
        ----------
        replica_list : list of ndarrays
            List of all the different replica counts you want to include.
        base_site : Site or SymmetricSite
            The original Site object that should be used across replicas. Can \
            be Site or SymmetricSite.

        """
        if isinstance(base_site, Site):
            if base_site.bin_coords is None:
                raise ValueError("The base_site needs to be fully defined before creating a Site_Across_Replicas.")
        elif not isinstance(base_site, SymmetricSite):
            raise ValueError("base_site must be a Site or SymmetricSite")
        if not isinstance(replica_list, list):
            raise TypeError("replica_list must be a list.")
        if not replica_list:
            raise ValueError("replica_list cannot be empty.")
        self.name = base_site.name
        self._sites = tuple(self._make_sites_across_replicas(base_site, replica_list))
        if len(self.sites) != len(replica_list):
            raise RuntimeError("Number of Sites does not match number of replicas.")
        self.temperature = base_site.temperature
        self.grid = base_site.grid

    def __iter__(self):
        """Iterate through the Sites and/or SymmetricSites that comprise this SiteAcrossReplicas."""
        yield from self.sites

    @property
    def sites(self) -> tuple[Site | SymmetricSite, ...]:
        """
        Return the constituent sites in replica order.

        Returns
        -------
        tuple
            Immutable tuple of constituent Site or SymmetricSite objects that comprise this SiteAcrossReplicas.

        """
        return self._sites

    @property
    def site_counts_histogram(self) -> np.ndarray:
        """
        Tell me the current counts, in histogram form, for the SiteAcrossReplicas.

        Returns
        -------
        site_counts_histogram : numpy ndarray
            One-dimensional ndarray where the histogrammed ligand bead counts
            are stored. e.g. [12, 5, 0, 0, 1, 0] would correspond to 12 frames
            having zero beads in the Site, 5 frames having one bead in the
            Site, 0 frames having 2, 3, or 5 beads in the site, and 1 frame
            having 4 beads in the Site.

        """
        return aggregate_site_counts_histograms(self.sites)

    @property
    def bulk_counts_histogram(self) -> np.ndarray:
        """
        Tell me the current counts, in histogram form, for the SiteAcrossReplicas.

        In practice, this is just the bulk_counts_histogram for the base_site.

        Returns
        -------
        bulk_counts_histogram : numpy ndarray
            One-dimensional ndarray where the histogrammed ligand bead counts
            are stored. e.g. [12, 5, 0, 0, 1, 0] would correspond to 12 frames
            having zero beads in the bulk patch, 5 frames having one bead in
            the patch, 0 frames having 2, 3, or 5 beads in the patch, and 1
            frame having 4 beads in the patch.

        """
        return check_bulk_counts_histogram(self.sites)

    @property
    def site_counts_over_time(self) -> tuple[np.ndarray | tuple[np.ndarray, ...], ...]:
        """Return time-resolved counts for each replica, preserving replica order."""
        return tuple(site.site_counts_over_time for site in self.sites)

    @property
    def bulk_counts_over_time(self) -> tuple[np.ndarray | tuple[np.ndarray, ...], ...]:
        """Return time-resolved bulk counts for each replica, preserving replica order."""
        return tuple(site.bulk_counts_over_time for site in self.sites)

    def count_traces(
        self, *, subunits: SubunitMode = "separate"
    ) -> tuple[CountTrace, ...]:
        """Return traces in replica order, with subunits separate or summed.

        Summing combines subunits within each replica. Each replica keeps
        its original number of frames.
        """
        return tuple(
            replace(trace, replica_index=index)
            for index, site in enumerate(self.sites)
            for trace in site.count_traces(subunits=subunits)
        )

    @property
    def n_peak(self) -> int:
        """
        Tell me what the n_peak is.

        Returns
        -------
        int
            The mode of the bulk distribution in a patch of membrane that has
            equal accessible area to the site.

        """
        return calculate_hist_mode(self.bulk_counts_histogram)

    @property
    def dG(self) -> float:
        """
        Calculate the binding affinity of the lipid for this SiteAcrossReplicas, \
        including the bulk correction factor dG_ref.

        Returns
        -------
        float
            The total binding affinity, in kcal/mol.

        """
        n_peak = self.n_peak
        dG_site = calculate_dG(self.site_counts_histogram, n_peak, self.temperature)
        dG_ref = calculate_dG(self.bulk_counts_histogram, n_peak, self.temperature)
        return dG_site - dG_ref

    @property
    def dG_std(self) -> float:
        """
        Calculate the standard deviation of the delta G values across the \
        constituent Sites that comprise this SiteAcrossReplicas.

        Returns
        -------
        float
            The standard deviation

        """
        dGs = []
        for site in self.sites:
            dGs.append(site.dG)
        return np.std(np.array(dGs))

    def update_bulk_counts_histogram(self, counts_data: np.ndarray) -> None:
        """
        Update the bulk counts histograms for all constituent Sites.

        Parameters
        ----------
        counts_data : ndarray
            The 1D ndarray containing bulk counts.

        Returns
        -------
        None.

        """
        for site in self.sites:
            site.update_bulk_counts_histogram(counts_data)

    def predict_accessible_area(self, bulk_area: float, mode: bool = True) -> float:
        """
        Predict the accessible area of the site.

        A reasonable method is to multiply the area of the bulk patch you just
        analyzed by the ratio of the means (or modes) for the site distribution
        and the bulk distribution. This will put you in the ballpark of the
        bulk patch area.

        Parameters
        ----------
        bulk_area : float
            The area of the bulk patch previously analyzed in square Angstroms.
        mode : boolean
            If True, use the site and bulk modes rather than the means. Default
            is True. If False use means instead of modes (untested feature).

        Returns
        -------
        predicted_accessible_area : float
            The area of the bulk patch you should analyze next to try and more
            closely match the site distribution. Units are in square Angstroms.

        """
        if mode:
            site = calculate_hist_mode(self.site_counts_histogram)
            bulk = calculate_hist_mode(self.bulk_counts_histogram)
        else:
            site = calculate_hist_mean(self.site_counts_histogram)
            bulk = calculate_hist_mean(self.bulk_counts_histogram)
        predicted_accessible_area = bulk_area * (site / bulk)
        return predicted_accessible_area

    def _make_sites_across_replicas(
        self,
        base_site: [Site | SymmetricSite],
        replica_list: list[np.ndarray],
    ) -> list[Site | SymmetricSite]:
        """
        Create identical sites to the base_site, across multiple replicas.

        Parameters
        ----------
        base_site : Site
            The Site object that you want to replicate symmetrically.
        replica_list : list of ndarrays
            The list of replica counts.

        Returns
        -------
        site_list : list of Sites or SymmetricSites
            The list of all Sites/SymmetricSites that comprise this SiteAcrossReplicas.

        """
        name = base_site.name
        site_list = []
        for site_number, replica_counts in enumerate(replica_list):
            site_name = name + '_rep' + str(site_number + 1)
            new_site = base_site.copy(site_name)
            new_site.update_site_counts_histogram(counts_data=replica_counts)
            site_list.append(new_site)
        return site_list
