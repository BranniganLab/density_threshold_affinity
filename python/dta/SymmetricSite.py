#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 14 16:53:18 2024.

@author: js2746
"""
from __future__ import annotations
import numpy as np
from dta.Site import Site
from dta.bin_logic import BinAddress


class SymmetricSite:
    """A base site and its non-overlapping rotations on the same leaflet."""

    def __init__(self, symmetry: int, base_site: Site):
        """
        Create a SymmetricSite by creating clones of the base_site and \
        rotating them symmetrically around the origin.

        Parameters
        ----------
        symmetry : int
            The N-fold symmetry desired. I.E. 5 would yield 5 Sites.
        base_site : Site
            The original Site object that should be cloned and rotated.

        """
        if isinstance(symmetry, bool) or not isinstance(symmetry, (int, np.integer)):
            raise TypeError("symmetry must be an integer.")
        if symmetry < 2:
            raise ValueError("symmetry must be greater than one.")
        if not isinstance(base_site, Site):
            raise TypeError("base_site must be a Site object.")
        if base_site.grid.theta.n_bins % symmetry != 0:
            raise ValueError("This polar lattice is not evenly divisible by the symmetry number provided.")
        if base_site.bin_coords is None:
            raise ValueError("The base_site needs to be fully defined before creating a SymmetricSite.")
        self.name = base_site.name
        self._symmetry = symmetry
        self._sites = tuple(self._make_symmetric_sites(base_site))
        if len(self.sites) != symmetry:
            raise RuntimeError("Number of Sites does not match symmetry.")
        self.leaflet_id = base_site.leaflet_id
        self.grid = base_site.grid

    def __iter__(self):
        """Iterate through the Sites that comprise this SymmetricSite."""
        yield from self.sites

    @property
    def symmetry(self) -> int:
        """
        Tell me the symmetry, but don't let me change the symmetry.

        Returns
        -------
        int
            The N-fold symmetry of the SymmetricSite.

        """
        return self._symmetry

    @property
    def bin_coords(self) -> frozenset[BinAddress]:
        """
        Generate one list of BinAddress[es] corresponding to all the \
        bins inside this SymmetricSite. Necessary for outline_site.

        Returns
        -------
        frozenset of BinAddress
            The bins that belong to this SymmetricSite as BinAddress objects.
            Bin indices are zero-indexed by convention.

        """
        bin_coords_list = []
        for site in self.sites:
            site_coords = site.bin_coords
            for each_bin in site_coords:
                bin_coords_list.append(each_bin)
        return frozenset(bin_coords_list)

    @property
    def sites(self) -> tuple[Site, ...]:
        """
        Return the constituent Sites in symmetry order.

        Returns
        -------
        tuple
            Immutable tuple of constituent Site objects that comprise this SymmetricSite.

        """
        return self._sites

    def copy(self, new_name: str) -> SymmetricSite:
        """
        Return a copy of this SymmetricSite.

        The copy regenerates every constituent Site from the first constituent
        Site. Changes made to individual constituent Sites after construction
        are not preserved.
        """
        base_site_copy = self.sites[0].copy(new_name)
        symm_site_copy = SymmetricSite(self.symmetry, base_site_copy)
        return symm_site_copy

    def _make_symmetric_sites(self, base_site: Site) -> list[Site]:
        """
        Create identical sites to the base_site, rotated symmetrically around \
        the origin.

        Parameters
        ----------
        base_site : Site
            The Site object that you want to replicate symmetrically.

        Returns
        -------
        site_list : list of Sites
            The list of all Sites that comprise this SymmetricSite.

        """
        site_list = []
        for site_number in range(self.symmetry):
            site_name = f"{base_site.name}_{site_number + 1}"
            new_site = base_site.copy(site_name)
            new_site.bin_coords = self._rotate_bin_coords(
                base_site.bin_coords,
                base_site.grid.theta.n_bins,
                site_number,
            )
            site_list.append(new_site)
        self._check_for_overlapping_sites(site_list)
        return site_list

    def _rotate_bin_coords(self, bin_coords: list[BinAddress], n_theta: int, site_number: int) -> list[BinAddress]:
        """
        Rotate the provided bin_coords around the circle.

        Parameters
        ----------
        bin_coords : list of BinAddress
            The bins that belong to this site in (r, theta) format. e.g. \
            [(2, 10), (2, 11), (2, 12)] would correspond to the 11th, 12th, and \
            13th theta bins in the 3rd radial bin from the origin. Bin coordinates \
            are zero-indexed by convention.
        n_theta : int
            The number of angular bins in the lattice.
        site_number : int
            Which constituent site this is.

        Returns
        -------
        rotated_bin_coords : list of BinAddress
            Should match input bin_coords in length and radial bin; theta bins
            should all be shifted (rotated).

        """
        if site_number >= self.symmetry:
            raise ValueError(f"Site number {site_number} is greater than total symmetry ({self.symmetry})")
        rotated_bin_coords = []
        for each_bin in bin_coords:
            r_bin, theta_bin = each_bin
            shift = n_theta // self.symmetry
            rotated_theta_bin = theta_bin + shift * site_number
            if rotated_theta_bin >= n_theta:
                rotated_theta_bin -= n_theta
            rotated_bin_coords.append(BinAddress(r_bin, rotated_theta_bin))
        return rotated_bin_coords

    def _check_for_overlapping_sites(self, site_list: list[Site]) -> None:
        """Raise an error when two constituent Sites share one or more bins."""
        for first_index, first_site in enumerate(site_list):
            for second_site in site_list[first_index + 1:]:
                overlap = first_site.bin_coords & second_site.bin_coords

                if overlap:
                    raise ValueError(
                        f"{first_site.name} and {second_site.name} overlap in "
                        f"{len(overlap)} bin(s): {sorted(overlap)}"
                    )
