#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unit tests for the Site class."""

import numpy as np
import pytest

from dta.Site import Site
from dta.bin_logic import BinAddress, PolarBinGrid


@pytest.fixture
def grid():
    """Return a small polar grid for Site tests."""
    return PolarBinGrid(r_min=0.0, r_max=2.0, n_r=2, n_theta=8)


@pytest.fixture
def site(grid):
    """Return a Site containing two bins."""
    result = Site(name="site", grid=grid, leaflet_id=2)
    result.bin_coords = {BinAddress(0, 0), BinAddress(1, 1)}
    return result


def test_init_sets_attributes_without_analysis_state(grid):
    """Verify construction stores configuration but no results, because analysis must be explicit."""
    site = Site(name="site", grid=grid, leaflet_id=1)

    assert site.name == "site"
    assert site.grid is grid
    assert site.leaflet_id == 1
    assert site.bin_coords is None
    assert not hasattr(site, "temperature")
    assert not hasattr(site, "update_site_counts_histogram")
    assert not hasattr(site, "update_bulk_counts_histogram")
    assert not hasattr(site, "dG")
    assert not hasattr(site, "site_counts_histogram")
    assert not hasattr(site, "bulk_counts_histogram")


def test_init_rejects_non_grid():
    """Verify a non-PolarBinGrid is rejected, because Site geometry depends on the grid API."""
    with pytest.raises(TypeError, match="grid must be a PolarBinGrid"):
        Site("site", object(), 1)


@pytest.mark.parametrize("leaflet_id", [0, 3, "upper", None])
def test_init_rejects_invalid_leaflet_id(grid, leaflet_id):
    """Verify unsupported leaflet identifiers fail, preventing ambiguous leaflet assignments."""
    with pytest.raises(ValueError, match="leaflet_id must be 1 or 2"):
        Site("site", grid, leaflet_id)

@pytest.mark.parametrize("container_type", [list, tuple, set])
def test_bin_coords_accepts_supported_containers_and_converts_tuples(grid, container_type):
    """Verify supported collections normalize to BinAddress sets for consistent downstream use."""
    site = Site("site", grid, 1)
    site.bin_coords = container_type([(0, 1), BinAddress(1, 2), (0, 1)])

    assert site.bin_coords == {BinAddress(0, 1), BinAddress(1, 2)}
    assert all(isinstance(address, BinAddress) for address in site.bin_coords)


def test_bin_coords_rejects_invalid_container(site):
    """Verify unsupported containers fail clearly instead of being misinterpreted as bin addresses."""
    with pytest.raises(TypeError, match="list, tuple, set, or frozenset"):
        site.bin_coords = np.array([[0, 0]])


@pytest.mark.parametrize("empty_container", [[], (), set()])
def test_bin_coords_rejects_empty_collections(grid, empty_container):
    """Verify a Site cannot be defined without bins because it could not measure occupancy."""
    site = Site("site", grid, 1)

    with pytest.raises(ValueError, match="bin_addresses cannot be empty"):
        site.bin_coords = empty_container


@pytest.mark.parametrize(
    ("address", "message"),
    [
        ((-1, 0), "Radial bin -1 out of range"),
        ((2, 0), "Radial bin 2 out of range"),
        ((0, -1), "Angular bin -1 out of range"),
        ((0, 8), "Angular bin 8 out of range"),
    ],
)
def test_bin_coords_rejects_out_of_range_addresses(grid, address, message):
    """Verify invalid radial and angular indices fail before they can index count arrays."""
    site = Site("site", grid, 1)

    with pytest.raises(IndexError, match=message):
        site.bin_coords = [address]


def test_bin_coords_cannot_be_mutated_through_getter(site):
    """The returned bin collection must not permit in-place mutation."""
    with pytest.raises(AttributeError):
        site.bin_coords.add(BinAddress(0, 2))


def test_calculate_geometric_area_sums_selected_bin_areas(site):
    """Verify geometric area sums every selected polar bin rather than using bin count alone."""
    expected = site.grid.calc_bin_area(BinAddress(0, 0))
    expected += site.grid.calc_bin_area(BinAddress(1, 1))

    assert site.calculate_geometric_area() == pytest.approx(expected)


def test_copy_preserves_definition_without_analysis_state(site):
    """Verify copying reuses a Site definition without carrying ligand-specific analysis results."""

    copied = site.copy("copy")

    assert copied is not site
    assert copied.name == "copy"
    assert copied.grid is site.grid
    assert copied.leaflet_id == site.leaflet_id
    assert copied.bin_coords == site.bin_coords
    assert copied.bin_coords is not site.bin_coords
    assert not hasattr(copied, "site_counts_histogram")
    assert not hasattr(copied, "bulk_counts_histogram")

    copied.bin_coords = {BinAddress(0, 2)}
    assert site.bin_coords == {BinAddress(0, 0), BinAddress(1, 1)}


def test_copy_preserves_undefined_bin_coords(grid):
    """Verify a partially defined Site can be copied without inventing a bin selection."""
    site = Site("site", grid, 1)

    copied = site.copy("copy")

    assert copied.bin_coords is None
