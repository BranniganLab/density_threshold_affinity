"""Regression checks for heatmap colors and their colorbar."""

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.colors import ListedColormap

from dta.bin_logic import PolarBinGrid
from dta.plotting import (
    HeatmapSettings,
    LandmarkSettings,
    make_custom_colormap,
    make_heatmap,
    plot_heatmap,
)
from dta.protein_landmarks import ProteinLandmark


@pytest.mark.parametrize("maximum", [2, 5, 10])
@pytest.mark.parametrize("custom_colormap", [False, True])
def test_zero_is_dark_gray_and_positive_colors_are_unchanged(maximum, custom_colormap):
    """Even tiny positive values retain the previous palette and scaling."""
    data = np.array([[0, 1e-12, 0.5 / maximum, 1 / maximum,
                      0.75, 1, 2, maximum, 2 * maximum]])
    original = data.copy()
    settings = HeatmapSettings(["lipid"], ["leaflet"], (4, 4),
                               PolarBinGrid(0, 1, 1, data.size), colorbar_max=maximum)
    settings.colormap = plt.colormaps['viridis'] if custom_colormap else make_custom_colormap()
    original_bad_color = settings.colormap.get_bad().copy()

    # Reference the palette and normalization used before issue 338.
    previous_palette = ListedColormap(np.concatenate([
        plt.colormaps['RdGy_r'](np.linspace(0.35, 0.5, 128)),
        plt.colormaps['bwr'](np.linspace(0.5, 1, 128)),
    ]))
    if custom_colormap:
        previous_palette = settings.colormap
    previous_colors = previous_palette(
        np.interp(data.ravel(), [1 / maximum, 1, maximum], [0, 0.5, 1])
    )

    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    try:
        mesh = plot_heatmap(ax, data, settings)
        fig.canvas.draw()
        colors = mesh.get_facecolors()
        np.testing.assert_array_equal(colors[0], [0.4, 0.4, 0.4, 1])
        np.testing.assert_array_equal(colors[1:], previous_colors[1:])
        np.testing.assert_array_equal(data, original)
        np.testing.assert_array_equal(settings.colormap.get_bad(), original_bad_color)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("data", [
    np.zeros((1, 4)),
    np.ma.array([[0, 0.1, np.nan, 1]], mask=[[False, True, False, True]]),
])
def test_zero_and_missing_bins_are_opaque_dark_gray(data):
    """Empty panels and pre-existing masks render without losing their masks."""
    settings = HeatmapSettings(["lipid"], ["leaflet"], (4, 4),
                               PolarBinGrid(0, 1, 1, 4))
    settings.colormap = make_custom_colormap()
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    try:
        mesh = plot_heatmap(ax, data, settings)
        fig.canvas.draw()
        np.testing.assert_array_equal(mesh.get_facecolors(), np.tile([0.4, 0.4, 0.4, 1], (4, 1)))
    finally:
        plt.close(fig)


def test_multi_panel_colorbar_uses_heatmap_scale_with_landmark_overlays():
    """The colorbar describes the density mesh rather than the landmark scatter."""
    maximum = 3
    settings = HeatmapSettings(["lipid"], ["outer", "inner"], (4, 8),
                               PolarBinGrid(0, 1, 1, 4), colorbar_max=maximum)
    settings.colormap = make_custom_colormap()
    data = np.array([[0, 0.1, 1, maximum]])
    landmarks = [[ProteinLandmark("A", "1", 0.5, 30)]] * 2
    fig, axes = make_heatmap([data, data], landmarks, settings)
    try:
        fig.canvas.draw()
        mesh = axes[-1].collections[-1]
        colorbar = mesh.colorbar
        assert len(axes) == 2
        assert len(fig.legends) == 1
        assert colorbar.mappable is mesh
        assert colorbar.norm is mesh.norm
        assert colorbar.cmap is mesh.cmap
        np.testing.assert_allclose(colorbar.get_ticks(), [1 / maximum, 1, maximum])
        np.testing.assert_allclose(colorbar.norm(colorbar.get_ticks()), [0, 0.5, 1])
        zero_key = next(ax for ax in colorbar.ax.child_axes if ax.get_label() == "zero_density_key")
        np.testing.assert_array_equal(zero_key.get_facecolor(), mesh.cmap.get_bad())
    finally:
        plt.close(fig)


@pytest.mark.parametrize("first_bin", [0, 1, 3])
@pytest.mark.parametrize("original_r_min", [0, 10])
def test_first_radial_bin_preserves_grid_data_and_retained_colors(first_bin, original_r_min):
    """Only the plotting copy is excluded; retained zero/positive colors agree."""
    grid = PolarBinGrid(original_r_min, original_r_min + 40, 4, 4)
    data = np.tile([0, 1, 2, 5], (4, 1))
    original = data.copy()
    original_edges = grid.r.bin_edges.copy()
    settings = HeatmapSettings(["lipid"], ["leaflet"], (4, 4), grid)
    settings.colormap = make_custom_colormap()
    reference_fig, reference_ax = plt.subplots(subplot_kw={"projection": "polar"})
    fig = None
    try:
        reference_mesh = plot_heatmap(reference_ax, data, settings)
        reference_fig.canvas.draw()
        settings.first_radial_bin = first_bin
        fig, axes = make_heatmap([data], [[ProteinLandmark("A", "1", 5, 30)]], settings)
        fig.canvas.draw()
        mesh = axes[0].collections[-1]
        cutoff = grid.r.bin_edges[first_bin]
        assert settings.r_min == cutoff
        np.testing.assert_array_equal(data, original)
        np.testing.assert_array_equal(grid.r.bin_edges, original_edges)
        np.testing.assert_array_equal(mesh.get_coordinates(), reference_mesh.get_coordinates())
        np.testing.assert_array_equal(mesh.get_facecolors()[first_bin * 4:],
                                      reference_mesh.get_facecolors()[first_bin * 4:])
        plotted = mesh.get_array().reshape(data.shape)
        assert np.all(np.ma.getmaskarray(plotted)[:first_bin])
        assert np.all(np.isnan(plotted.data[:first_bin]))
        np.testing.assert_array_equal(plotted.data[first_bin:], data[first_bin:])
        keys = [ax.get_label() for ax in mesh.colorbar.ax.child_axes]
        assert keys == ["zero_density_key"]
        if cutoff > 0:
            disk = axes[0].patches[0]
            assert disk.get_height() == cutoff
            assert disk.get_hatch() is None
            np.testing.assert_array_equal(disk.get_facecolor(), [1, 1, 1, 1])
            boundary = axes[0].lines[-1]
            np.testing.assert_array_equal(boundary.get_ydata(), cutoff)
            np.testing.assert_allclose(boundary.get_xdata()[[0, -1]], [0, 2 * np.pi])
            outer_border = axes[0].spines["polar"]
            assert boundary.get_color() == outer_border.get_edgecolor()
            assert boundary.get_linewidth() == outer_border.get_linewidth()
        else:
            assert not axes[0].patches
    finally:
        plt.close(reference_fig)
        if fig is not None:
            plt.close(fig)


@pytest.mark.parametrize("index, error", [
    (-1, ValueError), (4, ValueError), (1.5, TypeError),
    (True, TypeError), ("1", TypeError),
])
def test_first_radial_bin_rejects_invalid_indices(index, error):
    settings = HeatmapSettings(["lipid"], ["leaflet"], (4, 4),
                               PolarBinGrid(0, 40, 4, 4), first_radial_bin=index)
    settings.colormap = make_custom_colormap()
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    try:
        with pytest.raises(error, match="first_radial_bin"):
            plot_heatmap(ax, np.ones((4, 4)), settings)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("first_bin, expected_radii", [(0, [5, 20, 30]), (2, [20, 30])])
def test_heatmap_uses_first_radial_bin_to_hide_landmark_markers(first_bin, expected_radii):
    """Keep boundary-centered markers and draw the cutoff disk above their edges."""
    settings = HeatmapSettings(
        ["lipid"], ["leaflet"], (4, 4), PolarBinGrid(0, 40, 4, 4),
        first_radial_bin=first_bin,
    )
    landmarks = [
        ProteinLandmark("A", "1", 5, 0),
        ProteinLandmark("B", "1", 20, 90),
        ProteinLandmark("C", "1", 30, 180),
    ]
    fig, axes = make_heatmap([np.ones((4, 4))], [landmarks], settings)
    try:
        markers = axes[0].collections[0]
        np.testing.assert_array_equal(markers.get_offsets()[:, 1], expected_radii)
        if first_bin:
            assert axes[0].patches[0].get_zorder() > markers.get_zorder()
    finally:
        plt.close(fig)


def test_heatmap_preserves_rgba_landmark_colors_and_outlines():
    """Keep palette colors and opacity at the boundary and outside it."""
    palette = np.array([
        [0.2, 0.4, 0.6, 0.3], [0.3, 0.5, 0.7, 0.4],
        [0.4, 0.6, 0.8, 0.5], [0.5, 0.7, 0.9, 0.6],
        [0.6, 0.8, 1.0, 0.7], [0.7, 0.9, 0.2, 0.8],
        [0.8, 1.0, 0.3, 0.9],
    ])
    original_palette = palette.copy()
    settings = HeatmapSettings(
        ["lipid"], ["leaflet"], (4, 4), PolarBinGrid(0, 80, 8, 4), first_radial_bin=2,
        landmark_settings=LandmarkSettings(landmark_colors=palette, show_legend="none"),
    )
    landmarks = [
        ProteinLandmark("A", str(i + 1), i * 10, i * 30)
        for i in range(len(palette))
    ]
    fig, axes = make_heatmap([np.ones((8, 4))], [landmarks], settings)
    try:
        markers = axes[0].collections[:-1]
        radii = np.arange(2, 7) * 10
        angles = np.arange(2, 7) * 30
        expected_positions = np.column_stack((np.deg2rad(angles), radii))
        np.testing.assert_allclose(np.concatenate([item.get_offsets() for item in markers]), expected_positions)
        np.testing.assert_array_equal(np.concatenate([item.get_facecolors() for item in markers]), palette[2:])
        edges = np.concatenate([item.get_edgecolors() for item in markers])
        np.testing.assert_array_equal(edges[:, :3], palette[2:, :3] / 2)
        np.testing.assert_array_equal(edges[:, 3], palette[2:, 3])
        np.testing.assert_array_equal(palette, original_palette)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("maximum, expected", [(None, 0.08), (0.05, 0.05)])
def test_density_panels_share_one_colorbar_limit(maximum, expected):
    """Use the explicit limit or the maximum over visible bins across panels."""
    settings = HeatmapSettings(
        ["lipid"], ["outer", "inner"], (4, 8),
        PolarBinGrid(0, 20, 2, 4), first_radial_bin=1, colorbar_max=maximum,
    )
    outer = np.array([[10, 10, 10, 10], [0, 0.01, 0.02, 0.04]])
    inner = np.array([[20, 20, 20, 20], [0.01, 0.02, 0.03, 0.08]])
    fig, axes = make_heatmap([outer, inner], [[ProteinLandmark("A", "1", 15, 30)]] * 2, settings, quantity="density")
    try:
        fig.canvas.draw()
        outer_mesh, inner_mesh = [ax.collections[-1] for ax in axes]
        assert outer_mesh.norm is inner_mesh.norm
        assert outer_mesh.norm.vmin == 0
        assert outer_mesh.norm.vmax == expected
        assert "Bead density" in inner_mesh.colorbar.ax.get_xlabel()
        np.testing.assert_array_equal(outer_mesh.get_facecolors()[5],
                                      inner_mesh.get_facecolors()[4])
        np.testing.assert_array_equal(outer_mesh.get_facecolors()[4],
                                      [0.4, 0.4, 0.4, 1])
    finally:
        plt.close(fig)


@pytest.mark.parametrize("color_by", ["occupancy", "chain"])
def test_heatmap_default_landmark_colors_extend_past_seven(color_by):
    from matplotlib.colors import to_rgba_array

    original_colors = to_rgba_array([
        "tab:blue", "tab:cyan", "tab:green", "tab:purple",
        "tab:brown", "tab:olive", "tab:orange",
    ])
    radii = np.arange(1., 12.)
    landmarks = [
        ProteinLandmark(chr(ord("A") + i), str(i + 1), radius, radius * 20)
        for i, radius in enumerate(radii)
    ]
    settings = HeatmapSettings(
        ["lipid"], ["leaflet"], (4, 4), PolarBinGrid(0, 12, 12, 4),
        landmark_settings=LandmarkSettings(
            color_by=color_by, show_legend="none",
        ),
    )
    data = np.ones((12, 4))
    fig, axes = make_heatmap([data], [landmarks], settings)
    try:
        scatter = axes[0].collections[:-1]
        colors = np.concatenate([markers.get_facecolors() for markers in scatter])
        assert len(colors) == len(radii)
        np.testing.assert_array_equal(colors[:7], original_colors)
    finally:
        plt.close(fig)

    settings.first_radial_bin = 3
    fig, axes = make_heatmap([data], [landmarks], settings)
    try:
        scatter = axes[0].collections[:-1]
        visible_colors = np.concatenate([
            markers.get_facecolors() for markers in scatter if len(markers.get_offsets())
        ])
        np.testing.assert_array_equal(visible_colors, colors[radii >= 3])
    finally:
        plt.close(fig)
