"""Check that Tcl landmark identities survive loading and heatmap rendering."""

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.markers import MarkerStyle
import numpy as np
import pytest

from dta.bin_logic import PolarBinGrid
from dta.plotting import HeatmapSettings, LandmarkSettings, make_heatmap, plot_landmarks_on_panels
from dta.protein_landmarks import ProteinLandmark, parse_protein_landmarks
from dta.utils import load_inclusion_coordinates


def test_load_inclusion_coordinates_preserves_chain_and_occupancy(tmp_path):
    """Load only the leaflet files for the selected count-file stem."""
    (tmp_path / "CL.Protein_coords_upr.dat").write_text(
        "# chain/occupancy: radius theta\nA/1: 21 350 A/2.5: 23 10\n\nB/1: 14 90\n",
        encoding="utf-8",
    )
    (tmp_path / "CL.Protein_coords_lwr.dat").write_text("C/2: 12 120\n", encoding="utf-8")

    (tmp_path / "PC.Protein_coords_upr.dat").write_text("D/1: 22 90\n", encoding="utf-8")
    (tmp_path / "PC.Protein_coords_lwr.dat").write_text("E/3: 23 180\n", encoding="utf-8")

    upper, lower = load_inclusion_coordinates(tmp_path, "CL")

    assert [landmark.identifier for landmark in upper] == ["A/1", "A/2.5", "B/1"]
    assert upper[0] == ProteinLandmark("A", "1", 21, 350)
    assert lower == [ProteinLandmark("C", "2", 12, 120)]
    assert load_inclusion_coordinates(tmp_path, "PC") == [
        [ProteinLandmark("D", "1", 22, 90)],
        [ProteinLandmark("E", "3", 23, 180)],
    ]


def test_load_inclusion_coordinates_requires_landmark_ids(tmp_path):
    """Reject unlabeled positions and report which file needs identities."""
    path = tmp_path / "CL.Protein_coords_upr.dat"
    path.write_text("12 120 14 150\n", encoding="utf-8")

    with pytest.raises(ValueError, match=r"CL\.Protein_coords_upr\.dat: Line 1:"):
        load_inclusion_coordinates(tmp_path, "CL")


def test_plot_landmarks_on_panels_requires_landmark_records():
    """Reject unlabeled positions while accepting a panel without landmarks."""
    settings = HeatmapSettings(["lipid"], ["outer"], (3, 5), PolarBinGrid(0, 40, 4, 4))
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    try:
        with pytest.raises(TypeError, match="Each panel must contain ProteinLandmark records"):
            plot_landmarks_on_panels(fig, [[12, 120]], settings)
        assert plot_landmarks_on_panels(fig, [[]], settings) is fig
        assert not ax.collections
        assert not fig.legends
    finally:
        plt.close(fig)


@pytest.mark.parametrize(("row", "message"), [
    ("A/1: 21", "expected groups"),
    ("A/: 21 350", "expected chain/occupancy"),
    ("A/helix: 21 350", "must be numeric"),
    ("A/nan: 21 350", "must be finite"),
    ("A/1: 21 350 A/1: 22 10", "duplicate landmark"),
    ("A/1: nan 350", "finite nonnegative radius"),
    ("A/1: 21 inf", "finite angle"),
])
def test_parse_protein_landmarks_rejects_invalid_records(row, message):
    """Report the line number and the reason for each invalid record."""
    with pytest.raises(ValueError, match=f"Line 2:.*{message}"):
        parse_protein_landmarks(["# header", row])


@pytest.mark.parametrize(("color_by", "show_legend"), [
    ("occupancy", "occupancy"), ("occupancy", "both"), ("occupancy", "none"),
    ("chain", "chain"), ("chain", "both"), ("chain", "none"),
])
def test_make_heatmap_landmark_legends_match_marker_encodings(color_by, show_legend):
    """Match visible groups to their shared color and shape keys."""
    settings = HeatmapSettings(
        ["lipid"], ["upper", "lower"], (4, 8), PolarBinGrid(0, 40, 4, 4),
        first_radial_bin=2,
        landmark_settings=LandmarkSettings(
            color_by=color_by, show_legend=show_legend,
            landmark_colors=["purple", "green", "orange", "blue"],
        ),
    )
    upper = parse_protein_landmarks(["B/1: 24 180", "A/1: 25 350 A/2: 26 10 A/10: 27 30 A/3: 5 180"])
    lower = parse_protein_landmarks(["A/1: 20 45", "B/2: 31 180", "C/1: 5 270"])
    labels = {"occupancy": ["1", "2", "10"], "chain": ["A", "B"]}
    color_keys = {
        "occupancy": {"1": "purple", "2": "green", "10": "blue"},
        "chain": {"A": "purple", "B": "green"},
    }
    shape_keys = {"occupancy": {"1": "o", "2": "s", "10": "D"}, "chain": {"A": "o", "B": "s"}}
    shape_by = "chain" if color_by == "occupancy" else "occupancy"
    use_shapes = show_legend == "both"

    fig, axes = make_heatmap([np.ones((4, 4))] * 2, [upper, lower], settings)
    try:
        fig.canvas.draw()
        assert [text.get_text() for text in axes[0].texts] == ["lipid"]
        assert not axes[1].texts

        for ax, landmarks in zip(axes, [upper, lower], strict=True):
            artists = {
                radius: collection
                for collection in ax.collections[:-1]
                for radius in collection.get_offsets()[:, 1]
            }
            visible = [landmark for landmark in landmarks if landmark.radius >= 20]
            assert set(artists) == {landmark.radius for landmark in visible}
            for landmark in visible:
                groups = {"chain": landmark.chain_id, "occupancy": landmark.occupancy}
                artist = artists[landmark.radius]
                color = color_keys[color_by][groups[color_by]]
                np.testing.assert_allclose(artist.get_facecolors(), [to_rgba(color)])
                marker = MarkerStyle(shape_keys[shape_by][groups[shape_by]] if use_shapes else "o")
                path = marker.get_path().transformed(marker.get_transform())
                np.testing.assert_allclose(artist.get_paths()[0].vertices, path.vertices)

        modes = [mode for mode in labels if show_legend in (mode, "both")]
        assert len(fig.legends) == len(modes)
        last_right = max(ax.bbox.x1 for ax in axes)
        for legend, mode in zip(fig.legends, modes, strict=True):
            assert legend.get_title().get_text() == mode.capitalize()
            assert [text.get_text() for text in legend.get_texts()] == labels[mode]
            for handle, label in zip(legend.legend_handles, labels[mode], strict=True):
                color = color_keys[mode][label] if mode == color_by else "0.6"
                marker = "o" if mode == color_by else shape_keys[mode][label]
                np.testing.assert_allclose(handle.get_markerfacecolor(), to_rgba(color))
                assert handle.get_marker() == marker
            bounds = legend.get_window_extent()
            assert last_right < bounds.x0 < bounds.x1 < fig.bbox.x1
            assert (bounds.y0 + bounds.y1) / 2 == pytest.approx(fig.bbox.height / 2)
            last_right = bounds.x1
    finally:
        plt.close(fig)


def test_make_heatmap_uses_custom_titles_for_both_landmark_legends():
    """Customize legend titles while retaining chain and occupancy labels."""
    settings = HeatmapSettings(
        ["lipid"], ["outer"], (3, 5), PolarBinGrid(0, 40, 4, 4),
        landmark_settings=LandmarkSettings(
            show_legend="both", occupancy_legend_title="Helix", chain_legend_title="Subunit",
        ),
    )
    landmarks = parse_protein_landmarks(["A/1: 20 90", "B/2: 25 180"])
    fig, _ = make_heatmap([np.ones((4, 4))], [landmarks], settings)
    try:
        assert [legend.get_title().get_text() for legend in fig.legends] == ["Helix", "Subunit"]
        assert [[text.get_text() for text in legend.get_texts()] for legend in fig.legends] == [
            ["1", "2"], ["A", "B"],
        ]
    finally:
        plt.close(fig)


def test_landmark_legends_report_when_titles_leave_no_room_for_panels():
    """Report the legend settings before attempting to use an invalid panel width."""
    settings = HeatmapSettings(
        ["lipid"], ["outer"], (3, 5), PolarBinGrid(0, 40, 4, 4),
        landmark_settings=LandmarkSettings(
            show_legend="both", occupancy_legend_title="Occupancy legend for protein landmarks",
            chain_legend_title="Chain legend for protein landmarks",
        ),
    )
    fig, _ = plt.subplots(figsize=(5, 3), subplot_kw={"projection": "polar"})
    try:
        with pytest.raises(ValueError, match="occupancy_legend_title.*chain_legend_title"):
            plot_landmarks_on_panels(fig, [[ProteinLandmark("A", "1", 20, 90)]], settings)
        assert fig.subplotpars.right > fig.subplotpars.left
    finally:
        plt.close(fig)


@pytest.mark.parametrize(("color_by", "show_legend"), [("chain", "occupancy"), ("occupancy", "chain")])
def test_single_landmark_legend_must_match_coloring_mode(color_by, show_legend):
    """Report the mismatch and the valid replacements before drawing markers."""
    settings = HeatmapSettings(
        ["lipid"], ["outer"], (3, 5), PolarBinGrid(0, 40, 4, 4),
        landmark_settings=LandmarkSettings(color_by=color_by, show_legend=show_legend),
    )
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    try:
        message = f"show_legend={show_legend!r} does not match color_by={color_by!r}"
        with pytest.raises(ValueError, match=message):
            plot_landmarks_on_panels(fig, [[ProteinLandmark("A", "1", 20, 90)]], settings)
        assert not ax.collections
    finally:
        plt.close(fig)


def test_heatmap_settings_have_independent_landmark_defaults():
    """Editing the nested settings for one heatmap preserves the next heatmap's defaults."""
    grid = PolarBinGrid(0, 40, 4, 4)
    first = HeatmapSettings(["lipid"], ["outer"], (3, 5), grid)
    second = HeatmapSettings(["lipid"], ["outer"], (3, 5), grid)

    first.landmark_settings.show_legend = "none"

    assert second.landmark_settings == LandmarkSettings()
