"""Check that Tcl landmark identities survive loading and heatmap rendering."""

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
import pytest

from dta.bin_logic import PolarBinGrid
from dta.plotting import HeatmapSettings, make_heatmap
from dta.protein_landmarks import ProteinLandmark, parse_protein_landmarks
from dta.utils import load_inclusion_coordinates


def test_load_inclusion_coordinates_preserves_chain_and_occupancy(tmp_path):
    """Preserve full IDs from labeled files while supporting coordinate rows."""
    (tmp_path / "Protein_coords_upr.dat").write_text(
        "# chain/occupancy: radius theta\nA/1: 21 350 A/2: 23 10\n\nB/1: 14 90\n",
        encoding="utf-8",
    )
    (tmp_path / "Protein_coords_lwr.dat").write_text("12 120\n", encoding="utf-8")

    upper, lower = load_inclusion_coordinates(tmp_path)

    assert [landmark.identifier for landmark in upper] == ["A/1", "A/2", "B/1"]
    assert upper[0] == ProteinLandmark("A", "1", 21, 350)
    assert lower == [["12", "120"]]


@pytest.mark.parametrize(("row", "message"), [
    ("A/1: 21", "expected groups"),
    ("A/: 21 350", "expected chain/occupancy"),
    ("A/1: 21 350 A/1: 22 10", "duplicate landmark"),
    ("A/1: nan 350", "finite nonnegative radius"),
    ("A/1: 21 inf", "finite angle"),
])
def test_parse_protein_landmarks_rejects_invalid_records(row, message):
    """Report the line number and the reason for each invalid record."""
    with pytest.raises(ValueError, match=f"Line 2:.*{message}"):
        parse_protein_landmarks(["# header", row])


@pytest.mark.parametrize("color_by_chain", [False, True])
@pytest.mark.parametrize("hide_legend", [False, True])
def test_make_heatmap_legend_matches_landmark_colors(color_by_chain, hide_legend):
    """Color by the selected identity and list visible groups once across panels."""
    settings = HeatmapSettings(
        ["lipid"], ["upper", "lower"], (4, 8), PolarBinGrid(0, 40, 4, 4),
        first_radial_bin=2, landmark_colors=["purple", "green", "orange", "blue"],
    )
    if color_by_chain:
        settings.color_landmarks_by_row = True
    if hide_legend:
        settings.show_landmark_legend = False
    upper = parse_protein_landmarks(["B/1: 24 180", "A/1: 25 350 A/2: 26 10 A/10: 27 30 A/3: 5 180"])
    lower = parse_protein_landmarks(["A/1: 20 45", "B/2: 31 180", "C/1: 5 270"])
    fig, axes = make_heatmap([np.ones((4, 4))] * 2, [upper, lower], settings)
    try:
        fig.canvas.draw()
        assert [text.get_text() for text in axes[0].texts] == ["lipid"]
        assert not axes[1].texts
        if color_by_chain:
            legend_title = "Chain"
            legend_colors = {"A": "purple", "B": "green"}
            panel_colors = [
                {24: "green", 25: "purple", 26: "purple", 27: "purple"},
                {20: "purple", 31: "green"},
            ]
        else:
            legend_title = "Occupancy"
            legend_colors = {"1": "purple", "2": "green", "10": "blue"}
            panel_colors = [
                {24: "purple", 25: "purple", 26: "green", 27: "blue"},
                {20: "purple", 31: "green"},
            ]

        for ax, expected in zip(axes, panel_colors, strict=True):
            colors = {
                radius: tuple(markers.get_facecolors()[0])
                for markers in ax.collections[:-1]
                for radius in markers.get_offsets()[:, 1]
            }
            assert colors == {radius: to_rgba(color) for radius, color in expected.items()}

        if hide_legend:
            assert not fig.legends
        else:
            legend, = fig.legends
            assert legend.get_title().get_text() == legend_title
            assert [text.get_text() for text in legend.get_texts()] == list(legend_colors)
            for handle, color in zip(legend.legend_handles, legend_colors.values(), strict=True):
                np.testing.assert_allclose(handle.get_facecolors(), [to_rgba(color)])
            legend_bounds = legend.get_window_extent()
            assert legend_bounds.x0 > max(ax.bbox.x1 for ax in axes)
            assert legend_bounds.x1 < fig.bbox.x1
            assert (legend_bounds.y0 + legend_bounds.y1) / 2 == pytest.approx(fig.bbox.height / 2)
    finally:
        plt.close(fig)
