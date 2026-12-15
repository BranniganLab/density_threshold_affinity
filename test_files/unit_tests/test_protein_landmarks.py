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


@pytest.mark.parametrize("hide_legend", [False, True])
def test_make_heatmap_uses_one_figure_legend_for_visible_chains(hide_legend):
    """Show a shared legend by default and keep marker colors without it."""
    settings = HeatmapSettings(
        ["lipid"], ["upper", "lower"], (4, 8), PolarBinGrid(0, 40, 4, 4),
        first_radial_bin=2, landmark_colors=["purple", "green", "orange"],
    )
    if hide_legend:
        settings.show_chain_legend = False
    upper = parse_protein_landmarks(["B/1: 24 180", "A/1: 24 350 A/2: 24 10 A/3: 5 180"])
    lower = parse_protein_landmarks(["A/1: 20 45", "B/1: 31 180", "C/1: 5 270"])
    fig, axes = make_heatmap([np.ones((4, 4))] * 2, [upper, lower], settings)
    try:
        fig.canvas.draw()
        assert [text.get_text() for text in axes[0].texts] == ["lipid"]
        assert not axes[1].texts
        np.testing.assert_allclose(axes[0].collections[1].get_offsets()[:, 1], [24, 24])
        np.testing.assert_allclose(axes[1].collections[0].get_offsets()[:, 1], [20])

        colors = ["purple", "green"]
        for color, upper_index, lower_index in zip(colors, [1, 0], [0, 1], strict=True):
            np.testing.assert_allclose(axes[0].collections[upper_index].get_facecolors(), [to_rgba(color)])
            np.testing.assert_allclose(axes[1].collections[lower_index].get_facecolors(), [to_rgba(color)])

        if hide_legend:
            assert not fig.legends
        else:
            legend, = fig.legends
            assert [text.get_text() for text in legend.get_texts()] == ["A", "B"]
            for handle, color in zip(legend.legend_handles, colors, strict=True):
                np.testing.assert_allclose(handle.get_facecolors(), [to_rgba(color)])
            legend_bounds = legend.get_window_extent()
            assert legend_bounds.x0 > max(ax.bbox.x1 for ax in axes)
            assert legend_bounds.x1 < fig.bbox.x1
            assert (legend_bounds.y0 + legend_bounds.y1) / 2 == pytest.approx(fig.bbox.height / 2)
    finally:
        plt.close(fig)
