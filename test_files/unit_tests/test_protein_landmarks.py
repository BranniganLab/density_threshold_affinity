"""Check that Tcl landmark identities survive loading and heatmap rendering."""

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
import pytest

from dta.bin_logic import PolarBinGrid
from dta.plotting import HeatmapSettings, make_heatmap
from dta.protein_landmarks import ProteinLandmark, parse_protein_landmarks
from dta.utils import load_inclusion_coordinates


def test_load_inclusion_coordinates_can_preserve_identity(tmp_path):
    """Preserve full IDs from labeled files while supporting coordinate rows."""
    (tmp_path / "Protein_coords_upr.dat").write_text(
        "# chain/occupancy: radius theta\nA/1: 21 350 A/2: 23 10\n\nB/1: 14 90\n",
        encoding="utf-8",
    )
    (tmp_path / "Protein_coords_lwr.dat").write_text("12 120\n", encoding="utf-8")

    upper, lower = load_inclusion_coordinates(tmp_path, preserve_identity=True)

    assert [landmark.identifier for landmark in upper] == ["A/1", "A/2", "B/1"]
    assert upper[0] == ProteinLandmark("A", "1", 21, 350)
    assert lower == [["12", "120"]]
    assert load_inclusion_coordinates(tmp_path) == [
        [["21", "350", "23", "10"], ["14", "90"]],
        [["12", "120"]],
    ]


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


def test_make_heatmap_labels_visible_chains_and_keeps_their_colors():
    """Keep chain colors across panels with different chain order and visibility."""
    settings = HeatmapSettings(
        ["lipid"], ["upper", "lower"], (4, 8), PolarBinGrid(0, 40, 4, 4),
        first_radial_bin=2, landmark_colors=["purple", "green", "orange"],
    )
    upper = parse_protein_landmarks(["B/1: 24 180", "A/1: 24 350 A/2: 24 10 A/3: 5 180"])
    lower = parse_protein_landmarks(["A/1: 20 45", "B/1: 31 180", "C/1: 5 270"])
    fig, axes = make_heatmap([np.ones((4, 4))] * 2, [upper, lower], settings)
    try:
        fig.canvas.draw()
        upper_labels = {label.get_text(): label for label in axes[0].texts if label.get_text() != "lipid"}
        lower_labels = {label.get_text(): label for label in axes[1].texts}
        assert set(upper_labels) == set(lower_labels) == {"A", "B"}

        # A spans the angular seam in the upper leaflet. Its hidden marker
        # does not affect the label position or create an extra marker.
        np.testing.assert_allclose(upper_labels["A"].get_position(), [0, 24], atol=1e-12)
        np.testing.assert_allclose(lower_labels["A"].get_position(), [np.pi / 4, 20])
        np.testing.assert_allclose(axes[0].collections[1].get_offsets()[:, 1], [24, 24])
        np.testing.assert_allclose(axes[1].collections[0].get_offsets()[:, 1], [20])

        for chain, color, upper_index, lower_index in [("A", "purple", 1, 0), ("B", "green", 0, 1)]:
            assert upper_labels[chain].get_color() == lower_labels[chain].get_color() == color
            np.testing.assert_allclose(axes[0].collections[upper_index].get_facecolors(), [to_rgba(color)])
            np.testing.assert_allclose(axes[1].collections[lower_index].get_facecolors(), [to_rgba(color)])
    finally:
        plt.close(fig)
