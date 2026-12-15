#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 11 14:41:24 2024.

@author: js2746
"""
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Literal
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib import gridspec
from matplotlib.collections import QuadMesh
from matplotlib.colors import ListedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy import constants
from dta.utils import calculate_hist_mode
from dta.Site import Site
from dta.SymmetricSite import SymmetricSite
from dta.SiteAcrossReplicas import SiteAcrossReplicas
from dta.bin_logic import PolarBinGrid
from dta.protein_landmarks import ProteinLandmark


DEFAULT_LANDMARK_COLORS = (
    "tab:blue", "tab:cyan", "tab:green", "tab:purple",
    "tab:brown", "tab:olive", "tab:orange", "tab:red", "tab:pink", "tab:gray",
)
DEFAULT_LANDMARK_MARKERS = ("o", "s", "^", "D", "P", "X", "v", "<", ">", "p", "h", "*")
_LANDMARK_IDENTITY_FIELDS = {"occupancy": "occupancy", "chain": "chain_id"}


@dataclass
class LandmarkSettings:
    """Configure heatmap landmark styling and shared figure legends.

    Attributes
    ----------
    landmark_colors : list of colors or None, optional
        Colors for landmark markers. For named landmarks, one color per chain
        or occupancy in sorted order across the figure. None uses the default palette.
    color_by : {"occupancy", "chain"}, optional
        Color named landmarks by occupancy (default) or chain. For coordinate-only
        input, these modes color by marker position within rows or by row.
    show_legend : {"occupancy", "chain", "both", "none"}, optional
        Shared landmark legends to show at the right. Defaults to "occupancy".
        A single legend must match ``color_by``. With "both", the other
        identity uses marker shapes. Coordinate-only landmarks have no
        identities for a legend.
    occupancy_legend_title : str, optional
        Title for the occupancy legend. Defaults to "Occupancy".
    chain_legend_title : str, optional
        Title for the chain legend. Defaults to "Chain".
    """

    color_by: Literal["occupancy", "chain"] = "occupancy"
    show_legend: Literal["occupancy", "chain", "both", "none"] = "occupancy"
    landmark_colors: list[str] | None = None
    occupancy_legend_title: str = "Occupancy"
    chain_legend_title: str = "Chain"

    def validate(self) -> None:
        """Check that the coloring mode and requested legends agree."""
        if self.color_by not in ("occupancy", "chain"):
            raise ValueError("color_by must be 'occupancy' or 'chain'.")
        if self.show_legend not in ("occupancy", "chain", "both", "none"):
            raise ValueError("show_legend must be 'occupancy', 'chain', 'both', or 'none'.")
        if self.show_legend not in (self.color_by, "both", "none"):
            raise ValueError(
                f"show_legend={self.show_legend!r} does not match color_by={self.color_by!r}. "
                f"Use show_legend={self.color_by!r}, 'both', or 'none'."
            )


@dataclass
class HeatmapSettings:
    """
    Class for heatmap Figure settings in DTA.

    Attributes
    ----------
    row_names : list
        A list of the names you wish to appear to the left of each row of \
        heatmaps. Frequently will be the name of the lipid species.
    col_names : list
        A list of the names you wish to appear above each column of heatmaps. \
        Frequently will be "outer leaflet" and "inner leaflet".
    fig_dims : 2-tuple
        Figure height and width, in inches.
    grid : PolarBinGrid
        Contains lattice information.
    first_radial_bin : int, optional
        First radial bin to display, using zero-based indices in the original
        grid. Lower bins appear as a white N/A disk with a black boundary. Defaults to 0. This affects
        plotting only; input arrays, grid geometry and site indices are preserved.
    colormap : matplotlib colormap or None, optional
        Override the default palette for the selected quantity.
    colorbar_max : float or None, optional
        Upper color limit in enrichment units or beads per square angstrom,
        depending on the quantity plotted. None uses 5 for enrichment and
        the largest finite positive visible value across panels for density.
    landmark_settings : LandmarkSettings, optional
        Landmark colors and legends. Each heatmap uses its own defaults when omitted.
    """

    row_names: list
    col_names: list
    fig_dims: tuple
    grid: PolarBinGrid
    first_radial_bin: int = 0
    colormap: mpl.colors.Colormap | None = None
    colorbar_max: float | None = None
    landmark_settings: LandmarkSettings = field(default_factory=LandmarkSettings)

    def __post_init__(self):
        """Validate the layout."""
        if not isinstance(self.col_names, list):
            raise TypeError(f"{self.col_names} must be a list instead of a {type(self.col_names)}.")
        if not isinstance(self.row_names, list):
            raise TypeError(f"{self.row_names} must be a list instead of a {type(self.row_names)}.")
        if not isinstance(self.grid, PolarBinGrid):
            raise TypeError(f"grid must be a PolarBinGrid instead dof a {type(self.grid)}.")

    @property
    def r_min(self) -> float:
        """Physical inner display radius derived from the original bin edges."""
        index = self.first_radial_bin
        if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)):
            raise TypeError("first_radial_bin must be a zero-based integer index")
        if not 0 <= index < self.grid.r.n_bins:
            raise ValueError(f"first_radial_bin must be between 0 and {self.grid.r.n_bins - 1}")
        return self.grid.r.bin_edges[index]


def make_custom_colormap() -> ListedColormap:
    """
    Make the gray-white-red colormap for density enrichment.

    Depleted values use light gray through white; enriched values use white
    through red. Zero-density bins are colored separately in plot_heatmap.

    Returns
    -------
    colormap : matplotlib colormap
        The colormap to use when plotting.

    """
    depleted_colors = plt.colormaps['RdGy_r'](np.linspace(0.35, 0.5, 128))
    enriched_colors = plt.colormaps['bwr'](np.linspace(0.5, 1, 128))
    combined_colors = np.concatenate([depleted_colors, enriched_colors])
    return ListedColormap(combined_colors)


def _heatmap_norm(maps, settings: HeatmapSettings, quantity: str) -> Normalize:
    """Choose one scale for all plotted panels."""
    maximum = settings.colorbar_max
    if quantity == "enrichment":
        maximum = 5.0 if maximum is None else maximum
        if not np.isfinite(maximum) or maximum <= 1:
            raise ValueError("colorbar_max must be finite and greater than 1 for enrichment.")
        return TwoSlopeNorm(vmin=1 / maximum, vcenter=1, vmax=maximum)
    if quantity != "density":
        raise ValueError("quantity must be 'enrichment' or 'density'.")
    if maximum is not None:
        if not np.isfinite(maximum) or maximum <= 0:
            raise ValueError("colorbar_max must be finite and positive for density.")
        return Normalize(vmin=0, vmax=maximum)

    maximum = 0.0
    for data in maps:
        visible = np.ma.masked_invalid(data[settings.first_radial_bin:, :])
        if visible.count():
            maximum = max(maximum, float(visible.max()))
    # An all-zero or missing figure still needs a nondegenerate color scale.
    return Normalize(vmin=0, vmax=maximum or 1.0)


def outline_site(
    ax: plt.Axes,
    site: Site | SymmetricSite | SiteAcrossReplicas,
    linewidth: float = 1,
    color: str = 'black'
) -> plt.Axes:
    """
    Draw an outline around a Site or around each site in a SymmetricSite.

    Parameters
    ----------
    ax : matplotlib.pyplot Axes object
        The Axes object you want to draw this on.
    site : Site, SymmetricSite, or SiteAcrossReplicas
        The site you want to outline.
    linewidth : float, optional
        The width of the outline. Default is 1.
    color : str, optional
        The color you want to outline the site in. Default is 'black'.

    Returns
    -------
    ax : matplotlib.pyplot Axes object
        The Axes object you want to draw this on.

    """
    if not isinstance(site, (Site, SymmetricSite)):
        if isinstance(site, SiteAcrossReplicas):
            site = site.base_site
        else:
            raise TypeError("site must be a Site, SymmetricSite, or SiteAcrossReplicas.")
    if site.bin_coords is None:
        raise ValueError("Site must be fully defined first. Please add bin_coords.")
    edges = site.grid.list_all_exposed_edges(site.bin_coords)
    for edge in edges:
        theta = (edge.endpoint1[1], edge.endpoint2[1])
        r = (edge.endpoint1[0], edge.endpoint2[0])
        ax.plot(theta, r, color=color, linewidth=linewidth, marker=None)
    return ax


def create_heatmap_figure_and_axes(heatmap_settings: HeatmapSettings) -> plt.Figure:
    """
    Create the heatmap figure and enough axes to accommodate all the lipids and\
    leaflets.

    Parameters
    ----------
    heatmap_settings : HeatmapSettings object
        All of the auxiliary (non-data) information needed to plot a heatmap.

    Returns
    -------
    fig : matplotlib Fig object
        The figure you just created.

    """
    num_rows = len(heatmap_settings.row_names)
    num_cols = len(heatmap_settings.col_names)

    fig = plt.figure(figsize=(heatmap_settings.fig_dims[1], heatmap_settings.fig_dims[0]))
    gs = gridspec.GridSpec(num_rows, num_cols, figure=fig, wspace=0.15, hspace=0.15)
    for gridbox in range(num_rows * num_cols):
        ax = plt.subplot(gs[gridbox], projection='polar')
        if gridbox < num_cols:
            ax.set_title(heatmap_settings.col_names[gridbox], fontsize='medium')
        if gridbox % num_cols == 0:
            # put the row name to the left of the axes object
            ax.text(-0.5, 0.5, heatmap_settings.row_names[gridbox // num_cols], transform=ax.transAxes, fontsize='medium', va='center', fontfamily='serif')
    return fig


def plot_landmarks_on_panels(
    fig: plt.Figure, landmarks: list, heatmap_settings: HeatmapSettings
):
    """
    Plot landmark locations on each panel present in the figure.

    Parameters
    ----------
    fig : matplotlib Figure object
        The Figure containing your heatmap panels.
    landmarks : list
        One collection of ProteinLandmark records or coordinate rows per panel.
    heatmap_settings : HeatmapSettings
        Supplies landmark settings and the minimum visible radius.

    Returns
    -------
    fig : matplotlib Figure
        The Figure containing your heatmap panels, now with landmark locations.

    """
    if not isinstance(landmarks, list):
        raise TypeError(f"{landmarks} must be a list instead of a {type(landmarks)}.")
    if len(landmarks) != len(fig.axes):
        raise RuntimeError("Need to provide as many sets of landmarks as there are axes.")

    named_panels = [
        isinstance(panel, (list, tuple)) and all(isinstance(item, ProteinLandmark) for item in panel)
        for panel in landmarks
    ]
    landmark_settings = heatmap_settings.landmark_settings
    landmark_settings.validate()
    color_by = landmark_settings.color_by
    shape_by = "chain" if color_by == "occupancy" else "occupancy"
    visible_radius = heatmap_settings.r_min
    named_landmarks = [item for panel, named in zip(landmarks, named_panels, strict=True)
                       if named for item in panel]
    # Include hidden identities in the assignments so changing the cutoff keeps colors and shapes.
    identities = {
        mode: sorted(
            {getattr(item, attribute) for item in named_landmarks},
            key=_occupancy_sort_key if mode == "occupancy" else None,
        )
        for mode, attribute in _LANDMARK_IDENTITY_FIELDS.items()
    }
    palette = landmark_settings.landmark_colors
    if palette is None:
        palette = DEFAULT_LANDMARK_COLORS
    elif len(palette) < len(identities[color_by]):
        raise ValueError(f"landmark_colors must provide one color per {color_by}.")
    colors = {identity: palette[i % len(palette)] for i, identity in enumerate(identities[color_by])}
    shapes = {}
    if landmark_settings.show_legend == "both":
        markers = DEFAULT_LANDMARK_MARKERS
        shapes = {
            identity: markers[i] if i < len(markers) else (i - len(markers) + 5, 1, 0)
            for i, identity in enumerate(identities[shape_by])
        }

    visible_landmarks = []
    for ax, panel, named in zip(fig.axes, landmarks, named_panels, strict=True):
        if named:
            visible_landmarks.extend(_plot_named_landmarks(
                ax, panel, visible_radius, color_by, colors, shapes,
            ))
        else:
            plot_landmarks(
                landmarks=panel, color_by_row=color_by == "chain", ax=ax, markersize=50,
                colorlist=landmark_settings.landmark_colors,
                r_min=visible_radius,
            )

    _add_landmark_legends(fig, visible_landmarks, identities, colors, shapes, landmark_settings)
    return fig


def _plot_named_landmarks(ax, landmarks, visible_radius, color_by, colors, shapes):
    """Draw visible named landmarks on one panel and return the records drawn."""
    shape_by = "chain" if color_by == "occupancy" else "occupancy"
    color_field = _LANDMARK_IDENTITY_FIELDS[color_by]
    shape_field = _LANDMARK_IDENTITY_FIELDS[shape_by]
    visible = [item for item in landmarks if item.radius >= visible_radius]
    positions_by_style = defaultdict(list)
    for item in visible:
        color_id = getattr(item, color_field)
        marker = shapes.get(getattr(item, shape_field), "o")
        positions_by_style[color_id, marker].append((item.radius, item.theta))
    for (color_id, marker), positions in positions_by_style.items():
        plot_landmarks(
            np.ravel(positions), True, ax,
            markersize=50, colorlist=[colors[color_id]], marker=marker,
        )
    return visible


def _add_landmark_legends(fig, visible_landmarks, identities, colors, shapes, landmark_settings):
    """Place the requested legends for drawn landmarks beside the heatmap panels."""
    color_by = landmark_settings.color_by
    show_legend = landmark_settings.show_legend
    titles = {
        "occupancy": landmark_settings.occupancy_legend_title,
        "chain": landmark_settings.chain_legend_title,
    }
    legends = []
    for mode, attribute in _LANDMARK_IDENTITY_FIELDS.items():
        if show_legend not in (mode, "both"):
            continue
        visible = {getattr(item, attribute) for item in visible_landmarks}
        labels = [identity for identity in identities[mode] if identity in visible]
        if labels:
            handles = []
            for label in labels:
                marker = "o" if mode == color_by else shapes[label]
                color = colors[label] if mode == color_by else "0.6"
                red, green, blue, alpha = mpl.colors.to_rgba(color)
                handles.append(Line2D(
                    [], [], linestyle="none", marker=marker, markersize=np.sqrt(50),
                    markerfacecolor=(red, green, blue, alpha),
                    markeredgecolor=(red * 0.5, green * 0.5, blue * 0.5, alpha),
                ))
            legends.append(fig.legend(
                handles, labels, title=titles[mode], loc="center right",
                bbox_to_anchor=(0.98, 0.5), borderaxespad=0, frameon=False, fontsize="small",
            ))

    right = 0.98
    for legend in reversed(legends):
        legend.set_bbox_to_anchor((right, 0.5), transform=fig.transFigure)
        bounds = legend.get_window_extent().transformed(fig.transFigure.inverted())
        right = bounds.x0 - 0.02
    if legends:
        fig.subplots_adjust(right=min(fig.subplotpars.right, right))


def _occupancy_sort_key(label):
    """Sort numeric occupancies by value, followed by other labels."""
    try:
        value = float(label)
    except ValueError:
        return (1, 0, label)
    return (0, value, label) if np.isfinite(value) else (1, 0, label)


def make_colorbar(fig: plt.Figure, heatmap: QuadMesh) -> plt.Figure:
    """
    Generate the colorbar with a zero-density swatch.

    Center the continuous colorbar above the heatmap panels and offset the
    zero swatch to its left.
    Must be done after plot_heatmap.

    Parameters
    ----------
    fig : fig
        The figure object from matplotlib.
    heatmap : matplotlib.collections.QuadMesh
        A plotted heatmap supplying the colormap and normalization.

    Returns
    -------
    fig

    """
    fig.subplots_adjust(right=min(0.8, fig.subplotpars.right))
    colorbar_width = 0.5
    colorbar_height = 0.02
    gap = 0.045
    # Convert the height to a width that makes the swatch physically square.
    swatch_width = colorbar_height * fig.get_figheight() / fig.get_figwidth()
    panels_center = (fig.subplotpars.left + fig.subplotpars.right) / 2
    colorbar_left = panels_center - colorbar_width / 2
    cbar_ax = fig.add_axes([colorbar_left, 1, colorbar_width, colorbar_height])
    colorbar = fig.colorbar(
        heatmap, cax=cbar_ax, orientation="horizontal",
        format=mpl.ticker.FuncFormatter(
            lambda value, _: f"{round(value, 2) or 0:.2f}".rstrip("0").rstrip(".")
        ),
    )
    if isinstance(heatmap.norm, TwoSlopeNorm):
        colorbar.set_ticks([heatmap.norm.vmin, heatmap.norm.vcenter, heatmap.norm.vmax])
        colorbar.set_label("Density enrichment")
    else:
        colorbar.set_label(r"Bead density (beads / $\mathrm{\AA}^2$)")
    # Use the colorbar's full height so the swatch always matches its thickness.
    zero_ax = cbar_ax.inset_axes(
        [-(swatch_width + gap) / colorbar_width, 0,
         swatch_width / colorbar_width, 1],
        label="zero_density_key", facecolor=heatmap.cmap.get_bad(),
    )
    zero_ax.set_xticks([0.5], labels=["0"])
    zero_ax.set_yticks([])

    return fig


def plot_heatmap(
    ax: plt.Axes, data: np.ndarray, heatmap_settings: HeatmapSettings,
    *, quantity: Literal["enrichment", "density"] = "enrichment",
    norm: Normalize | None = None,
) -> QuadMesh:
    """
    Plot a heatmap, with exactly-zero values shown in muted dark gray.

    Missing or masked values are also shown in muted dark gray. Bins below
    first_radial_bin are set to NaN in a plotting copy and covered by a white
    N/A disk with an outline matching the outer polar spine. Original data and radial indices are preserved. The disk also
    includes the region inside the grid's minimum radius.

    Parameters
    ----------
    ax : matplotlib.pyplot axes object
        The pre-existing axes object you wish to plot a heatmap on.
    data : ndarray
        The density or density enrichment values.
    heatmap_settings : HeatmapSettings object
        All the auxiliary information needed to plot a heatmap.
    quantity : {"enrichment", "density"}, optional
        The quantity represented by data. Defaults to enrichment.
    norm : Normalize or None, optional
        Shared color scale. If omitted, calculate the scale for this panel.

    Returns
    -------
    heatmap : matplotlib.collections.QuadMesh
        The plotted heatmap, suitable for creating a matching colorbar.

    """
    r_min = heatmap_settings.r_min
    if norm is None:
        norm = _heatmap_norm([data], heatmap_settings, quantity)
    plot_data = np.ma.array(data, dtype=float, copy=True)
    plot_data[:heatmap_settings.first_radial_bin, :] = np.nan
    plot_data = np.ma.masked_equal(plot_data, 0)
    colormap = heatmap_settings.colormap
    if colormap is None:
        colormap = (make_custom_colormap() if quantity == "enrichment"
                    else plt.colormaps["Blues"])
    colormap = colormap.with_extremes(bad="#666666")
    ax.grid(False)
    r_vals = heatmap_settings.grid.r_grid
    theta_vals = heatmap_settings.grid.theta_grid
    heatmap = ax.pcolormesh(theta_vals, r_vals, plot_data, cmap=colormap, norm=norm,
                           zorder=0, edgecolors="none", linewidth=0,
                           antialiased=False)
    if r_min > 0:
        # Cover the excluded disk and marker portions below r_min without adding bins.
        ax.bar(0, r_min, width=2 * np.pi,
               bottom=0, align="edge", facecolor="white", edgecolor="none",
               linewidth=0, zorder=2)
        outer_border = ax.spines["polar"]
        theta = np.linspace(0, 2 * np.pi, 361)
        ax.plot(theta, np.full_like(theta, r_min),
                color=outer_border.get_edgecolor(), linewidth=outer_border.get_linewidth(),
                zorder=outer_border.get_zorder())
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    return heatmap


def plot_histogram(ax, data, area, bulk_mode="NULL", plot_probability=False, show_target=False):
    """
    Plot a histogram.

    Parameters
    ----------
    ax : matplotlib.pyplot axes object
        The pre-existing axes object you wish to plot a histogram on.
    data : ndarray or list
        The histogram counts.
    area : float
        The accessible area of the site.
    bulk_mode : float or "NULL", optional
        If not "NULL", add a dashed red line showing n_peak. The default is "NULL".
    plot_probability : boolean, optional
        If True, turn the y axis into probability percentages, rather than
        raw counts. The default is False.
    show_target : boolean, optional
        If bulk_mode is True and show_target is True, label the red line "target
        mode". If bulk_mode is True and show_target is False, label the red line
        "bulk mode".

    Returns
    -------
    ax : matplotlib.pyplot axes object
        The axes object, now with your histogram plotted on it.

    """
    if plot_probability:
        data = data / np.sum(data)
        ax.set_ylabel("Probability")
    else:
        ax.set_ylabel("Counts")
    ax.plot(range(len(data)), data)
    ax.set_xlabel(f"Number of beads in an area about {area} " + r"$\AA^2$")
    mode = calculate_hist_mode(data)
    ax.vlines([mode], 0, np.max(data), color='black', linestyles='dashed', label=f"mode={mode}")
    if bulk_mode != "NULL":
        if show_target:
            ax.vlines([bulk_mode], 0, np.max(data), color='red', linestyles='dotted', label=f"target mode={bulk_mode}")
        else:
            ax.vlines([bulk_mode], 0, np.max(data), color='red', linestyles='dotted', label=f"bulk mode={bulk_mode}")
    ax.legend()
    return ax


def plot_titration_curve(ax, deltaG, deltaG_std, temperature, label, plot_error=True, error_type='std', n_replicas=None, color=None, linestyle='solid'):
    """
    Plot a titration curve on an existing figure.

    Parameters
    ----------
    ax : matplotlib Axes object
        The axis you want this plot to appear on.
    deltaG : float
        The deltaG_bind, in kcal/mol.
    deltaG_std : float
        The standard deviation of the mean for your deltaG.
    temperature : float
        The temperature of your system.
    label : str
        The label to add to the legend.
    plot_error : boolean, optional
        If True, also plot the error as a shaded region around the titration
        curve. If False, do not plot the error; error_type and n_replicas are
        ignored with this option. The default is True.
    error_type : str, optional
        Use 'std' for standard deviation. This is the default.
        Use 'ste' for standard error. User must specify n_replicas with this
        option.
        Use 'CI' for a 95% confidence interval. User must specify n_replicas
        with this option.
    n_replicas : int, optional
        The number of samples/replicas in your deltaG calculation. Used to
        calculate the standard error and/or confidence interval. The default is
        None.
    color : str, optional
        A matplotlib-recognizeable color string. Applied to curve. Default is
        None, which results in matplotlib choosing your color from its default
        palette.
    linestyle : str, optional
        A matplotlib-recognizable linestyle string. Applied to curve. Default is
        'solid'.

    Returns
    -------
    ax : matplotlib Axes object
        The axis, now with your plot drawn on it.

    """
    RT = temperature * constants.R / 4184.  # 4184 converts J to kcal
    mol_pcts = np.linspace(0, 1, 10000)
    P_occ = mol_pcts / (np.exp(deltaG / RT) + mol_pcts)
    if color is not None:
        ax.plot(mol_pcts, P_occ, label=label, linewidth=3, linestyle=linestyle, color=color)
    else:
        ax.plot(mol_pcts, P_occ, label=label, linewidth=3, linestyle=linestyle)
    if plot_error:
        assert error_type in ['std', 'ste', 'CI'], "error_type must be std, ste, or CI."
        error = deltaG_std
        if error_type in ['ste', 'CI']:
            assert n_replicas is not None, "Need n_replicas to calculate standard error or confidence interval"
            error = error / np.sqrt(n_replicas)
            if error_type == 'CI':
                error = error * 1.96
        lwr_bound = mol_pcts / (np.exp((deltaG - error) / RT) + mol_pcts)
        upr_bound = mol_pcts / (np.exp((deltaG + error) / RT) + mol_pcts)
        if color is not None:
            ax.fill_between(mol_pcts, lwr_bound, upr_bound, alpha=0.2, color=color)
        else:
            ax.fill_between(mol_pcts, lwr_bound, upr_bound, alpha=0.2)
    return ax


def calc_x_50(deltaG, error, temperature):
    """
    Calculate an x_50 and error.

    Parameters
    ----------
    deltaG : float
        The deltaG_bind, in kcal/mol.
    error : float
        The error (can be standard deviation, standard error, etc) for your deltaG.
    temperature : float
        The temperature of your system.

    Returns
    -------
    x_50 : float
        The mol % at which you can expect your site to be occupied 50% of the time.
    err_on_x_50 : float
        The error.

    """
    RT = temperature * constants.R / 4184.  # 4184 converts J to kcal
    x_50 = np.exp(deltaG / RT)
    err_on_x_50 = x_50 - np.exp((deltaG - error) / RT)
    return x_50, err_on_x_50


def plot_landmarks(landmarks, color_by_row, ax, markersize=3, colorlist=None, r_min=0, *, marker=None):
    """Draw colored landmark markers on a polar axes, hiding those below r_min.

    Parameters
    ----------
    landmarks : array-like
        Each input row is a group of landmark coordinates, alternating radius
        and angle:
        [radius_1, angle_1, radius_2, angle_2, ...]. Angles are in degrees;
        radii use the same units as the density grid. A single flat row is
        also accepted.
    color_by_row : bool
        True: every marker in input row i uses colorlist[i].
        False: marker j in every row uses colorlist[j].
    ax : matplotlib.axes.Axes
        Polar axes on which to draw the markers.
    markersize : float, optional
        Marker area in points squared, passed to scatter as s. Default is 3.
    colorlist : list of colors, optional
        One color per input row if color_by_row is True; otherwise one color per
        landmark position. The default palette starts with blue, cyan, green,
        purple, brown, olive, and orange, then adds red, pink, and gray. It
        repeats as needed. Hiding a landmark does not reassign colors.
    r_min : float, optional
        Minimum visible radius. Markers exactly at this radius are included.
        Defaults to 0.
    marker : matplotlib marker, optional
        Shape for this group of landmarks. None uses the Matplotlib scatter default.

    Returns
    -------
    matplotlib.axes.Axes
        The supplied axes with landmark markers added. Each marker has a
        1.0-point outline whose RGB values are half its fill color's RGB
        values; opacity is preserved.
    """
    # Treat a flat coordinate list as one row; preserve existing rows.
    coordinate_rows = np.atleast_2d(np.asarray(landmarks, dtype=float))
    if colorlist is None:
        n_rows, n_coordinates = coordinate_rows.shape
        n_colors = n_rows if color_by_row else n_coordinates // 2
        colorlist = [DEFAULT_LANDMARK_COLORS[i % len(DEFAULT_LANDMARK_COLORS)] for i in range(n_colors)]

    for row_index, row_coordinates in enumerate(coordinate_rows):
        # Turn [radius, angle, radius, angle, ...] into one pair per landmark.
        landmark_positions = row_coordinates.reshape(-1, 2)
        radii = landmark_positions[:, 0]
        angles_degrees = landmark_positions[:, 1]
        visible_landmarks = radii >= r_min

        # Assign colors before filtering so hidden landmarks keep their slots.
        if color_by_row:
            fill_colors = mpl.colors.to_rgba_array(colorlist[row_index])
        else:
            colors_by_landmark = mpl.colors.to_rgba_array(colorlist[:len(radii)])
            fill_colors = colors_by_landmark[visible_landmarks]

        # Darken red, green and blue by 50%, leaving opacity unchanged.
        outline_colors = [
            (red * 0.5, green * 0.5, blue * 0.5, opacity)
            for red, green, blue, opacity in fill_colors
        ]

        ax.scatter(
            x=np.deg2rad(angles_degrees[visible_landmarks]),
            y=radii[visible_landmarks],
            s=markersize,
            marker=marker,
            color=fill_colors,
            edgecolors=outline_colors,
            linewidths=1.0,
            zorder=1,
        )
    return ax


def make_heatmap(
    maps, landmarks, heatmap_settings,
    *, quantity: Literal["enrichment", "density"] = "enrichment",
):
    """
    Plot density or enrichment maps with one shared color scale.

    Parameters
    ----------
    maps : list
        A list of 2d ndarrays containing enrichment values for each bin in the
        lattice. One list item per heatmap.
    landmarks : list
        One collection of landmarks per heatmap. Pass ProteinLandmark records
        from ``load_inclusion_coordinates()`` to color markers by occupancy
        or chain. Coordinate rows also work.
    heatmap_settings : HeatmapSettings object
        Contains all of the auxiliary information needed to plot heatmaps.
    quantity : {"enrichment", "density"}, optional
        The quantity represented by maps. Defaults to enrichment.

    Returns
    -------
    fig : Figure object
        The matplotlib Figure object containing your plots.
    axes : Axes object or list of Axes objects
        The matplotlib Axes object(s) containing your plot(s).

    """
    if not isinstance(maps, list):
        raise TypeError(f"{maps} must be a list instead of a {type(maps)}.")
    if not all(isinstance(item, np.ndarray) for item in maps):
        raise TypeError("maps must be a list of ndarrays")
    if not all(len(arr.shape) == 2 for arr in maps):
        raise TypeError("maps must contain 2d ndarrays")

    fig = create_heatmap_figure_and_axes(heatmap_settings)
    axes = np.ravel(fig.axes)
    if len(maps) != axes.shape[0]:
        raise IndexError(f"Number of maps items ({len(maps)}) does not match number of figure panels ({axes.shape[0]}).")

    fig = plot_landmarks_on_panels(fig, landmarks, heatmap_settings)
    norm = _heatmap_norm(maps, heatmap_settings, quantity)
    for ax, data in zip(axes, maps, strict=True):
        heatmap = plot_heatmap(ax, data, heatmap_settings, quantity=quantity, norm=norm)
    fig = make_colorbar(fig, heatmap)

    return fig, axes
