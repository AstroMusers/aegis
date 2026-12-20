"""Figures 7 and 8: predicted frequencies and flux densities against telescope sensitivities."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from tdpy.numerics import has_masked_or_complex_values
from tdpy.plotting import (
    apply_plot_theme,
    configure_plot_style,
    plot_background_colors,
    plot_style,
    themed_plot,
    visual_theme_path,
)
from tdpy.verbosity import print

from aegis.plotting.style import minor_tick_format, retro_noir
from aegis.results import Results
from aegis.telescopes import Telescopes

try:
    from adjustText import adjust_text
except ImportError:  # optional: label placement for Figure 8
    adjust_text = None
try:
    import smplotlib
except ImportError:  # optional: marker styling
    smplotlib = None

MODES = ("mag", "kin", "both")
TITLES = {"mag": "\n(Magnetic Energy)", "kin": "\n(Kinetic Energy)", "both": ""}
DSA_FLUX_LIMIT_JY = 10e-6  # 5 sigma in 15 minutes (Hallinan et al. 2019)
DISTANCE_MARKER_SCALE = 10 ** 2.7  # marker area = scale / distance [ly]


def plot_frame(results: Results) -> pd.DataFrame:
    """Per-planet values in the layout used by the population plots."""
    table = results.predictions
    frame = pd.DataFrame({
        "Names": table["name"].astype(str),
        "x": table["frequency_mhz"],
        "s": np.log10(table["semi_major_axis_au"]),
        "d": DISTANCE_MARKER_SCALE / (table["distance_pc"] * 3.261561),
    })
    for mode in MODES:
        frame[f"y_{mode}"] = table[f"flux_{mode}_jy"]
        frame[f"l_{mode}"] = np.where(table[f"detectable_{mode}"], frame["Names"], "")
    return frame.reset_index(drop=True)


def error_bars(results: Results, mode: str) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Lower and upper flux-density and frequency uncertainties for ``mode``."""
    column = f"flux_{mode}_jy"
    y_err = [results.lower_error(column), results.upper_error(column)]
    x_err = [results.lower_error("frequency_mhz"), results.upper_error("frequency_mhz")]
    return y_err, x_err


@themed_plot
@plot_style()
def outcome_dist_hists(results: Results, which: str = "both", output_path=None, typeplotback=None,
                       return_figure=False, burst=True):
    """Histograms of predicted flux densities and surface magnetic fields."""
    if typeplotback is not None:
        configure_plot_style(typeplotback)
    foreground = plot_background_colors()[1]
    intensities = results.predictions[f"flux_{which}_jy"].to_numpy()
    magnetic_fields = results.predictions["field_gauss"].to_numpy()

    lower = math.floor(math.log10(min(intensities)))
    upper = math.floor(math.log10(max(intensities))) + 1
    flux_bins = np.logspace(lower, upper, upper - lower + 1)

    plt.rcParams.update({"figure.figsize": [6, 4], "font.size": 12})
    figure, (ax1, ax2) = plt.subplots(1, 2, sharey="row", figsize=[10, 5])

    ax1.hist(intensities, bins=flux_bins, edgecolor=foreground, color="xkcd:sea")
    ax1.set_xlabel(f"Flux Density of {'Burst' if burst else 'Quiescent'} Emission [Jy]")
    ax1.set_xscale("log")
    ax1.set_yscale("log")

    # Half-decade bins that include the smallest and largest fields.
    lower = math.floor(math.log10(min(magnetic_fields)))
    upper = max(lower + 1, math.ceil(math.log10(max(magnetic_fields))))
    field_bins = np.logspace(lower, upper, (upper - lower) * 2 + 1)
    field_bins[0] = min(field_bins[0], min(magnetic_fields))
    field_bins[-1] = max(field_bins[-1], max(magnetic_fields))
    ax2.hist(magnetic_fields, bins=field_bins, edgecolor=foreground, color="xkcd:sea")
    ax2.set_xlabel("Magnetic Field Strength at the Surface [G]")
    ax2.set_xscale("log")
    figure.supylabel("Number of Exoplanets")
    apply_plot_theme(figure)

    if output_path is not None:
        output_path = visual_theme_path(Path(output_path))
        print(f"Writing to {output_path}...")
        figure.savefig(output_path, facecolor=figure.get_facecolor())
    if return_figure:
        return figure
    plt.show()


def _is_within_limits(x, y, xlim, ylim):
    return xlim[0] <= x <= xlim[1] and ylim[0] <= y <= ylim[1]


def _draw_sensitivities(ax, telescopes: Telescopes):
    """Shade the regions each telescope can detect."""
    for frequency, noise, color, label in (
        (telescopes.lofar_lba_freq, telescopes.lofar_lba_noise, "#FF5B6E", "LOFAR LBA"),
        (telescopes.lofar_hba_freq, telescopes.lofar_hba_noise, "#D77BFF", "LOFAR HBA"),
    ):
        x = np.concatenate([np.linspace(f0, f1, 50) for f0, f1 in zip(frequency[:-1], frequency[1:])])
        y = np.concatenate([np.linspace(n0, n1, 50) for n0, n1 in zip(noise[:-1], noise[1:])])
        ax.plot(x, y, linestyle="-", color=color, linewidth=0.8)
        ax.fill_between(x, y, 10 ** 6, color=color, alpha=0.22, label=label)

    ax.plot(telescopes.nenufar_freq, telescopes.nenufar_noise, color="#5BFF8F", linewidth=0.8)
    ax.fill_between(telescopes.nenufar_freq, telescopes.nenufar_noise, 10 ** 6, color="#5BFF8F", alpha=0.22,
                    label="NenuFAR")

    for sensitivities, color, label in ((telescopes.ugmrt, "#38CFFF", "uGMRT"), (telescopes.mwa, "#E6F1F1", "MWA")):
        for index, (band, noise) in enumerate(zip(sensitivities.bands, sensitivities.noise)):
            ax.plot(band, [noise, noise], color=color, linewidth=0.8)
            ax.fill_between(band, [noise, noise], 10 ** 6, color=color, alpha=0.22,
                            label=label if index == 0 else None)


@themed_plot
@plot_style()
def scatter_plot(results: Results, telescopes: Telescopes, which: str = "both", *, zoom=False, fix_lim=False,
                 strict=False, others=0, output_path=None, typeplotback=None, return_figure=False):
    """Frequency against flux density for every escaping planet (Figure 7) or the candidates (Figure 8).

    ``zoom`` shows only the detectable planets with labels; ``strict`` also drops
    planets detectable only outside a telescope's frequency range; ``others`` is
    the marker size of undetectable planets in the zoomed view.
    """
    if typeplotback is not None:
        configure_plot_style(typeplotback)
    foreground = plot_background_colors()[1]
    df = plot_frame(results)
    real_outliers = results.outliers
    y_err, x_err = error_bars(results, which)
    det = results.detectables(which)
    average = results.summary["average_relative_errors"]

    plt.rcParams["figure.figsize"] = [10, 5]
    plt.rcParams["font.size"] = 12

    # Error bars are drawn only for detectable planets.
    label = df[f"l_{which}"]
    undetected = (label == "").to_numpy()
    y_err = [np.where(undetected, 0.0, err) for err in y_err]
    x_err = [np.where(undetected, 0.0, err) for err in x_err]

    fig0, ax0 = plt.subplots()
    df["y"] = df[f"y_{which}"]
    df["xerr_nonzero"] = np.where(df["x"] == 0, np.nan, df["x"])
    df["yerr_nonzero"] = np.where(df["y"] == 0, np.nan, df["y"])

    lab = label
    lab_strict = df["l_both"].copy()
    lab_strict[df["l_both"].isin(real_outliers)] = ""

    if zoom:
        size = (lab_strict if strict else lab).apply(lambda x: others if x == "" else 60)
    else:
        size = df.d

    if smplotlib is not None:
        smplotlib.set_style(edgecolor="k" if zoom else "face")

    is_outlier = df["Names"].isin(real_outliers)
    norm = Normalize(vmin=df["s"].min(), vmax=df["s"].max())
    for mask, marker in ((~is_outlier, "o"), (is_outlier, "v")):
        subset = df[mask]
        ax0.scatter(subset.xerr_nonzero, subset.yerr_nonzero, s=size[mask], c=subset.s, cmap="magma_r",
                    marker=marker, norm=norm)

    errorbar = ax0.errorbar(df.x, df.y, yerr=y_err, xerr=x_err, fmt="None", ecolor=foreground,
                            elinewidth=0.5, capsize=0)

    _draw_sensitivities(ax0, telescopes)

    mappable = ScalarMappable(cmap="magma_r", norm=norm)
    mappable.set_array([])
    fig0.colorbar(mappable, ax=ax0, label=r"$\log_{10}$" + "(Semi‐major Axis [AU])", aspect=25, extend="both")
    ax0.axvline(x=10, color=foreground, linestyle="dashed")
    ax0.set_xscale("log")
    ax0.set_yscale("log")
    ax0.axvspan(0, 10, alpha=0.2, color="teal")

    df["x_errmin"], df["x_errmax"] = x_err
    df["y_errmin"], df["y_errmax"] = y_err

    if zoom:
        errorbar.remove()
        ax0.grid(False)
        shown = df[(lab_strict if strict else lab) != ""]
        ax0.errorbar(shown.x, shown.y, yerr=[shown["y_errmin"], shown["y_errmax"]],
                     xerr=[shown["x_errmin"], shown["x_errmax"]], fmt="None", ecolor=foreground,
                     elinewidth=1, capsize=2)
        if fix_lim or strict:
            det = det[~det["Name"].isin(real_outliers)]
        ax0.set_xlim(left=min(det["Freq"]) / 1.25, right=max(det["Freq"]) * 1.25)
        ax0.set_ylim(bottom=min(det["Flux"]) / 1.8, top=max(det["Flux"]) * 3)
        xlim, ylim = ax0.get_xlim(), ax0.get_ylim()
        labels = lab_strict if strict else lab
        texts = [ax0.text(df.x[i], df.y[i], labels[i], ha="center", va="center", fontsize=8)
                 for i in range(len(labels))
                 if labels[i] != "" and (not fix_lim or strict or _is_within_limits(df.x[i], df.y[i], xlim, ylim))]
        if not (strict or fix_lim):
            ax0.xaxis.set_minor_formatter(ticker.FuncFormatter(minor_tick_format))
            ax0.xaxis.set_major_formatter(ticker.LogFormatter())
        fig0.legend(fontsize=13, bbox_to_anchor=(0.1, 0.15), loc="lower left", frameon=True)
        outlier_marker = Line2D([0], [0], marker="v", linestyle="None", markerfacecolor="orange",
                                markeredgecolor=foreground)
        fig0.legend((outlier_marker,), ("Outliers",), frameon=True, shadow=True, bbox_to_anchor=(0.8, 0.95),
                    fontsize=12)
        if adjust_text is not None:
            adjust_text(texts, arrowprops=dict(arrowstyle="-", color=foreground, lw=0.5))
    else:
        ax0.set_xlim(left=0.05)
        if fix_lim:
            ax0.set_ylim(bottom=1e-10, top=1)
        else:
            ax0.set_ylim(bottom=min(df.y) * 0.05, top=max(df.y) * 2)
        # Cross showing the typical relative uncertainty.
        center_x, center_y = 200, 2
        arrowprops = dict(arrowstyle="<->,  head_length=0.1", color=foreground, lw=2)
        ax0.annotate("", xy=(center_x, center_y * average["flux_lower"]),
                     xytext=(center_x, center_y * average["flux_upper"]), arrowprops=arrowprops)
        ax0.annotate("", xy=(center_x * average["frequency_lower"], center_y),
                     xytext=(center_x * average["frequency_upper"], center_y), arrowprops=arrowprops)
        xmin, xmax = ax0.get_xlim()
        ax0.text(np.sqrt(xmax * 10), min(df.y) / 4, "Observable From Ground", color="green", ha="center",
                 va="center", fontsize=12, bbox=dict(facecolor="none", edgecolor="green", boxstyle="square"))
        ax0.text(np.sqrt(xmin * 10), min(df.y) / 4, "Cannot Penetrate the Ionosphere", color="red", ha="center",
                 va="center", fontsize=12, bbox=dict(facecolor="none", edgecolor="red", boxstyle="sawtooth"))

        y_min, y_max = ax0.get_ylim()
        dsa_ymin = np.clip((np.log10(DSA_FLUX_LIMIT_JY) - np.log10(y_min)) / (np.log10(y_max) - np.log10(y_min)), 0, 1)
        ax0.axvspan(700, 2000, ymin=dsa_ymin, ymax=1, color="#FFC857", alpha=0.12, zorder=0,
                    label="DSA-2000 · Hallinan et al. 2019")
        ax0.plot([700, 2000], [DSA_FLUX_LIMIT_JY, DSA_FLUX_LIMIT_JY], color="#FFC857", linewidth=1.2,
                 linestyle="--", zorder=0.5)
        ax0.annotate("10 μJy (5σ)", xy=(700, DSA_FLUX_LIMIT_JY), xytext=(1900, DSA_FLUX_LIMIT_JY * 2.5),
                     color="#FFC857", fontsize=9, ha="right", va="bottom")
        ax0.legend(loc="upper left", bbox_to_anchor=(0.02, 0.98), fontsize=10, frameon=True, shadow=True, ncol=1)

    ax0.set_xlabel("Maximum Emission Frequency [MHz]")
    ax0.set_ylabel("Radio Flux Density [Jy]")
    retro_noir(ax0)
    fig0.tight_layout()
    apply_plot_theme(fig0)

    if output_path is not None:
        output_path = visual_theme_path(Path(output_path))
        print(f"Writing to {output_path}...")
        fig0.savefig(output_path, facecolor=fig0.get_facecolor())
    if return_figure:
        return fig0
    plt.show()


def scatter_plot_bokeh(results: Results, telescopes: Telescopes, which: str = "both"):
    """Interactive version of Figure 7 with hover values (requires Bokeh)."""
    try:
        from bokeh.models import ColorBar, ColumnDataSource, HoverTool, LinearColorMapper, Span
        from bokeh.palettes import Viridis256
        from bokeh.plotting import figure
    except ImportError as error:
        raise ImportError("Install Bokeh to create the interactive Aegis plot") from error
    if which not in MODES:
        raise ValueError("which must be 'mag', 'kin', or 'both'")

    data = plot_frame(results)
    y_err, x_err = error_bars(results, which)
    if any(has_masked_or_complex_values(value) for value in y_err + x_err):
        raise ValueError("Plot uncertainties must be complete real vectors")
    data["y"] = data[f"y_{which}"]
    values = data[["x", "y", "s"]].to_numpy(dtype=float)
    valid = np.isfinite(values).all(axis=1) & (values[:, :2] > 0).all(axis=1)
    if not valid.any():
        raise ValueError("The selected prediction column has no positive finite values")
    errors = [np.asarray(value, dtype=float) for value in y_err + x_err]
    if any(not np.isfinite(value).all() or np.any(value < 0) for value in errors):
        raise ValueError("Plot uncertainties must be nonnegative and finite")
    has_label = data[f"l_{which}"].ne("").to_numpy()
    y_low, y_high, x_low, x_high = (np.where(has_label, value, 0.0)[valid] for value in errors)
    data = data.loc[valid]
    x, y = data["x"].to_numpy(), data["y"].to_numpy()
    source_data = {
        "name": data["Names"].to_numpy(), "x": x, "y": y, "s": data["s"].to_numpy(),
        "x_low": np.maximum(x - x_low, np.finfo(float).tiny), "x_high": x + x_high,
        "y_low": np.maximum(y - y_low, np.finfo(float).tiny), "y_high": y + y_high,
    }
    source = ColumnDataSource(source_data)
    outlier_mask = np.isin(source_data["name"], list(results.outliers))
    color_low, color_high = float(np.min(source_data["s"])), float(np.max(source_data["s"]))
    if color_low == color_high:
        color_high = color_low + 1.0
    color_mapper = LinearColorMapper(palette=Viridis256, low=color_low, high=color_high)

    plot = figure(width=950, height=600, x_axis_type="log", y_axis_type="log",
                  x_axis_label="Maximum Emission Frequency [MHz]", y_axis_label="Radio Flux Density [Jy]",
                  title=f"Aegis {which} radio-emission predictions", tools="pan,wheel_zoom,box_zoom,reset,save")
    plot.xgrid.grid_line_color = None
    plot.ygrid.grid_line_color = None
    plot.segment("x_low", "y", "x_high", "y", source=source, line_color="#555555", line_alpha=0.35)
    plot.segment("x", "y_low", "x", "y_high", source=source, line_color="#555555", line_alpha=0.35)

    renderers = []
    for mask, marker, label in ((~outlier_mask, "circle", "Other targets"),
                                (outlier_mask, "inverted_triangle", "Predicted outliers")):
        if not mask.any():
            continue
        group = ColumnDataSource({key: value[mask] for key, value in source_data.items()})
        renderers.append(plot.scatter("x", "y", source=group, marker=marker, size=9,
                                      color={"field": "s", "transform": color_mapper}, line_color="#333333",
                                      legend_label=label))
    plot.add_tools(HoverTool(renderers=renderers, tooltips=[
        ("Target", "@name"), ("Frequency", "@x{0.00} MHz"), ("Flux density", "@y{0.000} Jy"),
        ("log10(a/AU)", "@s{0.00}")]))
    plot.add_layout(ColorBar(color_mapper=color_mapper, title="log10(a/AU)"), "right")

    plot.line(telescopes.lofar_lba_freq, telescopes.lofar_lba_noise, color="red", line_width=2, legend_label="LOFAR LBA")
    plot.line(telescopes.lofar_hba_freq, telescopes.lofar_hba_noise, color="purple", line_width=2,
              legend_label="LOFAR HBA")
    plot.line(telescopes.nenufar_freq, telescopes.nenufar_noise, color="green", line_width=2, legend_label="NenuFAR")
    for sensitivities, color, name in ((telescopes.ugmrt, "blue", "uGMRT"), (telescopes.mwa, "#777777", "MWA")):
        for index, (band, noise) in enumerate(zip(sensitivities.bands, sensitivities.noise)):
            options = {"legend_label": name} if index == 0 else {}
            plot.line(list(band), [noise, noise], color=color, line_width=2, **options)
    plot.add_layout(Span(location=10, dimension="height", line_color="#555555", line_dash="dashed"))
    plot.legend.click_policy = "hide"
    return plot
